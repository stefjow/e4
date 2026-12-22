// Compare the TypeScript port with the Python reference (make_reference.py) and run grid self-checks.
// run: node test/compare.ts
import { readFileSync } from 'node:fs';
import { Projection, HexGrid, VERTS, FACES, cellKey, cellToId, idToCell, lonLatToVec, vecToLonLat, geodeticToAuthalic, authalicToGeodetic,
  R_EARTH_KM, type Vec3, type LonLat } from '../src/e4.ts';

const ref = JSON.parse(readFileSync(new URL('./reference.json', import.meta.url), 'utf8'));
let failed = 0;
const check = (name: string, ok: boolean, info = '') => { console.log(`${ok ? 'ok  ' : 'FAIL'} ${name} ${info}`); if (!ok) failed++; };
const maxAbs = (a: number[], b: number[]) => Math.max(...a.map((x, k) => Math.abs(x - b[k])));

check('vertices', Math.max(...VERTS.map((v, k) => maxAbs(v, ref.verts[k]))) < 1e-12);
check('faces', JSON.stringify(FACES) === JSON.stringify(ref.faces));

// WGS84 <-> authalic sphere
{
  const DEG = Math.PI / 180, A_KM = 6378.137, F = 1 / 298.257223563, E2 = F * (2 - F), E = Math.sqrt(E2);
  // closed form (Snyder 1987): sin(authalic) = q(lat) / q(90)
  const q = (lat: number) => { const s = Math.sin(lat * DEG); return (1 - E2) * (s / (1 - E2 * s * s) + Math.atanh(E * s) / E); };
  let eQ = 0, eRT = 0, dMax = 0;
  for (let lat = -90; lat <= 90; lat += 0.125) {
    const au = geodeticToAuthalic(lat);
    eQ = Math.max(eQ, Math.abs(Math.sin(au * DEG) - q(lat) / q(90)));
    eRT = Math.max(eRT, Math.abs(authalicToGeodetic(au) - lat));
    dMax = Math.max(dMax, Math.abs(au - lat));
  }
  check('authalic latitude vs closed form', eQ < 1e-15, eQ.toExponential(2));
  check('authalic latitude round trip', eRT < 1e-13 && Math.abs(dMax - 0.1283) < 1e-4, `${eRT.toExponential(2)} deg, largest shift ${dMax.toFixed(4)} deg`);
  // independent: area of latitude bands on the ellipsoid (Simpson over M N cos(lat)) = their area on the authalic sphere
  const dA = (lat: number) => { const s = Math.sin(lat * DEG); return A_KM ** 2 * (1 - E2) / (1 - E2 * s * s) ** 2 * Math.cos(lat * DEG); };
  let eBand = 0;
  for (let lat = -90; lat < 90; lat += 5) {
    const n = 2000, h = 5 * DEG / n;
    let sum = dA(lat) + dA(lat + 5);
    for (let k = 1; k < n; k++) sum += (k % 2 ? 4 : 2) * dA(lat + 5 * k / n);
    const ellipsoid = 2 * Math.PI * sum * h / 3;
    const sphere = 2 * Math.PI * R_EARTH_KM ** 2 * (Math.sin(geodeticToAuthalic(lat + 5) * DEG) - Math.sin(geodeticToAuthalic(lat) * DEG));
    eBand = Math.max(eBand, Math.abs(sphere / ellipsoid - 1));
  }
  check('band areas ellipsoid vs authalic sphere', eBand < 1e-8, `max relative difference ${eBand.toExponential(2)}`);
  let eV = 0, eB = 0;
  (ref.lonlat as LonLat[]).forEach((ll, k) => {
    const v = lonLatToVec(ll);
    eV = Math.max(eV, maxAbs(v, ref.lonlat_xyz[k]));
    eB = Math.max(eB, maxAbs(lonLatToVec(vecToLonLat(v)), v));
  });
  check('lon/lat -> vector vs python', eV < 1e-15, eV.toExponential(2));
  check('lon/lat round trip', eB < 1e-14, eB.toExponential(2));
  // next to the poles, where asin(z) would lose half of the digits
  let eP = 0;
  for (const d of [1e-3, 1e-6, 1e-9, 1e-12]) for (const s of [1, -1]) { const v: Vec3 = [d * 0.6, d * 0.8, s * Math.sqrt(1 - d * d)]; eP = Math.max(eP, maxAbs(lonLatToVec(vecToLonLat(v)), v)); }
  check('lon/lat round trip next to the poles', eP < 1e-15, eP.toExponential(2));
}

const proj = new Projection();
let eF = 0, eB = 0, faceOk = true;
ref.points.forEach((p: Vec3, k: number) => {
  const r = proj.forward(p);
  faceOk &&= r.face === ref.face[k];
  eF = Math.max(eF, Math.abs(r.x - ref.xy[k][0]), Math.abs(r.y - ref.xy[k][1]));
  eB = Math.max(eB, maxAbs(proj.inverse(r.face, r.x, r.y), p));
});
check('forward face', faceOk);
check('forward xy vs python', eF < 1e-12, eF.toExponential(2));
check('round trip', eB < 1e-12, eB.toExponential(2));

// a second implementation: PROJ 9.9, +proj=ivea with E4's orientation (python/make_proj_reference.py). Its net places the
// faces elsewhere, so compare distances between points on the same face.
{
  const pj = JSON.parse(readFileSync(new URL('./reference_proj.json', import.meta.url), 'utf8')) as { lonlat: LonLat; xy: [number, number] }[];
  const pts = pj.map(({ lonlat, xy }) => ({ ...proj.forward(lonLatToVec(lonlat)), xy }));
  let eD = 0, n = 0;
  for (const a of pts) for (const b of pts) if (a !== b && a.face === b.face) { n++; eD = Math.max(eD, Math.abs(Math.hypot(a.x - b.x, a.y - b.y) * 6371007.180918474 - Math.hypot(a.xy[0] - b.xy[0], a.xy[1] - b.xy[1]))); }
  check('distances in the face plane vs PROJ ivea', n >= 200 && eD < 1e-6, `${n} point pairs, max ${eD.toExponential(2)} m`);
}

const grid = new HexGrid(proj);
for (const res of [3, 9, 15]) {
  const R = ref.cells[res];
  let same = 0, eC = 0;
  ref.points.forEach((p: Vec3, k: number) => {
    const c = grid.vecToCell(p, res);
    const ctr = grid.cellToVec(c);
    const err = maxAbs(ctr, R.center[k]);
    eC = Math.max(eC, err);
    if (err < 1e-9) same++;
  });
  check(`cells res ${res}`, same === ref.points.length && eC < 1e-12, `${same}/${ref.points.length} max centre diff ${eC.toExponential(2)}`);
}

// boundaries: every Python ring point must have a TS ring point within 1e-12 (order/start may differ)
for (const [res, key, dens] of [[6, '6', 1], [6, '6pent', 1], [6, '6d3', 3], [6, '6edge_d3', 3]] as const) {
  let eR = 0, nOk = true;
  for (const ring of ref.rings[key] as Vec3[][]) {
    const ctr = ring.reduce((a, v) => [a[0] + v[0], a[1] + v[1], a[2] + v[2]], [0, 0, 0]);
    const c = grid.vecToCell(ctr.map(x => x / ring.length) as Vec3, res);
    const ts = grid.cellToBoundaryVec(c, dens);
    nOk &&= ts.length === ring.length;
    for (const v of ring) eR = Math.max(eR, Math.min(...ts.map(t => maxAbs(t, v))));
  }
  check(`boundary ${key}`, nOk && eR < 1e-12, eR.toExponential(2));
}

// optional equal-area pentagons vs python: cells of random points, of the 12 vertices and of points next to a vertex
{
  const ge = new HexGrid(proj, { equalPentagons: true });
  for (const res of [2, 6, 13]) {
    const R = ref.equal_pentagons[res];
    let eC = 0, eR = 0, nOk = true;
    (R.points as Vec3[]).forEach((p, k) => {
      const c = ge.vecToCell(p, res);
      eC = Math.max(eC, maxAbs(ge.cellToVec(c), R.center[k]));
      if (k < 200) return;
      const ring = R.rings[k - 200] as Vec3[], ts = ge.cellToBoundaryVec(c, 2);
      nOk &&= ts.length === ring.length;
      for (const v of ring) eR = Math.max(eR, Math.min(...ts.map(t => maxAbs(t, v))));
    });
    check(`equal pentagons res ${res} vs python`, nOk && eC < 1e-12 && eR < 1e-12, `centre ${eC.toExponential(2)}, ring ${eR.toExponential(2)}`);
  }
}

// neighbours: symmetric, 6 (pentagon 5), and the shared edge exists
let symOk = true, countOk = true;
const rnd = (() => { let s = 7; return () => ((s = (s * 1103515245 + 12345) % 2147483648) / 2147483648); })();
for (let t = 0; t < 400; t++) {
  const res = 1 + Math.floor(rnd() * 12);
  const p: Vec3 = [rnd() - 0.5, rnd() - 0.5, rnd() - 0.5];
  const c = grid.vecToCell(p.map(x => x / Math.hypot(...p)) as Vec3, res);
  const nb = grid.neighbors(c);
  countOk &&= nb.length === (grid.isPentagon(c) ? 5 : 6);
  for (const m of nb) symOk &&= grid.neighbors(m).some(x => cellKey(x) === cellKey(c));
}
for (let v = 0; v < 12; v++) for (const res of [0, 1, 5]) {
  const c = grid.vecToCell(VERTS[v], res);
  countOk &&= grid.isPentagon(c) && grid.neighbors(c).length === 5;
  for (const m of grid.neighbors(c)) { symOk &&= grid.neighbors(m).some(x => cellKey(x) === cellKey(c)); countOk &&= grid.neighbors(m).length === 6 || res === 0; }
}
check('neighbour counts', countOk);
check('neighbour symmetry', symOk);

// total cell count at res 0..3 via flood fill over neighbours
for (const res of [0, 1, 2, 3]) {
  const start = grid.vecToCell([0, 0, 1], res);
  const seen = new Map([[cellKey(start), start]]), queue = [start];
  while (queue.length) for (const m of grid.neighbors(queue.pop()!)) if (!seen.has(cellKey(m))) { seen.set(cellKey(m), m); queue.push(m); }
  check(`flood fill res ${res}`, seen.size === HexGrid.numCells(res), `${seen.size}`);
}

// ids
const c0 = grid.vecToCell([0.3, -0.2, 0.9], 20);
check('id round trip', cellKey(idToCell(cellToId(c0))) === cellKey(c0), cellToId(c0));

// timing
const t0 = performance.now();
let cnt = 0;
const start = grid.lonLatToCell([16.37, 48.21], 10);
const seen = new Map([[cellKey(start), start]]), queue = [start];
while (queue.length && seen.size < 5000) for (const m of grid.neighbors(queue.shift()!)) if (!seen.has(cellKey(m))) { seen.set(cellKey(m), m); queue.push(m); }
const t1 = performance.now();
for (const c of seen.values()) { grid.cellToBoundary(c); cnt++; }
const t2 = performance.now();
console.log(`timing: BFS ${seen.size} cells ${(t1 - t0).toFixed(0)} ms, boundaries ${(t2 - t1).toFixed(0)} ms (${((t2 - t1) / cnt * 1000).toFixed(0)} us/cell)`);
process.exit(failed ? 1 : 0);
