// Compare the TypeScript port with the Python reference (make_reference.py) and run grid self-checks.
// run: node test/compare.ts
import { readFileSync } from 'node:fs';
import { Projection, HexGrid, VERTS, FACES, cellKey, cellToId, idToCell, type Vec3 } from '../src/e4.ts';

const ref = JSON.parse(readFileSync(new URL('./reference.json', import.meta.url), 'utf8'));
let failed = 0;
const check = (name: string, ok: boolean, info = '') => { console.log(`${ok ? 'ok  ' : 'FAIL'} ${name} ${info}`); if (!ok) failed++; };
const maxAbs = (a: number[], b: number[]) => Math.max(...a.map((x, k) => Math.abs(x - b[k])));

check('vertices', Math.max(...VERTS.map((v, k) => maxAbs(v, ref.verts[k]))) < 1e-12);
check('faces', JSON.stringify(FACES) === JSON.stringify(ref.faces));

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
const cache = new Map();
const start = grid.lonLatToCell([16.37, 48.21], 10);
const seen = new Map([[cellKey(start), start]]), queue = [start];
while (queue.length && seen.size < 5000) for (const m of grid.neighbors(queue.shift()!)) if (!seen.has(cellKey(m))) { seen.set(cellKey(m), m); queue.push(m); }
const t1 = performance.now();
for (const c of seen.values()) { grid.cellToBoundary(c, 1, cache); cnt++; }
const t2 = performance.now();
console.log(`timing: BFS ${seen.size} cells ${(t1 - t0).toFixed(0)} ms, boundaries ${(t2 - t1).toFixed(0)} ms (${((t2 - t1) / cnt * 1000).toFixed(0)} us/cell)`);
process.exit(failed ? 1 : 0);
