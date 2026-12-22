// gridDisk / gridRing / polygonToCells against brute force.
// run: node test/region.ts
import { HexGrid, VERTS, cellKey, type Cell, type LonLat } from '../src/e4.ts';
import * as e4 from '../src/e4.ts';

const g = new HexGrid();
let failed = 0;
const check = (name: string, ok: boolean, info = '') => { console.log(`${ok ? 'ok  ' : 'FAIL'} ${name} ${info}`); if (!ok) failed++; };

/** every cell of a resolution, by flood fill */
function allCells(res: number): Cell[] {
  const start = g.vecToCell([0, 0, 1], res), seen = new Map([[cellKey(start), start]]), queue = [start];
  while (queue.length) for (const m of g.neighbors(queue.pop()!)) if (!seen.has(cellKey(m))) { seen.set(cellKey(m), m); queue.push(m); }
  return [...seen.values()];
}
/** grid distance from c to every cell within k steps, by breadth-first search on a plain queue */
function distances(c: Cell, k: number): Map<string, number> {
  const dist = new Map([[cellKey(c), 0]]), queue = [c];
  for (let h = 0; h < queue.length; h++) {
    const d = dist.get(cellKey(queue[h]))!;
    if (d === k) continue;
    for (const m of g.neighbors(queue[h])) if (!dist.has(cellKey(m))) { dist.set(cellKey(m), d + 1); queue.push(m); }
  }
  return dist;
}

// ---- gridDisk / gridRing
{
  const c = g.lonLatToCell([16.37, 48.21], 8);                  // far from pentagons and face edges
  let countOk = true, distOk = true;
  for (let k = 0; k <= 6; k++) {
    const disk = g.gridDisk(c, k), ring = g.gridRing(c, k), dist = distances(c, k);
    countOk &&= disk.length === 3 * k * (k + 1) + 1 && ring.length === (k ? 6 * k : 1) && cellKey(disk[0]) === cellKey(c);
    distOk &&= disk.length === dist.size && disk.every(m => dist.has(cellKey(m))) && ring.every(m => dist.get(cellKey(m)) === k);
    for (let i = 1; i < disk.length; i++) distOk &&= dist.get(cellKey(disk[i]))! >= dist.get(cellKey(disk[i - 1]))!;   // nearest first
  }
  check('disk and ring sizes (hexagon lattice)', countOk);
  check('disk and ring = breadth-first distances', distOk);

  let pentOk = true;
  for (let v = 0; v < 12; v++) {
    const p = g.vecToCell(VERTS[v], 6);
    for (let k = 1; k <= 5; k++) pentOk &&= g.gridRing(p, k).length === 5 * k && g.gridDisk(p, k).length === 5 * k * (k + 1) / 2 + 1;
  }
  check('rings around the 12 pentagons have 5k cells', pentOk);

  let edgeOk = true, symOk = true;
  const rnd = (() => { let s = 5; return () => ((s = (s * 48271) % 2147483647) / 2147483647); })();
  for (let t = 0; t < 60; t++) {
    const p = [rnd() - 0.5, rnd() - 0.5, rnd() - 0.5], n = Math.hypot(...p);
    const a = g.vecToCell([p[0] / n, p[1] / n, p[2] / n], 1 + Math.floor(rnd() * 7)), k = 1 + Math.floor(rnd() * 5);
    const disk = g.gridDisk(a, k), dist = distances(a, k);
    edgeOk &&= disk.length === dist.size && disk.every(m => dist.has(cellKey(m)));
    const b = disk[Math.floor(rnd() * disk.length)];
    symOk &&= g.gridDisk(b, k).some(m => cellKey(m) === cellKey(a));
  }
  check('disks at random cells (across face edges)', edgeOk);
  check('disk membership is symmetric', symOk);
  check('disk covers the whole globe at resolution 0 and 1', g.gridDisk(g.vecToCell([0, 0, 1], 0), 9).length === 12 && g.gridDisk(g.vecToCell([0, 0, 1], 1), 9).length === 42);
}

// ---- polygonToCells
{
  /** plain even-odd test, edges straight in lon/lat, tried at lon and lon +- 360 */
  const inside = (poly: LonLat[][], [lon, lat]: LonLat): boolean => [-360, 0, 360].some(shift => {
    let odd = false;
    for (const ring of poly) for (let k = 0; k < ring.length; k++) {
      const [x1, y1] = ring[k], [x2, y2] = ring[(k + 1) % ring.length];
      if ((y1 > lat) !== (y2 > lat) && lon + shift < x1 + (x2 - x1) * (lat - y1) / (y2 - y1)) odd = !odd;
    }
    return odd;
  });
  const v0 = e4.cellToLonLat(e4.lonLatToCell([17.2, 32.9], 0));       // the pentagon in the Mediterranean
  const circle = (lon: number, lat: number, r: number, n = 90): LonLat[] => Array.from({ length: n }, (_, k) => [lon + r * Math.cos(2 * Math.PI * k / n) / Math.cos(lat * Math.PI / 180), lat + r * Math.sin(2 * Math.PI * k / n)]);
  const polys: [string, LonLat[][]][] = [
    ['box over central Europe', [[[5, 44], [20, 44], [20, 52], [5, 52]]]],
    ['closed ring, clockwise', [[[5, 44], [5, 52], [20, 52], [20, 44], [5, 44]]]],
    ['concave with a hole', [[[-10, 30], [30, 30], [30, 60], [10, 40], [-10, 60]], circle(10, 35, 3)]],
    ['around a pentagon', [circle(v0[0], v0[1], 6)]],
    ['across the antimeridian (170..190)', [[[170, -20], [190, -20], [190, 10], [170, 10]]]],
    ['across the antimeridian (-190..-170)', [[[-190, 50], [-170, 50], [-170, 70], [-190, 70]]]],
    ['south polar cap', [[[-180, -70], [180, -70], [180, -90], [-180, -90]]]],
    ['north polar cap with a hole', [[[-180, 60], [180, 60], [180, 90], [-180, 90]], [[-100, 70], [-20, 70], [-20, 85], [-100, 85]]]],
    ['sliver thinner than a cell', [[[0, 10], [40, 10.3], [40, 10.5], [0, 10.2]]]],
    ['two blobs joined by a thin corridor', [[[60, 20], [70, 20], [70, 24.9], [90, 24.9], [90, 20], [100, 20], [100, 30], [90, 30], [90, 25.1], [70, 25.1], [70, 30], [60, 30]]]],
    ['smaller than a cell', [circle(100.123, 0.777, 0.05)]],
    ['whole globe', [[[-180, -90], [180, -90], [180, 90], [-180, 90]]]],
  ];
  for (const res of [3, 5, 6]) {
    const cells = allCells(res);
    const centres = cells.map(c => g.cellToLonLat(c));
    for (const [name, poly] of polys) {
      const want = new Set(cells.filter((_, k) => inside(poly, centres[k])).map(cellKey));
      const got = g.polygonToCells(poly, res).map(cellKey);
      const ok = got.length === want.size && new Set(got).size === got.length && got.every(k => want.has(k));
      if (!ok || res === 6) check(`polygon res ${res}: ${name}`, ok, `${got.length} cells (brute force ${want.size})`);
    }
  }
  // random shapes: spiky stars, self-intersecting rings, strips from pole to pole, some with a hole
  {
    const rnd = (() => { let s = 99; return () => ((s = (s * 48271) % 2147483647) / 2147483647); })();
    const cells = allCells(4), centres = cells.map(c => g.cellToLonLat(c));
    let bad = 0, total = 0;
    for (let t = 0; t < 600; t++) {
      const cx = rnd() * 360 - 180, cy = rnd() * 160 - 80, size = 2 + 25 * rnd() * rnd(), m = 3 + Math.floor(rnd() * 10);
      const at = (x: number, y: number): LonLat => [cx + x, Math.max(-90, Math.min(90, cy + y))];
      const ring: LonLat[] = t % 3 === 0 ? Array.from({ length: m }, (_, k) => { const r = size * (0.1 + 0.9 * rnd()), a = 2 * Math.PI * k / m; return at(r * Math.cos(a), r * Math.sin(a)); })
        : t % 3 === 1 ? Array.from({ length: m }, () => at((rnd() - 0.5) * 2 * size, (rnd() - 0.5) * 2 * size))
        : [[cx, -90], [cx + size, -90], [cx + size, 90], [cx, 90]];
      const poly = rnd() < 0.3 ? [ring, ring.map(([x, y]): LonLat => [cx + (x - cx) / 2, cy + (y - cy) / 2])] : [ring];
      const want = new Set(cells.filter((_, k) => inside(poly, centres[k])).map(cellKey)), got = g.polygonToCells(poly, 4).map(cellKey);
      total += want.size;
      if (got.length !== want.size || !got.every(k => want.has(k))) bad++;
    }
    check('600 random polygons res 4', bad === 0, `${total} cells, ${bad} mismatches`);
  }
  // functional API and cell count vs area: a 10 x 8 degree box at resolution 8
  const box: LonLat[][] = [[[5, 44], [15, 44], [15, 52], [5, 52]]];
  const t0 = performance.now();
  const ids = e4.polygonToCells(box, 8);
  const ms = performance.now() - t0;
  // WGS84 area of the box = authalic sphere area between the two authalic latitudes
  const rad = Math.PI / 180, R = e4.R_EARTH_KM;
  const areaKm2 = R * R * 10 * rad * (Math.sin(e4.geodeticToAuthalic(52) * rad) - Math.sin(e4.geodeticToAuthalic(44) * rad));
  const expect = areaKm2 / (e4.cellArea(8) / 1e6);
  check('cell count matches the polygon area', Math.abs(ids.length / expect - 1) < 0.01 && e4.getResolution(ids[0]) === 8, `${ids.length} cells, area / cell area = ${expect.toFixed(1)}, ${ms.toFixed(0)} ms`);
  const d = e4.gridDisk(ids[0], 2);
  check('functional gridDisk / gridRing', d.length === 19 && d[0] === ids[0] && e4.gridRing(ids[0], 2).length === 12 && e4.gridRing(ids[0], 2).every(x => d.includes(x)));
}

// ---- invalid input
{
  const throws = (f: () => unknown) => { try { f(); return false; } catch (e) { return e instanceof RangeError; } };
  const id = e4.lonLatToCell([16.37, 48.21], 5), box: LonLat[][] = [[[5, 44], [15, 44], [15, 52]]];
  check('invalid points and resolutions throw a RangeError', ([[0, 91], [0, -90.1], [0, NaN], [Infinity, 0]] as LonLat[]).every(p => throws(() => e4.lonLatToCell(p, 5)))
    && [-1, 27, 3.5, NaN].every(r => throws(() => e4.lonLatToCell([16, 48], r)) && throws(() => e4.polygonToCells(box, r))) && throws(() => e4.polygonToCells([[[0, 0], [NaN, 1], [1, 1]]], 5)));
  check('invalid ids and distances throw a RangeError', ['', 'zzzz', id.slice(1), `0${id}`, 'ffffffffffffffff', e4.cellToId({ res: 5, face: 21, i: 1, j: 1 }), e4.cellToId({ res: 5, face: 3, i: 30, j: 3 })].every(x => throws(() => e4.cellToLonLat(x)))
    && [-1, 1.5, NaN].every(k => throws(() => e4.gridDisk(id, k)) && throws(() => e4.gridRing(id, k))));
  // on a face edge or vertex only one of the 2 or 5 ways to write the cell is an id
  let idsOk = true;
  for (const res of [0, 1, 2, 3]) {
    const n = 2 ** res; let valid = 0;
    for (let face = 0; face < 20; face++) for (let i = 0; i <= n; i++) for (let j = 0; i + j <= n; j++) if (!throws(() => e4.idToCell(e4.cellToId({ res, face, i, j })))) valid++;
    idsOk &&= valid === HexGrid.numCells(res) && allCells(res).every(c => cellKey(e4.idToCell(e4.cellToId(c))) === cellKey(c));
  }
  check('exactly one valid id per cell, res 0 to 3', idsOk);
  check('poles, no parents at res 0, no children at res 26', !throws(() => e4.lonLatToCell([0, 90], 26)) && !throws(() => e4.lonLatToCell([0, -90], 0))
    && e4.cellToParents(e4.lonLatToCell([0, 0], 0)).length === 0 && e4.cellToChildren(e4.lonLatToCell([0, 0], 26)).length === 0 && e4.cellToChildren(e4.lonLatToCell([0, 0], 25)).length === 7);
}
process.exit(failed ? 1 : 0);
