// The optional equal-area pentagons (new HexGrid(proj, { equalPentagons: true })): checks, and what the option costs.
// run: node test/pentagons.ts
import { HexGrid, VERTS, R_EARTH_KM, cellKey, type Cell, type Vec3 } from '../src/e4.ts';
import { shapeOf } from '../demo/src/cover.ts';

const off = new HexGrid(), on = new HexGrid(undefined, { equalPentagons: true });
let failed = 0;
const check = (name: string, ok: boolean, info = '') => { console.log(`${ok ? 'ok  ' : 'FAIL'} ${name} ${info}`); if (!ok) failed++; };
const rnd = (() => { let s = 12345; return () => { s |= 0; s = (s + 0x6D2B79F5) | 0; let t = Math.imul(s ^ (s >>> 15), 1 | s); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; })();
const randomVec = (): Vec3 => { const z = 2 * rnd() - 1, a = 2 * Math.PI * rnd(), r = Math.sqrt(1 - z * z); return [r * Math.cos(a), r * Math.sin(a), z]; };
const unit = (v: number[]): Vec3 => { const n = Math.hypot(...v); return [v[0] / n, v[1] / n, v[2] / n]; };
const pct = (x: number, d = 2) => `${(100 * x).toFixed(d)} %`;
const quantile = (a: number[], q: number) => [...a].sort((x, y) => x - y)[Math.min(a.length - 1, Math.floor(q * a.length))];

function allCells(g: HexGrid, res: number): Cell[] {
  const start = g.vecToCell([0, 0, 1], res), seen = new Map([[cellKey(start), start]]), queue = [start];
  while (queue.length) for (const m of g.neighbors(queue.pop()!)) if (!seen.has(cellKey(m))) { seen.set(cellKey(m), m); queue.push(m); }
  return [...seen.values()];
}
/** Lambert azimuthal equal-area plane around c */
function laea(c: Vec3): (v: Vec3) => [number, number] {
  const ax: Vec3 = Math.abs(c[0]) <= Math.abs(c[1]) && Math.abs(c[0]) <= Math.abs(c[2]) ? [1, 0, 0] : Math.abs(c[1]) <= Math.abs(c[2]) ? [0, 1, 0] : [0, 0, 1];
  const e1 = unit([ax[1] * c[2] - ax[2] * c[1], ax[2] * c[0] - ax[0] * c[2], ax[0] * c[1] - ax[1] * c[0]]);
  const e2: Vec3 = [c[1] * e1[2] - c[2] * e1[1], c[2] * e1[0] - c[0] * e1[2], c[0] * e1[1] - c[1] * e1[0]];
  return v => { const k = Math.sqrt(2 / (1 + v[0] * c[0] + v[1] * c[1] + v[2] * c[2])); return [k * (v[0] * e1[0] + v[1] * e1[1] + v[2] * e1[2]), k * (v[0] * e2[0] + v[1] * e2[1] + v[2] * e2[2])]; };
}
const area2 = (P: [number, number][]) => P.reduce((s, p, i) => s + p[0] * P[(i + 1) % P.length][1] - P[(i + 1) % P.length][0] * p[1], 0) / 2;
const inPoly = (P: [number, number][], [x, y]: [number, number]) => {
  let odd = false;
  for (let i = 0; i < P.length; i++) { const [x1, y1] = P[i], [x2, y2] = P[(i + 1) % P.length]; if ((y1 > y) !== (y2 > y) && x < x1 + (x2 - x1) * (y - y1) / (y2 - y1)) odd = !odd; }
  return odd;
};

// ---- 1. every cell has the area the grid reports
for (const [name, g] of [['default', off], ['equal pentagons', on]] as const) {
  let worst = 0, n = 0, pentRatio = 0;
  for (const res of [1, 2, 3]) for (const c of allCells(g, res)) {
    const a = shapeOf(g.cellToBoundaryVec(c, 24)).area;
    worst = Math.max(worst, Math.abs(a / g.areaKm2(c) - 1)); n++;
    if (g.isPentagon(c) && res === 3) pentRatio = a / shapeOf(g.cellToBoundaryVec(g.neighbors(c)[0], 24)).area;
  }
  for (let v = 0; v < 12; v++) for (const c of g.gridDisk(g.vecToCell(VERTS[v], 8), 3)) { worst = Math.max(worst, Math.abs(shapeOf(g.cellToBoundaryVec(c, 24)).area / g.areaKm2(c) - 1)); n++; }
  check(`areas, ${name}`, worst < 1e-4, `${n} cells, largest deviation ${pct(worst, 4)}, pentagon / neighbour = ${pentRatio.toFixed(4)}`);
}
{
  const N = HexGrid.numCells(5), total = allCells(on, 5).reduce((s, c) => s + on.areaKm2(c), 0);
  check('equal pentagons: cell areas add up to the globe', Math.abs(total / (4 * Math.PI * R_EARTH_KM ** 2) - 1) < 1e-12 && Math.abs(on.areaKm2(on.vecToCell(VERTS[0], 5)) * N / (4 * Math.PI * R_EARTH_KM ** 2) - 1) < 1e-12);
}

// ---- 2. equal pentagons: a point lies inside the outline of its own cell, also at the vertices; centres map back
{
  let bad = 0, n = 0, back = true;
  for (const res of [2, 5, 9, 14]) {
    const w = Math.sqrt(4 * Math.PI / (10 * 4 ** res));          // about one cell width
    const pts: Vec3[] = [];
    for (let k = 0; k < 400; k++) pts.push(randomVec());
    for (let v = 0; v < 12; v++) for (let k = 0; k < 60; k++) pts.push(unit(VERTS[v].map(x => x + 3 * w * (rnd() - 0.5) * (k % 3 ? 1 : 0.3))));
    for (const p of pts) {
      const c = on.vecToCell(p, res), ctr = on.cellToVec(c), to = laea(ctr);
      back &&= cellKey(on.vecToCell(ctr, res)) === cellKey(c);
      const ring = on.cellToBoundaryVec(c, 6).map(to), q = to(p);
      // skip points within 1e-6 cell widths of the outline
      const near = ring.some((a, i) => { const b = ring[(i + 1) % ring.length], t = Math.max(0, Math.min(1, ((q[0] - a[0]) * (b[0] - a[0]) + (q[1] - a[1]) * (b[1] - a[1])) / ((b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2))); return Math.hypot(q[0] - a[0] - t * (b[0] - a[0]), q[1] - a[1] - t * (b[1] - a[1])) < 2e-3 * w; });
      if (!near) { n++; if (!inPoly(ring, q)) bad++; }
    }
  }
  check('equal pentagons: point inside its own cell', bad === 0, `${n} points, ${bad} outside`);
  check('equal pentagons: centre maps back to its cell', back);
}

// ---- 3. what the option costs
console.log('\nequal pentagons, measured (default grid in brackets):');
// 3a. elongation around the pentagons and overall
for (const res of [7]) {
  for (let k = 0; k <= 4; k++) {
    const el = (g: HexGrid) => Math.max(...VERTS.flatMap(v => g.gridRing(g.vecToCell(v, res), k).map(c => shapeOf(g.cellToBoundaryVec(c, 4)).el)));
    console.log(`  res ${res}, ring ${k} around a pentagon: largest elongation ${el(on).toFixed(3)} (${el(off).toFixed(3)})`);
  }
  const pts = Array.from({ length: 20000 }, randomVec);
  const stats = (g: HexGrid) => { const seen = new Map<string, number>(); for (const p of pts) { const c = g.vecToCell(p, res); if (!seen.has(cellKey(c))) seen.set(cellKey(c), shapeOf(g.cellToBoundaryVec(c, 4)).el); } const e = [...seen.values()]; return `${quantile(e, 0.5).toFixed(3)} / ${quantile(e, 0.9).toFixed(3)} / ${Math.max(...e).toFixed(3)}`; };
  console.log(`  res ${res}, cells of 20 000 random points: elongation median / p90 / max ${stats(on)} (${stats(off)})`);
}
// 3b. how many points change cell, and how far cell centres move
for (const res of [6, 9, 12]) {
  const pts = Array.from({ length: 50000 }, randomVec);
  const moved = pts.filter(p => cellKey(on.vecToCell(p, res)) !== cellKey(off.vecToCell(p, res))).length / pts.length;
  const shift = (c: Cell) => { const a = on.cellToVec(c), b = off.cellToVec(c); return Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) / Math.sqrt(4 * Math.PI / (10 * 4 ** res) * 2 / Math.sqrt(3)); };
  const next = Math.max(...VERTS.flatMap(v => off.gridRing(off.vecToCell(v, res), 1).map(shift)));
  const typical = quantile(pts.slice(0, 3000).map(p => shift(off.vecToCell(p, res))), 0.5);
  console.log(`  res ${res}: ${pct(moved, 3)} of random points change cell; centres move ${pct(next)} of a cell width next to a pentagon, ${pct(typical, 4)} typically`);
}
// 3c. hierarchy: share of an edge child's area that lies inside the parent. In the default grid it is exactly 1/2,
// so the deviation is measured as the difference to the default grid, which cancels the error of the polygon method.
{
  /** Sutherland-Hodgman: area of subject polygon clipped to a convex counter-clockwise polygon */
  const clipArea = (subject: [number, number][], clip: [number, number][]) => {
    let out = subject;
    for (let i = 0; i < clip.length && out.length; i++) {
      const a = clip[i], b = clip[(i + 1) % clip.length], inp = out; out = [];
      const side = (p: [number, number]) => (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
      for (let j = 0; j < inp.length; j++) {
        const p = inp[j], q = inp[(j + 1) % inp.length], sp = side(p), sq = side(q);
        if (sp >= 0) out.push(p);
        if ((sp >= 0) !== (sq >= 0)) { const t = sp / (sp - sq); out.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]); }
      }
    }
    return Math.abs(area2(out));
  };
  const share = (g: HexGrid, parent: Cell, child: Cell) => {
    const to = laea(g.cellToVec(child));
    let hex = g.cellToBoundaryVec(child, 1).filter((_, k) => k % 2 === 0).map(to);      // the child's corners
    if (area2(hex) < 0) hex = hex.reverse();
    return clipArea(g.cellToBoundaryVec(parent, 8).map(to), hex) / Math.abs(area2(hex));
  };
  let pentOk = true;
  for (const res of [3, 6, 9]) {
    const pairs = (parents: Cell[]) => parents.flatMap(p => on.cellToChildren(p).slice(1).map(k => ({ p, k, s: 0.5 + share(on, p, k.cell) - share(off, p, k.cell) })));
    const dev = (parents: Cell[]) => pairs(parents).map(x => Math.abs(x.s - x.k.weight));
    const far = Array.from({ length: 400 }, () => off.vecToCell(randomVec(), res)).filter(c => !off.isPentagon(c));
    const ring = (k0: number, k1: number) => VERTS.slice(0, 4).flatMap(v => { const p = off.vecToCell(v, res); return off.gridDisk(p, k1).filter(c => !off.gridDisk(p, k0 - 1).some(x => cellKey(x) === cellKey(c))); });
    const pent = pairs(VERTS.map(v => on.vecToCell(v, res)));
    pentOk &&= pent.every(x => Math.abs(x.s - x.k.weight) < 0.01);       // the rest are slivers of 5 more cells
    const f = dev(far);
    console.log(`  res ${res} -> ${res + 1}: share of an edge child inside its parent = weight +- ${pct(quantile(f, 0.5), 3)} (median of ${f.length / 6} random parents), +- ${pct(quantile(f, 0.99), 3)} (99 %)`
      + (res >= 6 ? `; 1 to 5 cells from a pentagon up to +- ${pct(Math.max(...dev(ring(1, 5))))}, 6 to 10 cells +- ${pct(Math.max(...dev(ring(6, 10))))}` : '')
      + `; pentagon parents: measured ${pct(pent[0].s)}, weight ${pct(pent[0].k.weight)}`);
  }
  check('equal pentagons: weight between a pentagon and its edge children', pentOk);
  // every child is shared out completely, so totals are kept when aggregating
  let sumOk = true;
  for (const res of [1, 2, 5]) for (const c of allCells(on, res)) sumOk &&= Math.abs(on.cellToParents(c).reduce((s, p) => s + p.weight, 0) - 1) < 1e-15
    && on.cellToParents(c).every(p => on.cellToChildren(p.cell).some(k => cellKey(k.cell) === cellKey(c) && k.weight === p.weight));
  check('equal pentagons: parent weights of every cell add up to 1', sumOk);
}
process.exit(failed ? 1 : 0);
