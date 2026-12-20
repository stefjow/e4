// How resolutions stack: for random points, which res-(r+1) child lies in which res-r parent.
import { HexGrid, VERTS, cellKey, type Vec3 } from '../src/e4.ts';
import * as e4 from '../src/e4.ts';
const g = new HexGrid();
const r = 6;
let s = 11;
const rnd = Math.random;   // (the LCG above loses precision in float64)
// per child: counts of parents its points fall into
const hits = new Map<string, Map<string, number>>();
const kind = new Map<string, string>();
for (let t = 0; t < 400000; t++) {
  // points in a small cap around lon 15, lat 48 (+- ~6 deg)
  const lon = 15 + (rnd() - 0.5) * 12, lat = 48 + (rnd() - 0.5) * 8;
  const parent = g.lonLatToCell([lon, lat], r), child = g.lonLatToCell([lon, lat], r + 1);
  const ck = cellKey(child);
  if (!hits.has(ck)) hits.set(ck, new Map());
  const m = hits.get(ck)!; m.set(cellKey(parent), (m.get(cellKey(parent)) ?? 0) + 1);
  const w = [child.i, child.j, 2 ** (r + 1) - child.i - child.j];
  kind.set(ck, w.every(x => x % 2 === 0) ? 'centre' : 'edge');
}
const keyToCell = (k: string) => { const [res, face, i, j] = k.split('/').map(Number); return { res, face, i, j }; };
const stats = { centre: { n: 0, parents: [] as number[], share: [] as number[] }, edge: { n: 0, parents: [] as number[], share: [] as number[] } };
for (const [ck, m] of hits) {
  const tot = [...m.values()].reduce((a, b) => a + b, 0);
  const [clon, clat] = g.cellToLonLat(hits.has(ck) ? keyToCell(ck) : keyToCell(ck));
  if (Math.abs(clon - 15) > 4 || Math.abs(clat - 48) > 2.5) continue;   // only children well inside the sampling box
  const st = stats[kind.get(ck) as 'centre' | 'edge'];
  st.n++; st.parents.push(m.size); st.share.push(Math.max(...m.values()) / tot);
}
for (const [k, st] of Object.entries(stats)) {
  const avg = (a: number[]) => a.reduce((x, y) => x + y, 0) / a.length;
  console.log(`${k} children: ${st.n}, parents per child min/max ${Math.min(...st.parents)}/${Math.max(...st.parents)}, largest share mean ${avg(st.share).toFixed(3)} (min ${Math.min(...st.share).toFixed(3)}, max ${Math.max(...st.share).toFixed(3)})`);
}
// exact check of the geometry: edge child corners coincide with parent corners
const P = g.lonLatToCell([15, 48], r);
const pb = g.cellToBoundaryVec(P, 1).filter((_, k) => k % 2 === 0);      // 6 parent corners
let minD = Infinity, matched = 0;
const two = (c: typeof P) => ({ res: r + 1, face: c.face, i: 2 * c.i, j: 2 * c.j });
const centreChild = two(P);
for (const ch of g.neighbors(centreChild)) {
  const cb = g.cellToBoundaryVec(ch, 1).filter((_, k) => k % 2 === 0);
  for (const pc of pb) { const d = Math.min(...cb.map(v => Math.hypot(v[0] - pc[0], v[1] - pc[1], v[2] - pc[2]))); if (d < 1e-12) matched++; minD = Math.min(minD, d); }
}
console.log(`parent corners that are also corners of the 6 edge children: ${matched} (expect 12 = each corner shared by 2 edge children)`);

// cellToChildren / cellToParents: consistency, weights and area bookkeeping, incl. face edges and pentagons
let ok = true, nTested = 0;
const area = (c: { res: number; face: number; i: number; j: number }) => (g.isPentagon(c) ? 5 / 6 : 1);
const cases = [g.lonLatToCell([15, 48], 6), g.vecToCell([0, 0, 1], 5), g.vecToCell([1, 0, 0], 9)];
for (let v = 0; v < 12; v++) cases.push(g.vecToCell(VERTS[v], 4));
for (let t = 0; t < 300; t++) {
  const p: Vec3 = [Math.random() - 0.5, Math.random() - 0.5, Math.random() - 0.5];
  const n = Math.hypot(...p);
  cases.push(g.vecToCell(p.map(x => x / n) as Vec3, 1 + Math.floor(Math.random() * 10)));
}
for (const P of cases) {
  const kids = g.cellToChildren(P);
  // child area inside the parent = 4 x parent area in child units (pentagon: 4 * 5/6)
  const inside = kids.reduce((s, k) => s + k.weight * area(k.cell), 0);
  ok &&= Math.abs(inside - 4 * area(P)) < 1e-12;
  for (const k of kids) {
    const pars = g.cellToParents(k.cell);
    const mine = pars.find(x => cellKey(x.cell) === cellKey(P));
    ok &&= !!mine && mine.weight === k.weight && pars.reduce((s, x) => s + x.weight, 0) === 1;
  }
  nTested++;
}
console.log(`children/parents bookkeeping on ${nTested} cells (incl. 12 pentagons, face edges): ${ok ? 'ok' : 'FAIL'}`);
if (!ok) process.exit(1);

// functional API (hex ids)
{
  const id = e4.lonLatToCell([16.37, 48.21], 9);
  const back = e4.lonLatToCell(e4.cellToLonLat(id), 9);
  const kids = e4.cellToChildren(id);
  const fnOk = back === id && e4.getResolution(id) === 9 && !e4.isPentagon(id) && e4.cellNeighbors(id).length === 6
    && kids.length === 7 && kids.every(k => e4.cellToParents(k.id).some(p => p.id === id))
    && e4.cellToBoundary(id).length === 13 && e4.getNumCells(2) === 162 && Math.abs(e4.cellArea(0) - 4 * Math.PI * 6371007.2 ** 2 / 10) < 1;
  console.log(`functional API (${id}): ${fnOk ? 'ok' : 'FAIL'}`);
  if (!fnOk) process.exit(1);
}
