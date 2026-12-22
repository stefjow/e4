// Area shares over several levels: cellToChildren(id, res) and cellToParents(id, res).
// run: node test/weights.ts
import { HexGrid, VERTS, FACES, cellKey, type Cell, type Vec3 } from '../src/e4.ts';
import * as e4 from '../src/e4.ts';

const g = new HexGrid();
let failed = 0;
const check = (name: string, ok: boolean, info = '') => { console.log(`${ok ? 'ok  ' : 'FAIL'} ${name} ${info}`); if (!ok) failed++; };
const rnd = (() => { let s = 21; return () => ((s = (s * 48271) % 2147483647) / 2147483647); })();
const unit = (v: number[]): Vec3 => { const n = Math.hypot(...v); return [v[0] / n, v[1] / n, v[2] / n]; };
const randomVec = (): Vec3 => { const z = 2 * rnd() - 1, a = 2 * Math.PI * rnd(), r = Math.sqrt(1 - z * z); return [r * Math.cos(a), r * Math.sin(a), z]; };
/** a cell with its centre on an icosahedron edge */
const edgeCell = (res: number): Cell => { const n = 2 ** res, i = 1 + Math.floor(rnd() * (n - 1)); return g.canonical(res, Math.floor(rnd() * 20), [i, n - i, 0]); };

// ---- counts: whole + half cells. An edge cuts 1, 1, 3, 5, 11 cells in half; the rest of 4^d is whole.
const COUNTS = { hexagon: [[1, 6], [13, 6], [55, 18], [241, 30], [991, 66]], pentagon: [[1, 5], [11, 5], [46, 15], [201, 25], [826, 55]] };
{
  let ok = true, n = 0;
  const count = (c: Cell, d: number) => { const k = g.cellToChildren(c, c.res + d); return [k.filter(x => x.weight === 1).length, k.filter(x => x.weight === 0.5).length, k.length]; };
  for (let d = 1; d <= 5; d++) {
    const cells = [g.lonLatToCell([16.37, 48.21], 7), ...Array.from({ length: 6 }, () => g.vecToCell(randomVec(), 5)), ...Array.from({ length: 6 }, () => edgeCell(3))].filter(c => !g.isPentagon(c));
    for (const c of cells) { const [a, b, all] = count(c, d), [x, y] = COUNTS.hexagon[d - 1]; ok &&= a === x && b === y && all === x + y && a + b / 2 === 4 ** d; n++; }
    // a pentagon: its centre child has 5/6 of the area, like the pentagon itself
    for (const v of VERTS) { const [a, b, all] = count(g.vecToCell(v, 2), d), [x, y] = COUNTS.pentagon[d - 1]; ok &&= a === x && b === y && all === x + y && Math.abs(5 / 6 + (a - 1) + b / 2 - 5 / 6 * 4 ** d) < 1e-9; n++; }
  }
  check('whole and half cells, 1 to 5 levels', ok, `${n} cells, hexagon ${COUNTS.hexagon.map(x => x.join('+')).join(' ')}, pentagon ${COUNTS.pentagon.map(x => x.join('+')).join(' ')}`);
}
// ---- every cell is shared out completely, and children / parents are the same relation
for (const [name, grid] of [['default', g], ['equal pentagons', new HexGrid(undefined, { equalPentagons: true })]] as const) {
  let sumOk = true, invOk = true, n = 0;
  const cells = [...Array.from({ length: 300 }, () => g.vecToCell(randomVec(), 1 + Math.floor(rnd() * 9))), ...Array.from({ length: 200 }, () => edgeCell(1 + Math.floor(rnd() * 9))), ...VERTS.map(v => g.vecToCell(v, 6)), ...VERTS.flatMap(v => g.gridDisk(g.vecToCell(v, 6), 3))];
  for (const c of cells) for (let res = Math.max(0, c.res - 4); res <= c.res; res++) {
    const P = grid.cellToParents(c, res); n++;
    sumOk &&= P.length <= 2 && Math.abs(P.reduce((s, p) => s + p.weight, 0) - 1) < 1e-15 && new Set(P.map(p => cellKey(p.cell))).size === P.length;
    for (const p of P) { const k = grid.cellToChildren(p.cell, c.res).find(x => cellKey(x.cell) === cellKey(c)); invOk &&= !!k && k.weight === p.weight; }
  }
  check(`weights of a cell add up to 1, ${name}`, sumOk, `${n} cases`);
  check(`cellToChildren and cellToParents agree, ${name}`, invOk);
}
// ---- against geometry: sample points of a cell and look up which coarse cell they are in
{
  let worst = 0, n = 0;
  const cases = [...Array.from({ length: 60 }, () => g.vecToCell(randomVec(), 4 + Math.floor(rnd() * 5))), ...Array.from({ length: 60 }, () => edgeCell(4 + Math.floor(rnd() * 5))), ...VERTS.flatMap(v => g.gridRing(g.vecToCell(v, 6), 4).slice(0, 8))];
  for (const c of cases) for (const up of [1, 2, 3, 4]) {
    const R = g.cellToBoundaryVec(c, 1), ctr = g.cellToVec(c), hits = new Map<string, number>(), N = 40;
    // each of the 12 triangles centre - outline has the same area in the face plane; regular points inside each
    for (let t = 0; t < R.length; t++) for (let k = 0; k < N; k++) {
      let u = rnd(), v = rnd(); if (u + v > 1) { u = 1 - u; v = 1 - v; }
      const A = R[t], B = R[(t + 1) % R.length], key = cellKey(g.vecToCell(unit(ctr.map((x, i) => x + 0.998 * (u * (A[i] - x) + v * (B[i] - x)))), c.res - up));
      hits.set(key, (hits.get(key) ?? 0) + 1);
    }
    const P = new Map(g.cellToParents(c, c.res - up).map(p => [cellKey(p.cell), p.weight])), total = R.length * N;
    for (const key of new Set([...P.keys(), ...hits.keys()])) worst = Math.max(worst, Math.abs((P.get(key) ?? 0) - (hits.get(key) ?? 0) / total));
    n++;
  }
  check('weights vs sampled area shares', worst < 0.1, `${n} cases, largest difference ${worst.toFixed(3)} (480 points per cell)`);
}
// ---- defaults, limits, and the finest resolutions
{
  const throws = (f: () => unknown) => { try { f(); return false; } catch (e) { return e instanceof RangeError; } };
  const id = e4.lonLatToCell([16.37, 48.21], 9), same = (a: unknown, b: unknown) => JSON.stringify(a) === JSON.stringify(b);
  check('default = one level, own resolution = itself', same(e4.cellToChildren(id), e4.cellToChildren(id, 10)) && same(e4.cellToParents(id), e4.cellToParents(id, 8)) && same(e4.cellToChildren(id, 9), [{ id, weight: 1 }]) && same(e4.cellToParents(id, 9), [{ id, weight: 1 }]));
  check('invalid target resolutions throw a RangeError', [10, -1, 2.5, NaN].every(r => throws(() => e4.cellToParents(id, r))) && [8, 27, 9.5, NaN].every(r => throws(() => e4.cellToChildren(id, r))));
  let ok = true;
  for (let t = 0; t < 200; t++) for (const up of [0, 1, 5, 13, 25]) {
    const c = g.vecToCell(randomVec(), 26), P = g.cellToParents(c, up), ctr = g.vecToCell(g.cellToVec(c), up);
    ok &&= P.some(p => cellKey(p.cell) === cellKey(ctr)) && P.reduce((s, p) => s + p.weight, 0) === 1;
  }
  check('ancestors of resolution 26 cells contain the cell centre', ok);
}
process.exit(failed ? 1 : 0);
