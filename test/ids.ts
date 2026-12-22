// Cell ids and the tree behind them.
// run: node test/ids.ts
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { HexGrid, VERTS, cellKey, cellToId, idToCell, lonLatToVec, type Cell, type LonLat, type Vec3 } from '../src/e4.ts';
import * as e4 from '../src/e4.ts';

const g = new HexGrid();
let failed = 0;
const check = (name: string, ok: boolean, info = '') => { console.log(`${ok ? 'ok  ' : 'FAIL'} ${name} ${info}`); if (!ok) failed++; };
const rnd = (() => { let s = 77; return () => ((s = (s * 48271) % 2147483647) / 2147483647); })();
const randomVec = (): Vec3 => { const z = 2 * rnd() - 1, a = 2 * Math.PI * rnd(), r = Math.sqrt(1 - z * z); return [r * Math.cos(a), r * Math.sin(a), z]; };
function allCells(res: number): Cell[] {
  const start = g.vecToCell([0, 0, 1], res), seen = new Map([[cellKey(start), start]]), queue = [start];
  while (queue.length) for (const m of g.neighbors(queue.pop()!)) if (!seen.has(cellKey(m))) { seen.set(cellKey(m), m); queue.push(m); }
  return [...seen.values()];
}

// ---- vs python
{
  const ref = JSON.parse(readFileSync(new URL('./reference.json', import.meta.url), 'utf8')).ids as { lonlat: LonLat[]; res: Record<string, { id: string[]; center: LonLat[] }> };
  const dist = (a: Vec3, b: Vec3) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
  let same = 0, ties = 0, n = 0, eC = 0;
  for (const [res, R] of Object.entries(ref.res)) ref.lonlat.forEach((ll, k) => {
    const id = e4.lonLatToCell(ll, Number(res)), centre = lonLatToVec(e4.cellToLonLat(R.id[k]));
    n++;
    if (id === R.id[k]) same++;
    // a point exactly halfway between two cells may round either way (the midpoints of the icosahedron edges at res 0)
    else if (e4.cellNeighbors(id).includes(R.id[k]) && Math.abs(dist(lonLatToVec(ll), centre) - dist(lonLatToVec(ll), lonLatToVec(e4.cellToLonLat(id)))) < 1e-14) ties++;
    eC = Math.max(eC, dist(centre, lonLatToVec(R.center[k])));
  });
  check('ids vs python', same + ties === n && ties < 30, `${same}/${n}, ${ties} exact ties`);
  check('cell centres from ids vs python', eC < 1e-14, eC.toExponential(2));
}

// ---- frozen ids: ids are stored in archives, so an id must never change its meaning. This file is never regenerated.
{
  const text = readFileSync(new URL('./frozen_ids.json', import.meta.url), 'utf8');
  check('frozen_ids.json is untouched', createHash('sha256').update(text).digest('hex') === '30431d8e50b737428eb6f6b3ab7ddc72db6a1c32f28dff74d0820aedc1662484');
  const F = JSON.parse(text) as { points: { name: string; lonlat: LonLat; ids: Record<string, string> }[]; cells: { res: number; id: string; centre: LonLat }[] };
  const wrong: string[] = [];
  for (const p of F.points) for (const [res, id] of Object.entries(p.ids)) if (e4.lonLatToCell(p.lonlat, Number(res)) !== id) wrong.push(`${p.name} res ${res}`);
  let eC = 0;
  for (const c of F.cells) {
    if (e4.lonLatToCell(c.centre, c.res) !== c.id) wrong.push(c.id);
    const a = lonLatToVec(e4.cellToLonLat(c.id)), b = lonLatToVec(c.centre);
    eC = Math.max(eC, Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]));
  }
  check('frozen ids', wrong.length === 0, `${F.points.length} points at ${Object.keys(F.points[0].ids).length} resolutions, ${F.cells.length} cells ${wrong.slice(0, 5).join(', ')}`);
  check('frozen cell centres', eC < 3e-11, `${eC.toExponential(1)} (stored with 9 decimals)`);
}

// ---- every cell has one id, and the ids of a resolution are exactly the numbers of the scheme
for (const res of [0, 1, 2, 5]) {
  const ids = allCells(res).map(cellToId).sort(), want: string[] = [];
  for (let q = 0; q < 12; q++) for (let k = 0; k < (q < 10 ? 4 ** res : 1); k++) want.push(((BigInt(q) << 60n) | ((2n * BigInt(k) + 1n) << BigInt(59 - 2 * res))).toString(16).padStart(16, '0'));
  check(`all ids res ${res}`, JSON.stringify(ids) === JSON.stringify(want), `${ids.length}`);
}
// ---- round trip at every resolution
{
  let bad = 0;
  for (let res = 0; res <= 26; res++) for (const p of [...VERTS, ...Array.from({ length: 300 }, randomVec)]) {
    const c = g.vecToCell(p, res), id = cellToId(c);
    if (!/^[0-9a-f]{16}$/.test(id) || cellKey(idToCell(id)) !== cellKey(c) || e4.getResolution(id) !== res) bad++;
    if (res <= 13 && id.slice(8) !== '00000000') bad++;             // up to resolution 13 the first 8 digits say it all
  }
  check('id round trip res 0 to 26', bad === 0);
}

// ---- tree: one parent; 4 children = centre child + 3 edge children; ranges
{
  let ok = true, n = 0;
  for (const res of [0, 1, 2, 3, 4]) {
    const seen = new Map<string, string>();
    for (const c of allCells(res)) {
      const id = cellToId(c), kids = g.treeChildren(c), real = new Map(g.cellToChildren(c).map(k => [cellKey(k.cell), k.weight]));
      const end = id[0] === 'a' || id[0] === 'b';
      ok &&= kids.length === (end ? 1 : 4) && real.get(cellKey(kids[0])) === 1 && kids.slice(1).every(k => real.get(cellKey(k)) === 0.5);
      for (const k of kids) { ok &&= !seen.has(cellKey(k)) && cellToId(g.treeParent(k)) === id; seen.set(cellKey(k), id); n++; }
    }
    ok &&= seen.size === HexGrid.numCells(res + 1);
  }
  check('every cell has one tree parent, which contains at least half of it', ok, `${n} cells`);

  let rangeOk = true, posOk = true;
  for (let t = 0; t < 400; t++) {
    const res = Math.floor(rnd() * 20), up = Math.floor(rnd() * (res + 1)), id = cellToId(g.vecToCell(randomVec(), res));
    const anc = e4.treeParent(id, up), [lo, hi] = e4.idRange(anc);
    rangeOk &&= lo <= id && id <= hi && e4.getResolution(anc) === up && e4.treeParent(id, res) === id;
    const other = cellToId(g.vecToCell(randomVec(), res));
    rangeOk &&= (lo <= other && other <= hi) === (e4.treeParent(other, up) === anc);
    if (res <= 22) {
      const kids = e4.treeChildren(id, res + 4);
      // parent + position gives the id, as a bitmap with 4^k bits per parent needs it
      const base = (BigInt('0x' + id) >> BigInt(60 - 2 * res)) << 8n;
      posOk &&= kids.length === (id[0] >= 'a' ? 1 : 256) && kids.every((k, i) => BigInt('0x' + k) === (((base + BigInt(i)) << 1n) | 1n) << BigInt(59 - 2 * (res + 4)));
      posOk &&= [...kids].sort().every((k, i) => k === kids[i]);
    }
  }
  check('idRange = tree descendants', rangeOk);
  check('descendant ids = parent + position, in order', posOk);
}
// ---- corners only
{
  let ok = true;
  for (const res of [1, 4, 9]) for (const p of [...VERTS, ...Array.from({ length: 50 }, randomVec)]) {
    const c = g.vecToCell(p, res), all = g.cellToBoundaryVec(c), corners = g.cellToBoundaryVec(c, 0);
    ok &&= corners.length === (g.isPentagon(c) ? 5 : 6) && corners.every((v, k) => v.every((x, i) => x === all[2 * k][i]));
  }
  check('outline with corners only', ok);
}
process.exit(failed ? 1 : 0);
