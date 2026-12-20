// Sample random points on the sphere, collect the A5 and H3 cells that contain them,
// write their boundaries as JSON for measure.py.
// usage: node sample_cells.mjs <a5-res> <h3-res> <n-points> <out.json>
import * as a5 from 'a5-js';
import * as h3 from 'h3-js';
import { writeFileSync } from 'node:fs';

const [a5res, h3res, n, out] = [+process.argv[2], +process.argv[3], +process.argv[4], process.argv[5]];

// deterministic PRNG (mulberry32)
let s = 12345;
const rnd = () => { s |= 0; s = (s + 0x6D2B79F5) | 0; let t = Math.imul(s ^ (s >>> 15), 1 | s);
  t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };

const a5cells = new Map(), h3cells = new Map();
for (let i = 0; i < n; i++) {
  const lon = rnd() * 360 - 180;
  const lat = Math.asin(2 * rnd() - 1) * 180 / Math.PI;   // uniform on the sphere
  const c = a5.lonLatToCell([lon, lat], a5res);
  if (!a5cells.has(c)) a5cells.set(c, a5.cellToBoundary(c, { closedRing: false, segments: 8 }));
  const h = h3.latLngToCell(lat, lon, h3res);
  if (!h3cells.has(h)) h3cells.set(h, h3.cellToBoundary(h, true));   // [lng, lat]
}
writeFileSync(out, JSON.stringify({
  a5: { res: a5res, area_m2: a5.cellArea(a5res), cells: [...a5cells.values()] },
  h3: { res: h3res, cells: [...h3cells.values()] },
}));
console.log(`a5 res ${a5res}: ${a5cells.size} cells, h3 res ${h3res}: ${h3cells.size} cells`);
