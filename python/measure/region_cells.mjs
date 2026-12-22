// H3, A5 and E4 cells around some places, for compare_grids.py: node region_cells.mjs <radius-km> <out.json>
import { createRequire } from 'node:module';
import { writeFileSync } from 'node:fs';
import * as a5 from 'a5-js';
import * as e4 from '../../src/e4.ts';
const h3 = createRequire(import.meta.url)('h3-js');

const PLACES = { Seoul: [126.98, 37.57], Sydney: [151.21, -33.87] };
const GRIDS = {
  'H3|6': { at: p => h3.latLngToCell(p[1], p[0], 6), ring: c => h3.cellToBoundary(c, true).slice(0, -1) },
  'A5|10': { at: p => a5.lonLatToCell(p, 10), ring: c => a5.cellToBoundary(c, { closedRing: false, segments: 4 }) },
  'E4|10': { at: p => e4.lonLatToCell(p, 10), ring: c => e4.cellToBoundary(c).slice(0, -1) },
};
const radius = Number(process.argv[2]), out = [];
for (const [place, [lon, lat]] of Object.entries(PLACES)) for (const [key, g] of Object.entries(GRIDS)) {
  const cells = new Map(), dLat = radius / 111, dLon = dLat / Math.cos(lat * Math.PI / 180), step = 1 / 40;
  for (let y = -1; y <= 1; y += step) for (let x = -1; x <= 1; x += step) { const c = g.at([lon + x * dLon, lat + y * dLat]); if (!cells.has(c)) cells.set(c, g.ring(c)); }
  const [grid, res] = key.split('|');
  out.push({ place, lonlat: [lon, lat], grid, res: Number(res), centre: g.ring(g.at([lon, lat])), cells: [...cells.values()] });
}
writeFileSync(process.argv[3], JSON.stringify(out));
console.log(out.map(o => `${o.place} ${o.grid} ${o.cells.length}`).join(', '));
