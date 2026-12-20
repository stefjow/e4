// A5 cells covering a lon/lat box: node region_a5.mjs <res> <lon0> <lon1> <lat0> <lat1> <step-deg> <out.json>
import * as a5 from 'a5-js';
import { writeFileSync } from 'node:fs';
const [res, lon0, lon1, lat0, lat1, step] = process.argv.slice(2, 8).map(Number);
const cells = new Map();
for (let lat = lat0; lat <= lat1; lat += step)
  for (let lon = lon0; lon <= lon1; lon += step) {
    const c = a5.lonLatToCell([lon, lat], res);
    if (!cells.has(c)) cells.set(c, a5.cellToBoundary(c, { closedRing: false, segments: 6 }));
  }
writeFileSync(process.argv[8], JSON.stringify([...cells.values()]));
console.log(cells.size, 'cells');
