// Cells covering the visible part of the globe, as GeoJSON. Runs in the web worker.
import { HexGrid, cellKey, cellToId, lonLatToVec, vecToLonLat, R_EARTH_KM, type Cell, type LonLat, type Vec3 } from '../../src/e4.ts';

export interface CoverRequest {
  id: number;
  res: number;
  parent: boolean;            // also return the outlines of the next coarser resolution
  samples: number[];          // lon, lat pairs of on-globe screen samples
  spacingDeg: number;         // largest angular distance between neighbouring samples
  maxCells: number;
}
export interface CoverResult {
  id: number;
  res: number;
  cells: GeoJSON.FeatureCollection;
  parent: GeoJSON.FeatureCollection | null;
  ms: number;
  capped: boolean;
}

const grid = new HexGrid();
const DEG = Math.PI / 180;

/** densification per half edge so long edges follow the sphere */
const densFor = (res: number) => Math.max(1, 2 ** (6 - res));

/** elongation sqrt(lmax/lmin) and area (km^2) of a ring of unit vectors, via local Lambert azimuthal equal-area */
export function shapeOf(ring: Vec3[]): { el: number; area: number } {
  let c: Vec3 = [0, 0, 0];
  for (const v of ring) c = [c[0] + v[0], c[1] + v[1], c[2] + v[2]];
  const nc = Math.hypot(...c); c = [c[0] / nc, c[1] / nc, c[2] / nc];
  const ax: Vec3 = Math.abs(c[0]) <= Math.abs(c[1]) && Math.abs(c[0]) <= Math.abs(c[2]) ? [1, 0, 0] : Math.abs(c[1]) <= Math.abs(c[2]) ? [0, 1, 0] : [0, 0, 1];
  let e1: Vec3 = [ax[1] * c[2] - ax[2] * c[1], ax[2] * c[0] - ax[0] * c[2], ax[0] * c[1] - ax[1] * c[0]];
  const n1 = Math.hypot(...e1); e1 = [e1[0] / n1, e1[1] / n1, e1[2] / n1];
  const e2: Vec3 = [c[1] * e1[2] - c[2] * e1[1], c[2] * e1[0] - c[0] * e1[2], c[0] * e1[1] - c[1] * e1[0]];
  const P = ring.map(v => {
    const k = Math.sqrt(2 / (1 + v[0] * c[0] + v[1] * c[1] + v[2] * c[2]));
    return [k * (v[0] * e1[0] + v[1] * e1[1] + v[2] * e1[2]), k * (v[0] * e2[0] + v[1] * e2[1] + v[2] * e2[2])];
  });
  let A = 0, cx = 0, cy = 0;
  for (let i = 0; i < P.length; i++) {
    const [x, y] = P[i], [xn, yn] = P[(i + 1) % P.length], cr = x * yn - xn * y;
    A += cr; cx += (x + xn) * cr; cy += (y + yn) * cr;
  }
  A /= 2; cx /= 6 * A; cy /= 6 * A;
  let Ixx = 0, Iyy = 0, Ixy = 0;
  for (let i = 0; i < P.length; i++) {
    const x = P[i][0] - cx, y = P[i][1] - cy, xn = P[(i + 1) % P.length][0] - cx, yn = P[(i + 1) % P.length][1] - cy;
    const cr = x * yn - xn * y;
    Ixx += (y * y + y * yn + yn * yn) * cr; Iyy += (x * x + x * xn + xn * xn) * cr; Ixy += (x * yn + 2 * x * y + 2 * xn * yn + xn * y) * cr;
  }
  Ixx /= 12; Iyy /= 12; Ixy /= 24;
  const tr = (Ixx + Iyy) / 2, d = Math.sqrt(((Ixx - Iyy) / 2) ** 2 + Ixy ** 2);
  return { el: Math.sqrt((tr + d) / (tr - d)), area: Math.abs(A) * R_EARTH_KM ** 2 };
}

/** unwrap longitudes and close polar cells over the pole */
function toRing(lonlat: LonLat[]): LonLat[] {
  const ring = lonlat.map(p => [p[0], p[1]] as LonLat);
  for (let k = 1; k < ring.length; k++) {
    let d = ring[k][0] - ring[k - 1][0];
    d -= 360 * Math.round(d / 360);
    ring[k][0] = ring[k - 1][0] + d;
  }
  let d = ring[0][0] - ring[ring.length - 1][0];
  d -= 360 * Math.round(d / 360);
  const total = ring[ring.length - 1][0] + d - ring[0][0];
  if (Math.abs(total) > 180) {       // the ring winds around a pole
    const last = ring[ring.length - 1][0] + d;
    const pole = ring.reduce((s, p) => s + p[1], 0) > 0 ? 90 : -90;
    ring.push([last, ring[0][1]], [last, pole], [ring[0][0], pole]);
  }
  ring.push([ring[0][0], ring[0][1]]);
  return ring;
}

class Visibility {
  private s: Vec3[];
  private cosD: number;
  constructor(samples: number[], marginRad: number) {
    this.s = [];
    for (let k = 0; k < samples.length; k += 2) this.s.push(lonLatToVec([samples[k], samples[k + 1]]));
    this.cosD = Math.cos(Math.min(marginRad, Math.PI));
  }
  test(v: Vec3): boolean {
    for (const s of this.s) if (s[0] * v[0] + s[1] * v[1] + s[2] * v[2] > this.cosD) return true;
    return false;
  }
  seeds(): LonLat[] { return this.s.map(vecToLonLat); }
}

function coverCells(req: CoverRequest) {
  const cellRad = Math.sqrt(HexGrid.cellAreaKm2(req.res) / Math.PI) * 1.3 / R_EARTH_KM;
  const vis = new Visibility(req.samples, req.spacingDeg * DEG * 0.8 + cellRad);
  const seen = new Map<string, Cell>(), queue: Cell[] = [];
  for (const s of vis.seeds()) { const c = grid.lonLatToCell(s, req.res); if (!seen.has(cellKey(c))) { seen.set(cellKey(c), c); queue.push(c); } }
  const keep: Cell[] = [];
  while (queue.length) {
    const c = queue.pop()!;
    if (!vis.test(grid.cellToVec(c))) continue;
    keep.push(c);
    if (keep.length > req.maxCells) return { features: [], capped: true };
    for (const m of grid.neighbors(c)) { const k = cellKey(m); if (!seen.has(k)) { seen.set(k, m); queue.push(m); } }
  }
  const dens = densFor(req.res);
  const features: GeoJSON.Feature[] = keep.map(c => {
    const ring = grid.cellToBoundaryVec(c, dens);
    const { el } = shapeOf(dens > 1 ? ring.filter((_, k) => k % dens === 0) : ring);
    const [lon, lat] = grid.cellToLonLat(c);
    return {
      type: 'Feature',
      properties: { id: cellToId(c), res: c.res, el, area: grid.areaKm2(c), pent: grid.isPentagon(c) ? 1 : 0, lon, lat },
      geometry: { type: 'Polygon', coordinates: [toRing(ring.map(vecToLonLat))] },
    };
  });
  return { features, capped: false };
}

export function cover(req: CoverRequest): CoverResult {
  const t0 = performance.now();
  const cells = coverCells(req);
  const parent = req.parent && req.res > 0 && !cells.capped ? coverCells({ ...req, res: req.res - 1 }) : null;
  return {
    id: req.id, res: req.res,
    cells: { type: 'FeatureCollection', features: cells.features },
    parent: parent ? { type: 'FeatureCollection', features: parent.features } : null,
    ms: performance.now() - t0,
    capped: cells.capped,
  };
}
