// E4: exactly equal-area hexagon grid on an icosahedron with a shape-optimised projection.
// TypeScript port of ../python/e4.py (see ../README.md for the maths and the measurements).
//
//   sphere -> face plane = Phi o S
//   S   : Snyder-type polyhedral equal-area map, apex at the face centre (exact)
//   Phi : area-preserving flow (implicit midpoint rule = symplectic = exactly area preserving)
//   grid: aperture-4 hexagons, resolution r has n = 2^r lattice steps per face edge, 10*4^r + 2 cells,
//         12 pentagons at the icosahedron vertices (5/6 of the hexagon area, all at sea)

export type Vec3 = [number, number, number];
export type LonLat = [number, number];
/** Canonical cell: lattice point (i, j, k = 2^res - i - j) in face `face`. Edge and vertex points belong to the lowest face index. */
export interface Cell { res: number; face: number; i: number; j: number }

// ------------------------------------------------------------------ fitted constants
/** Stream-function polynomial P(u, w) = sum c[i][j] u^i w^j, fitted by optimize.py (fits/deg2_p4.npy). */
export const FLOW_COEFFS: number[][] = [
  [0.04040498730722849, 0.040563730027465925, 0.0005552505892195416],
  [-0.07408657155441013, -0.03233723045819263, 0.021385486371536623],
  [0.047223757933181724, -0.016732251410875695, -0.011745646348796128],
];
export const FLOW_STEPS = 4;
/** Icosahedron orientation from orient.py (WGS84 position of vertex 0, azimuth to vertex 1): all 12 vertices >= 190 km from land. */
export const ORIENTATION = { lat: 32.897875, lon: 17.200689, az: 15.32087 };
/** Authalic Earth radius (km): sphere with the same area as WGS84. */
export const R_EARTH_KM = 6371.0072;

/** Finest resolution: i and j have 27 bits each in the cell id. */
export const MAX_RES = 26;
function checkRes(res: number): void {
  if (!Number.isInteger(res) || res < 0 || res > MAX_RES) throw new RangeError(`resolution must be an integer from 0 to ${MAX_RES}, got ${res}`);
}
function checkLonLat([lon, lat]: LonLat): void {
  if (!Number.isFinite(lon) || !(lat >= -90 && lat <= 90)) throw new RangeError(`invalid [lon, lat]: [${lon}, ${lat}]`);
}

// ------------------------------------------------------------------ vector helpers
const dot = (a: Vec3, b: Vec3) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a: Vec3, b: Vec3): Vec3 => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const add = (a: Vec3, b: Vec3): Vec3 => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const sub = (a: Vec3, b: Vec3): Vec3 => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const scale = (a: Vec3, s: number): Vec3 => [a[0] * s, a[1] * s, a[2] * s];
const norm = (a: Vec3) => Math.sqrt(dot(a, a));
const unit = (a: Vec3): Vec3 => scale(a, 1 / norm(a));
const DEG = Math.PI / 180;

// ------------------------------------------------------------------ WGS84 <-> authalic sphere
// Longitude and latitude are WGS84. The grid lives on the authalic sphere (same area as the ellipsoid). The authalic
// latitude maps the ellipsoid onto that sphere without changing areas, so the cells are equal area on WGS84 itself.
// authalic = geodetic + sum_k TO_AUTHALIC[k-1] sin(2k geodetic), and the reverse with TO_GEODETIC: coefficients from
// ../python/authalic_coeffs.py, exact to double precision.
const TO_AUTHALIC = [-0.00223920983867864, 2.1308606513249166e-06, -2.559257686315982e-09, 3.3701964315252174e-12, -4.6674637084938796e-15, 6.610074204178491e-18];
const TO_GEODETIC = [0.002239208996354166, 2.883197804860851e-06, 5.086220739922927e-09, 1.0201812400881678e-11, 2.194465493204508e-14, 4.943893945891761e-17];
/** lat + sum_k c[k-1] sin(2k lat) in degrees (Clenshaw summation) */
function latSeries(c: number[], lat: number): number {
  const x = lat * DEG, c2 = 2 * Math.cos(2 * x);
  let b1 = 0, b2 = 0;
  for (let k = c.length - 1; k >= 0; k--) { const b = c[k] + c2 * b1 - b2; b2 = b1; b1 = b; }
  return (x + b1 * Math.sin(2 * x)) / DEG;
}
/** authalic latitude of a WGS84 latitude (degrees); they differ by up to 0.128 degrees */
export const geodeticToAuthalic = (lat: number): number => latSeries(TO_AUTHALIC, lat);
/** WGS84 latitude of an authalic latitude (degrees) */
export const authalicToGeodetic = (lat: number): number => latSeries(TO_GEODETIC, lat);

/** WGS84 [lon, lat] -> unit vector on the authalic sphere */
export function lonLatToVec([lon, lat]: LonLat): Vec3 {
  const la = geodeticToAuthalic(lat) * DEG, lo = lon * DEG;
  return [Math.cos(la) * Math.cos(lo), Math.cos(la) * Math.sin(lo), Math.sin(la)];
}
/** vector on the authalic sphere -> WGS84 [lon, lat] */
export function vecToLonLat(v: Vec3): LonLat {
  return [Math.atan2(v[1], v[0]) / DEG, authalicToGeodetic(Math.asin(Math.max(-1, Math.min(1, v[2] / norm(v)))) / DEG)];
}

// ------------------------------------------------------------------ icosahedron
function buildIcosahedron(o: { lat: number; lon: number; az: number }) {
  const z = 1 / Math.sqrt(5), r = Math.sqrt(1 - z * z);
  const V: Vec3[] = [[0, 0, 1]];
  for (let k = 0; k < 5; k++) V.push([r * Math.cos(2 * Math.PI * k / 5), r * Math.sin(2 * Math.PI * k / 5), z]);
  for (let k = 0; k < 5; k++) V.push([r * Math.cos(2 * Math.PI * (k + 0.5) / 5), r * Math.sin(2 * Math.PI * (k + 0.5) / 5), -z]);
  V.push([0, 0, -1]);
  const t0 = lonLatToVec([o.lon, o.lat]);
  const north = unit(sub([0, 0, 1], scale(t0, t0[2])));
  const east = cross(north, t0);
  const d = Math.atan(2), az = o.az * DEG;
  const t1 = add(scale(t0, Math.cos(d)), scale(add(scale(north, Math.cos(az)), scale(east, Math.sin(az))), Math.sin(d)));
  const frame = (a: Vec3, b: Vec3): Vec3[] => {   // columns a, b', a x b'
    const bp = unit(sub(b, scale(a, dot(a, b))));
    return [a, bp, cross(a, bp)];
  };
  const F1 = frame(t0, t1), F0 = frame(V[0], V[1]);
  // R = F1 * F0^T ; v' = R v = sum_c F1[c] * (F0[c] . v)
  const verts = V.map(v => {
    let out: Vec3 = [0, 0, 0];
    for (let c = 0; c < 3; c++) out = add(out, scale(F1[c], dot(F0[c], v)));
    return out;
  });
  const faces: [number, number, number][] = [];
  const c5 = 1 / Math.sqrt(5);
  const isEdge = (a: number, b: number) => Math.abs(dot(verts[a], verts[b]) - c5) < 1e-9;
  for (let i = 0; i < 12; i++)
    for (let j = i + 1; j < 12; j++)
      for (let k = j + 1; k < 12; k++)
        if (isEdge(i, j) && isEdge(j, k) && isEdge(i, k))
          faces.push(dot(verts[i], cross(verts[j], verts[k])) < 0 ? [i, k, j] : [i, j, k]);
  if (faces.length !== 20) throw new Error('icosahedron');
  return { verts, faces };
}

export const { verts: VERTS, faces: FACES } = buildIcosahedron(ORIENTATION);
const FV: Vec3[][] = FACES.map(f => f.map(v => VERTS[v]));                 // face vertices A, B, C
const FO: Vec3[] = FV.map(([a, b, c]) => unit(add(add(a, b), c)));           // face centres
const FE2: Vec3[] = FV.map(([a], f) => unit(sub(a, scale(FO[f], dot(a, FO[f])))));
const FE1: Vec3[] = FE2.map((e2, f) => cross(e2, FO[f]));
/** faces around each vertex */
const VERT_FACES: number[][] = VERTS.map((_, v) => FACES.map((f, i) => (f.includes(v) ? i : -1)).filter(i => i >= 0));

// planar face triangle with area pi/5 (= sphere area / 20), centre at the origin
const R_IN = Math.sqrt(Math.PI / (15 * Math.sqrt(3)));
const R_V = 2 * R_IN;
const PLANAR: [number, number][] = [90, 210, 330].map(a => [R_V * Math.cos(a * DEG), R_V * Math.sin(a * DEG)]);
const SECT_X = [0, 0, 1, 1, 2, 2];
const SECT_Y = [2, 1, 0, 2, 1, 0];
// per-sector planar frames: X' (vertex), M' (edge midpoint), em = unit(M'), ey = unit(X' - (X'.em) em)
const SECT = SECT_X.map((x, s) => {
  const Xp = PLANAR[x], y = SECT_Y[s];
  const Mp: [number, number] = [(PLANAR[x][0] + PLANAR[y][0]) / 2, (PLANAR[x][1] + PLANAR[y][1]) / 2];
  const lm = Math.hypot(Mp[0], Mp[1]);
  const em: [number, number] = [Mp[0] / lm, Mp[1] / lm];
  const px = Xp[0] * em[0] + Xp[1] * em[1];
  const eyr: [number, number] = [Xp[0] - px * em[0], Xp[1] - px * em[1]];
  const le = Math.hypot(eyr[0], eyr[1]);
  return { Xp, Mp, em, ey: [eyr[0] / le, eyr[1] / le] as [number, number] };
});

function sector(x: number, y: number): number {
  let ang = (Math.atan2(y, x) / DEG - 30) % 360;
  if (ang < 0) ang += 360;
  return Math.min(Math.floor(ang / 60), 5);
}

function sphExcess(a: Vec3, b: Vec3, c: Vec3): number {
  return 2 * Math.atan2(Math.abs(dot(a, cross(b, c))), 1 + dot(a, b) + dot(b, c) + dot(c, a));
}

// ------------------------------------------------------------------ area-preserving flow
type Poly = number[][];   // c[i][j] -> u^i w^j

function polyMul(a: Poly, b: Poly): Poly {
  const out: Poly = Array.from({ length: a.length + b.length - 1 }, () => new Array(a[0].length + b[0].length - 1).fill(0));
  a.forEach((row, i) => row.forEach((x, j) => b.forEach((rb, k) => rb.forEach((y, l) => { out[i + k][j + l] += x * y; }))));
  return out;
}
const dU = (p: Poly): Poly => p.slice(1).map((row, i) => row.map(x => x * (i + 1)));
const dW = (p: Poly): Poly => p.map(row => row.slice(1).map((x, j) => x * (j + 1)));
const neg = (p: Poly): Poly => p.map(row => row.map(x => -x));

// psi = w (1-u) (sqrt3 u - w) * P(u, w)  -> zero on the edges of the 1/6 face triangle
const S3 = Math.sqrt(3);
const B_POLY: Poly = [[0, 0, -1], [0, S3, 1], [0, -S3, 0]];

class Flow {
  readonly zero: boolean;
  readonly steps: number;
  private vu: Poly; private vw: Poly;                 // velocity: du/dt = psi_w, dw/dt = -psi_u
  private j11: Poly; private j12: Poly; private j21: Poly; private j22: Poly;   // Jacobian of the velocity
  constructor(coeffs: Poly, steps: number) {
    this.zero = coeffs.every(r => r.every(x => x === 0));
    this.steps = steps;
    const psi = polyMul(B_POLY, coeffs);
    this.vu = dW(psi); this.vw = neg(dU(psi));
    this.j11 = dU(this.vu); this.j12 = dW(this.vu); this.j21 = dU(this.vw); this.j22 = dW(this.vw);
  }
  private static ev(c: Poly, up: number[], wp: number[]): number {
    let s = 0;
    for (let i = 0; i < c.length; i++) { const row = c[i]; let t = 0; for (let j = 0; j < row.length; j++) t += row[j] * wp[j]; s += t * up[i]; }
    return s;
  }
  /** integrate the flow for time `dir` (+1 forward, -1 inverse); returns [u, w] */
  run(u: number, w: number, dir: number): [number, number] {
    if (this.zero) return [u, w];
    const h = dir / this.steps, up = [1, 0, 0, 0, 0, 0], wp = [1, 0, 0, 0, 0, 0];
    const pw = (a: number, b: number) => { for (let k = 1; k < 6; k++) { up[k] = up[k - 1] * a; wp[k] = wp[k - 1] * b; } };
    for (let s = 0; s < this.steps; s++) {
      // implicit midpoint: y = x + h/2 v(y), x_next = 2y - x ; Newton on G(y) = y - x - h/2 v(y)
      pw(u, w);
      let yu = u + h / 2 * Flow.ev(this.vu, up, wp), yw = w + h / 2 * Flow.ev(this.vw, up, wp);
      for (let it = 0; it < 30; it++) {
        pw(yu, yw);
        const gu = yu - u - h / 2 * Flow.ev(this.vu, up, wp), gw = yw - w - h / 2 * Flow.ev(this.vw, up, wp);
        const a = 1 - h / 2 * Flow.ev(this.j11, up, wp), b = -h / 2 * Flow.ev(this.j12, up, wp);
        const c = -h / 2 * Flow.ev(this.j21, up, wp), d = 1 - h / 2 * Flow.ev(this.j22, up, wp);
        const det = a * d - b * c;
        const du = (d * gu - b * gw) / det, dw = (a * gw - c * gu) / det;
        yu -= du; yw -= dw;
        if (Math.abs(du) + Math.abs(dw) < 1e-12) break;   // Newton: remaining error ~ (1e-12)^2
      }
      u = 2 * yu - u; w = 2 * yw - w;
    }
    return [u, w];
  }
}

// ------------------------------------------------------------------ projection
export class Projection {
  readonly flow: Flow;
  constructor(coeffs: Poly = FLOW_COEFFS, steps = FLOW_STEPS) { this.flow = new Flow(coeffs, steps); }

  /** unit vector -> face and planar coordinates */
  forward(p: Vec3): { face: number; x: number; y: number } {
    let face = 0, best = -2;
    for (let f = 0; f < 20; f++) { const d = dot(p, FO[f]); if (d > best) { best = d; face = f; } }
    return { face, ...this.forwardInFace(p, face) };
  }

  /** planar coordinates of p in face `face` (p must lie on that face, possibly on its edge) */
  forwardInFace(p: Vec3, face: number): { x: number; y: number } {
    const O = FO[face];
    const s = sector(dot(p, FE1[face]), dot(p, FE2[face]));
    const X = FV[face][SECT_X[s]], M = unit(add(X, FV[face][SECT_Y[s]]));
    const { Xp, Mp, em, ey } = SECT[s];
    const cOP = dot(O, p);
    let px = 0, py = 0;
    if (cOP < 1 - 1e-15) {
      let Q = unit(cross(cross(O, p), cross(X, M)));
      if (dot(Q, p) < 0) Q = scale(Q, -1);
      const t = sphExcess(O, X, Q) / sphExcess(O, X, M);
      const sr = Math.sqrt(Math.max(1 - cOP, 0) / (1 - dot(O, Q)));
      px = sr * (Xp[0] + t * (Mp[0] - Xp[0]));
      py = sr * (Xp[1] + t * (Mp[1] - Xp[1]));
    }
    const [u, w] = this.flow.run((px * em[0] + py * em[1]) / R_IN, (px * ey[0] + py * ey[1]) / R_IN, 1);
    return { x: R_IN * (u * em[0] + w * ey[0]), y: R_IN * (u * em[1] + w * ey[1]) };
  }

  /** face and planar coordinates -> unit vector */
  inverse(face: number, x: number, y: number): Vec3 {
    const s = sector(x, y);
    const { Xp, Mp, em, ey } = SECT[s];
    const [u, w] = this.flow.run((x * em[0] + y * em[1]) / R_IN, (x * ey[0] + y * ey[1]) / R_IN, -1);
    const px = R_IN * (u * em[0] + w * ey[0]), py = R_IN * (u * em[1] + w * ey[1]);
    const O = FO[face];
    const rp = Math.hypot(px, py);
    if (rp < 1e-300) return [O[0], O[1], O[2]];
    const X = FV[face][SECT_X[s]], M = unit(add(X, FV[face][SECT_Y[s]]));
    const Dx = Mp[0] - Xp[0], Dy = Mp[1] - Xp[1];
    const t = -(Xp[0] * py - Xp[1] * px) / (Dx * py - Dy * px);
    const qx = Xp[0] + t * Dx, qy = Xp[1] + t * Dy;
    const sr = rp / Math.hypot(qx, qy);
    const k = Math.tan(t * sphExcess(O, X, M) / 2);
    const W = unit(sub(M, scale(X, dot(M, X))));
    const Dd = Math.abs(dot(O, cross(X, W))), a = 1 + dot(O, X), b = dot(O, W);
    const phi = 2 * Math.atan2(k * a, Dd - k * b);
    const Q = add(scale(X, Math.cos(phi)), scale(W, Math.sin(phi)));
    const cOQ = dot(O, Q);
    const rho = Math.acos(Math.max(-1, Math.min(1, 1 - sr * sr * (1 - cOQ))));
    let U = sub(Q, scale(O, cOQ));
    const nU = norm(U);
    U = nU > 0 ? scale(U, 1 / nU) : [0, 0, 0];
    return add(scale(O, Math.cos(rho)), scale(U, Math.sin(rho)));
  }
}

// ------------------------------------------------------------------ equal-area pentagons (optional)
/**
 * In the face plane a pentagon has 5/6 of a hexagon's area. This map of the face plane onto itself gives every cell
 * of resolution n = 2^res the same area. Each third of a face (the part nearest to one vertex X) is mapped onto
 * itself along the rays from X. With s = 0 at X and s = 1 on the far side (face centre to edge midpoints), the
 * pentagon is s <= 1/n, and
 *   s'^2 = 6 n^2 s^2 / (5 n^2 + 1)          inside the pentagon  (areas times 6/5 a)
 *   s'^2 = (5 n^2 s^2 + 1) / (5 n^2 + 1)    outside              (areas times a),   a = 5 n^2 / (5 n^2 + 1)
 * dir = 1: lattice plane -> equal-area plane, dir = -1: back.
 */
function pentagonWarp(x: number, y: number, n: number, dir: 1 | -1): [number, number] {
  const { em, ey } = SECT[sector(x, y)];
  const u = (x * em[0] + y * em[1]) / R_IN, w = (x * ey[0] + y * ey[1]) / R_IN;
  const s = 1 - w / S3, k = 5 * n * n;
  const f = Math.sqrt(dir > 0
    ? (s * n <= 1 ? 6 * n * n / (k + 1) : (k + 1 / (s * s)) / (k + 1))
    : (s * s * (k + 1) <= 6 ? (k + 1) / (6 * n * n) : Math.max(k + 1 - 1 / (s * s), 0) / k));
  const u2 = 1 + f * (u - 1), w2 = S3 + f * (w - S3);                // along the ray from X = (1, sqrt 3)
  return [R_IN * (u2 * em[0] + w2 * ey[0]), R_IN * (u2 * em[1] + w2 * ey[1])];
}

// ------------------------------------------------------------------ barycentric helpers
const [PA, PB, PC] = PLANAR;
const DET_B = (PB[1] - PC[1]) * (PA[0] - PC[0]) + (PC[0] - PB[0]) * (PA[1] - PC[1]);
function bary(x: number, y: number): [number, number, number] {
  const l0 = ((PB[1] - PC[1]) * (x - PC[0]) + (PC[0] - PB[0]) * (y - PC[1])) / DET_B;
  const l1 = ((PC[1] - PA[1]) * (x - PC[0]) + (PA[0] - PC[0]) * (y - PC[1])) / DET_B;
  return [l0, l1, 1 - l0 - l1];
}
function fromBary(b0: number, b1: number, b2: number): [number, number] {
  return [b0 * PA[0] + b1 * PB[0] + b2 * PC[0], b0 * PA[1] + b1 * PB[1] + b2 * PC[1]];
}

// ------------------------------------------------------------------ grid
type W3 = [number, number, number];
/** lattice directions in counter-clockwise order in the face plane (A at 90°, B at 210°, C at 330°) */
const DIRS_CCW: W3[] = [[0, -1, 1], [1, -1, 0], [1, 0, -1], [0, 1, -1], [-1, 1, 0], [-1, 0, 1]];
/** global representation of a lattice point: sorted [vertex, weight] pairs with weight > 0 */
function globalKey(face: number, w: W3): string {
  const parts: string[] = [];
  const f = FACES[face];
  const idx = [0, 1, 2].filter(x => w[x] > 0).sort((a, b) => f[a] - f[b]);
  for (const x of idx) parts.push(`${f[x]}:${w[x]}`);
  return parts.join(',');
}

export class HexGrid {
  readonly proj: Projection;
  /** true: the 12 pentagons get the same area as the hexagons, see pentagonWarp. Default: they have 5/6 of it. */
  readonly equalPentagons: boolean;
  constructor(proj: Projection = new Projection(), opts: { equalPentagons?: boolean } = {}) {
    this.proj = proj;
    this.equalPentagons = opts.equalPentagons ?? false;
  }

  static numCells(res: number) { return 10 * 4 ** res + 2; }
  /** hexagon area in km^2 of the default grid (its 12 pentagons have 5/6 of it) */
  static cellAreaKm2(res: number) { return 4 * Math.PI * R_EARTH_KM ** 2 / (10 * 4 ** res); }
  /** area of one cell in km^2 */
  areaKm2(c: Cell): number {
    if (this.equalPentagons) return 4 * Math.PI * R_EARTH_KM ** 2 / HexGrid.numCells(c.res);
    return HexGrid.cellAreaKm2(c.res) * (this.isPentagon(c) ? 5 / 6 : 1);
  }

  /** unit vector -> face and lattice-plane coordinates at a resolution */
  private toPlane(p: Vec3, res: number): { face: number; x: number; y: number } {
    const r = this.proj.forward(p);
    if (!this.equalPentagons) return r;
    const [x, y] = pentagonWarp(r.x, r.y, 2 ** res, -1);
    return { face: r.face, x, y };
  }
  /** face and lattice-plane coordinates at a resolution -> unit vector */
  private toSphere(face: number, x: number, y: number, res: number): Vec3 {
    if (this.equalPentagons) [x, y] = pentagonWarp(x, y, 2 ** res, 1);
    return this.proj.inverse(face, x, y);
  }

  /** canonical form: edge/vertex lattice points belong to the lowest face index that contains them */
  canonical(res: number, face: number, w: W3): Cell {
    const n = 2 ** res;
    const f = FACES[face];
    const support = [0, 1, 2].filter(x => w[x] > 0).map(x => f[x]);
    if (support.length === 3) return { res, face, i: w[0], j: w[1] };
    const owner = Math.min(...VERT_FACES[support[0]].filter(g => support.every(v => FACES[g].includes(v))));
    const wt = new Map(support.map(v => [v, w[f.indexOf(v)]] as [number, number]));
    const fo = FACES[owner];
    const i = wt.get(fo[0]) ?? 0, j = wt.get(fo[1]) ?? 0;
    if (i + j + (wt.get(fo[2]) ?? 0) !== n) throw new Error('canonical');
    return { res, face: owner, i, j };
  }

  private latticeRound(res: number, l: [number, number, number]): W3 {
    const n = 2 ** res;
    const f = l.map(x => x * n) as W3;
    const r = f.map(Math.round) as W3;
    if (r[0] + r[1] + r[2] !== n) {
      const d = r.map((x, k) => Math.abs(x - f[k]));
      const k = d.indexOf(Math.max(...d));
      r[k] = n - (r[0] + r[1] + r[2] - r[k]);
    }
    return r;
  }

  vecToCell(p: Vec3, res: number): Cell {
    checkRes(res);
    const { face, x, y } = this.toPlane(p, res);
    return this.canonical(res, face, this.latticeRound(res, bary(x, y)));
  }
  /** throws a RangeError if the latitude is outside -90..90 or res is not an integer from 0 to 26 */
  lonLatToCell(ll: LonLat, res: number): Cell { checkLonLat(ll); return this.vecToCell(lonLatToVec(ll), res); }

  private weights(c: Cell): W3 { return [c.i, c.j, 2 ** c.res - c.i - c.j]; }

  cellToVec(c: Cell): Vec3 {
    const n = 2 ** c.res, w = this.weights(c);
    const [x, y] = fromBary(w[0] / n, w[1] / n, w[2] / n);
    return this.toSphere(c.face, x, y, c.res);
  }
  cellToLonLat(c: Cell): LonLat { return vecToLonLat(this.cellToVec(c)); }

  isPentagon(c: Cell): boolean { return this.weights(c).filter(x => x > 0).length === 1; }

  /** faces containing the lattice point, with its weights in each */
  private incidence(c: Cell): { face: number; w: W3 }[] {
    const w = this.weights(c), f = FACES[c.face];
    const support = [0, 1, 2].filter(x => w[x] > 0).map(x => f[x]);
    if (support.length === 3) return [{ face: c.face, w }];
    const faces = VERT_FACES[support[0]].filter(g => support.every(v => FACES[g].includes(v)));
    return faces.map(g => ({ face: g, w: FACES[g].map(v => (support.includes(v) ? w[f.indexOf(v)] : 0)) as W3 }));
  }

  /**
   * Cell boundary as unit vectors: hexagon corners (= centroids of the lattice micro-triangles around the centre)
   * with the edge midpoints in between, each straight half-edge split into `dens` pieces in its face plane.
   * `cache` (optional) shares corner/midpoint computations between neighbouring cells.
   */
  cellToBoundaryVec(c: Cell, dens = 1, cache?: Map<string, Vec3>): Vec3[] {
    const n = 2 ** c.res;
    const w0 = this.weights(c);
    if (w0[0] > 0 && w0[1] > 0 && w0[2] > 0) return this.interiorBoundary(c, w0, dens, cache);
    type Tri = { face: number; p: W3; q1: W3; q2: W3; key: string };
    const tris: Tri[] = [];
    for (const { face, w: p } of this.incidence(c)) {
      for (let x = 0; x < 3; x++) {                     // up triangles: base = p - e_x
        if (p[x] < 1) continue;
        const base = [...p] as W3; base[x] -= 1;
        const q1 = [...base] as W3; q1[(x + 1) % 3] += 1;
        const q2 = [...base] as W3; q2[(x + 2) % 3] += 1;
        tris.push({ face, p, q1, q2, key: `${face}u${base[0]},${base[1]}` });
      }
      for (let x = 0; x < 3; x++) {                     // down triangles: base = p - (1 - e_x)
        const base = p.map((v, k) => v - (k === x ? 0 : 1)) as W3;
        if (Math.min(...base) < 0) continue;
        const others = [0, 1, 2].filter(y => y !== x).map(y => base.map((v, k) => v + (k === y ? 0 : 1)) as W3);
        tris.push({ face, p, q1: others[0], q2: others[1], key: `${face}d${base[0]},${base[1]}` });
      }
    }
    const planar = (w: W3, div: number): [number, number] => fromBary(w[0] / div, w[1] / div, w[2] / div);
    const inv = (face: number, xy: [number, number], key?: string): Vec3 => {
      if (key && cache) { const hit = cache.get(key); if (hit) return hit; }
      const v = this.toSphere(face, xy[0], xy[1], c.res);
      if (key && cache) cache.set(key, v);
      return v;
    };
    const centroidXY = (t: Tri) => planar([t.p[0] + t.q1[0] + t.q2[0], t.p[1] + t.q1[1] + t.q2[1], t.p[2] + t.q1[2] + t.q2[2]], 3 * n);
    const corners = tris.map(t => inv(t.face, centroidXY(t), `c${c.res}:${t.face}:${t.p[0] + t.q1[0] + t.q2[0]},${t.p[1] + t.q1[1] + t.q2[1]}`));
    // order around the centre
    const ctr = this.cellToVec(c);
    const ax: Vec3 = Math.abs(ctr[0]) <= Math.abs(ctr[1]) && Math.abs(ctr[0]) <= Math.abs(ctr[2]) ? [1, 0, 0]
      : Math.abs(ctr[1]) <= Math.abs(ctr[2]) ? [0, 1, 0] : [0, 0, 1];
    const e1 = unit(cross(ax, ctr)), e2 = cross(ctr, e1);
    const order = corners.map((v, k) => [Math.atan2(dot(v, e2), dot(v, e1)), k]).sort((a, b) => a[0] - b[0]).map(a => a[1]);
    const out: Vec3[] = [];
    for (let a = 0; a < order.length; a++) {
      const t1 = tris[order[a]], t2 = tris[order[(a + 1) % order.length]];
      const k2 = new Map([[globalKey(t2.face, t2.q1), t2.q1], [globalKey(t2.face, t2.q2), t2.q2]]);
      let q1: W3 | undefined, q2: W3 | undefined;
      for (const q of [t1.q1, t1.q2]) { const m = k2.get(globalKey(t1.face, q)); if (m) { q1 = q; q2 = m; } }
      if (!q1 || !q2) throw new Error('boundary: no shared edge');
      const c1 = centroidXY(t1), c2 = centroidXY(t2);
      const m1 = planar([t1.p[0] + q1[0], t1.p[1] + q1[1], t1.p[2] + q1[2]], 2 * n);
      const m2 = planar([t2.p[0] + q2[0], t2.p[1] + q2[1], t2.p[2] + q2[2]], 2 * n);
      out.push(corners[order[a]]);
      for (let s = 1; s < dens; s++) { const tt = s / dens; out.push(inv(t1.face, [c1[0] + tt * (m1[0] - c1[0]), c1[1] + tt * (m1[1] - c1[1])])); }
      const mkey = `m${c.res}:${t1.face}:${t1.p[0] + q1[0]},${t1.p[1] + q1[1]}`;
      out.push(inv(t1.face, m1, mkey));
      for (let s = 1; s < dens; s++) { const tt = s / dens; out.push(inv(t2.face, [m2[0] + tt * (c2[0] - m2[0]), m2[1] + tt * (c2[1] - m2[1])])); }
    }
    return out;
  }

  /** fast path for cells whose centre is inside a face: the 6 micro-triangles are all in that face, fixed CCW order */
  private interiorBoundary(c: Cell, p: W3, dens: number, cache?: Map<string, Vec3>): Vec3[] {
    const n = 2 ** c.res, f = c.face;
    const inv = (s0: number, s1: number, div: number, key: string | null): Vec3 => {
      if (key !== null && cache) { const hit = cache.get(key); if (hit) return hit; }
      const [x, y] = fromBary(s0 / div, s1 / div, 1 - s0 / div - s1 / div);
      const v = this.toSphere(f, x, y, c.res);
      if (key !== null && cache) cache.set(key, v);
      return v;
    };
    const out: Vec3[] = [];
    for (let k = 0; k < 6; k++) {
      const d1 = DIRS_CCW[k], d2 = DIRS_CCW[(k + 1) % 6];
      // corner = centroid of (p, p + d1, p + d2), in units of 1/(3n); midpoint of p and p + d2 in units of 1/(2n)
      const c0 = 3 * p[0] + d1[0] + d2[0], c1 = 3 * p[1] + d1[1] + d2[1];
      const m0 = 2 * p[0] + d2[0], m1 = 2 * p[1] + d2[1];
      out.push(inv(c0, c1, 3 * n, `c${c.res}:${f}:${c0},${c1}`));
      for (let s = 1; s < dens; s++) {
        const t = s / dens;   // straight in the face plane between corner and midpoint
        out.push(inv((1 - t) * c0 / 3 + t * m0 / 2, (1 - t) * c1 / 3 + t * m1 / 2, n, null));
      }
      out.push(inv(m0, m1, 2 * n, `m${c.res}:${f}:${m0},${m1}`));
      const e0 = 3 * p[0] + d2[0] + DIRS_CCW[(k + 2) % 6][0], e1 = 3 * p[1] + d2[1] + DIRS_CCW[(k + 2) % 6][1];
      for (let s = 1; s < dens; s++) {
        const t = s / dens;
        out.push(inv((1 - t) * m0 / 2 + t * e0 / 3, (1 - t) * m1 / 2 + t * e1 / 3, n, null));
      }
    }
    return out;
  }

  /** boundary as a closed lon/lat ring, longitudes unwrapped (continuous across the antimeridian) */
  cellToBoundary(c: Cell, dens = 1, cache?: Map<string, Vec3>): LonLat[] {
    const ring = this.cellToBoundaryVec(c, dens, cache).map(vecToLonLat);
    for (let k = 1; k < ring.length; k++) {
      let d = ring[k][0] - ring[k - 1][0];
      d -= 360 * Math.round(d / 360);
      ring[k][0] = ring[k - 1][0] + d;
    }
    ring.push([ring[0][0], ring[0][1]]);
    return ring;
  }

  /**
   * Children at res + 1 with the share of each child's area that lies inside this cell:
   * the centre child (same centre) lies fully inside, the 6 (pentagon: 5) children on the edges exactly half.
   * Area-weighted parent mean = sum(weight * childArea * value) / sum(weight * childArea).
   * With equalPentagons the halves are only approximate, see cellToParents. Empty at the finest resolution.
   */
  cellToChildren(c: Cell): { cell: Cell; weight: number }[] {
    if (c.res >= MAX_RES) return [];
    const centre = this.canonical(c.res + 1, c.face, this.weights(c).map(x => 2 * x) as W3);
    const key = cellKey(c);
    const share = (child: Cell) => (this.equalPentagons ? this.cellToParents(child).find(p => cellKey(p.cell) === key)!.weight : 0.5);
    return [{ cell: centre, weight: 1 }, ...this.neighbors(centre).map(cell => ({ cell, weight: share(cell) }))];
  }

  /**
   * Parents at res - 1 with the share of this cell's area inside each: one parent (1) or two (0.5 each).
   * With equalPentagons the grid of each resolution is shifted a little, so 0.5 is approximate (see README), and a
   * cell between a pentagon and a hexagon lies with 3n^2 / (5n^2 + 1) of its area in the pentagon (n = 2^(res - 1)).
   * Empty at resolution 0.
   */
  cellToParents(c: Cell): { cell: Cell; weight: number }[] {
    if (c.res === 0) return [];
    const w = this.weights(c);
    const odd = [0, 1, 2].filter(x => w[x] % 2 !== 0);
    if (odd.length === 0) return [{ cell: this.canonical(c.res - 1, c.face, w.map(x => x / 2) as W3), weight: 1 }];
    const d: W3 = [0, 0, 0]; d[odd[0]] = 1; d[odd[1]] = -1;      // c = (p1 + p2) / 2 with p2 - p1 = 2d
    const parents = [-1, 1].map(s => ({ cell: this.canonical(c.res - 1, c.face, w.map((x, k) => (x + s * d[k]) / 2) as W3), weight: 0.5 }));
    if (this.equalPentagons) {
      const pent = parents.map(p => this.isPentagon(p.cell));
      if (pent[0] !== pent[1]) {
        const n = 2 ** (c.res - 1), wp = 3 * n * n / (5 * n * n + 1);
        parents.forEach((p, k) => { p.weight = pent[k] ? wp : 1 - wp; });
      }
    }
    return parents;
  }

  /** the 6 (pentagon: 5) neighbouring cells */
  neighbors(c: Cell): Cell[] {
    const n = 2 ** c.res, w = this.weights(c), f = FACES[c.face];
    const out = new Map<string, Cell>();
    const put = (face: number, q: W3) => { const cc = this.canonical(c.res, face, q); out.set(cellKey(cc), cc); };
    const support = [0, 1, 2].filter(x => w[x] > 0);
    if (support.length === 1) {                         // pentagon: one step along each of the 5 edges
      const v = f[support[0]];
      for (const g of VERT_FACES[v]) {
        const xv = FACES[g].indexOf(v);
        for (const y of [0, 1, 2]) if (y !== xv) { const q: W3 = [0, 0, 0]; q[xv] = n - 1; q[y] = 1; put(g, q); }
      }
      return [...out.values()];
    }
    const dirs: W3[] = [[1, -1, 0], [1, 0, -1], [0, 1, -1], [-1, 1, 0], [-1, 0, 1], [0, -1, 1]];
    for (const d of dirs) {
      const q = w.map((x, k) => x + d[k]) as W3;
      const negIdx = q.findIndex(x => x < 0);
      if (negIdx < 0) { put(c.face, q); continue; }
      // unfold across the edge opposite vertex negIdx: A = B + C - E  =>  -A + jB + kC = (j-1)B + (k-1)C + E
      const shared = [0, 1, 2].filter(x => x !== negIdx).map(x => f[x]);
      const g = VERT_FACES[shared[0]].find(h => h !== c.face && FACES[h].includes(shared[1]))!;
      const fg = FACES[g];
      const qq = fg.map(v => (shared.includes(v) ? q[f.indexOf(v)] - 1 : 1)) as W3;
      if (Math.min(...qq) < 0) throw new Error('neighbors: unfold');
      put(g, qq);
    }
    return [...out.values()];
  }

  /** cells by grid distance from c: [[c], its neighbours, ...] up to distance k (breadth-first, so it works across faces and pentagons) */
  private diskLayers(c: Cell, k: number): Cell[][] {
    if (!Number.isInteger(k) || k < 0) throw new RangeError(`k must be an integer >= 0, got ${k}`);
    const seen = new Set([cellKey(c)]), layers = [[c]];
    for (let d = 0; d < k; d++) {
      const next: Cell[] = [];
      for (const a of layers[d]) for (const m of this.neighbors(a)) { const key = cellKey(m); if (!seen.has(key)) { seen.add(key); next.push(m); } }
      if (!next.length) break;
      layers.push(next);
    }
    return layers;
  }
  /** all cells within k grid steps of c, nearest first (k = 0: only c). Away from pentagons these are 3k(k+1) + 1 cells. */
  gridDisk(c: Cell, k: number): Cell[] { return this.diskLayers(c, k).flat(); }
  /** the cells exactly k grid steps from c (6k cells away from pentagons) */
  gridRing(c: Cell, k: number): Cell[] { return this.diskLayers(c, k)[k] ?? []; }

  /**
   * Cells whose centre lies inside a polygon. `polygon` is a list of rings of WGS84 [lon, lat] as in GeoJSON: the
   * outline first, then holes; the closing point is optional. Edges are straight lines in lon/lat. A polygon across
   * the antimeridian needs continuous longitudes (170 -> 190), or has to be split at +-180.
   */
  polygonToCells(polygon: LonLat[][], res: number): Cell[] {
    checkRes(res);
    for (const ring of polygon) ring.forEach(checkLonLat);
    // edges of all rings, with an index by latitude band for the ray casting
    const E: number[] = [];
    let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    for (const ring of polygon) {
      if (ring.length < 3) continue;
      for (let k = 0; k < ring.length; k++) {
        const a = ring[k], b = ring[(k + 1) % ring.length];
        if (a[0] === b[0] && a[1] === b[1]) continue;
        E.push(a[0], a[1], b[0], b[1]);
        minX = Math.min(minX, a[0]); maxX = Math.max(maxX, a[0]); minY = Math.min(minY, a[1]); maxY = Math.max(maxY, a[1]);
      }
    }
    const nE = E.length / 4;
    if (nE < 3) return [];
    const nb = Math.min(4096, nE), bandH = (maxY - minY) / nb || 1;
    const band = (y: number) => Math.max(0, Math.min(nb - 1, Math.floor((y - minY) / bandH)));
    const bands: number[][] = Array.from({ length: nb }, () => []);
    for (let e = 0; e < nE; e++) {
      const b0 = band(Math.min(E[4 * e + 1], E[4 * e + 3])), b1 = band(Math.max(E[4 * e + 1], E[4 * e + 3]));
      for (let b = b0; b <= b1; b++) bands[b].push(4 * e);
    }
    const inside = ([lon, y]: LonLat): boolean => {
      if (y < minY || y > maxY) return false;
      const list = bands[band(y)];
      for (let t = Math.ceil((minX - lon) / 360); lon + 360 * t <= maxX; t++) {      // the polygon may use longitudes beyond +-180
        const x = lon + 360 * t;
        let odd = false;
        for (const e of list) {
          const y1 = E[e + 1], y2 = E[e + 3];
          if ((y1 > y) !== (y2 > y) && x < E[e] + (E[e + 2] - E[e]) * (y - y1) / (y2 - y1)) odd = !odd;
        }
        if (odd) return true;
      }
      return false;
    };
    // seeds: the cells along the outline, sampled every quarter of a cell edge. From them the search walks through
    // every cell that is on the outline or has its centre inside, which reaches all cells with their centre inside.
    const stepDeg = Math.sqrt(2 * 4 * Math.PI / (10 * 4 ** res) / (3 * Math.sqrt(3))) / 4 / DEG;
    const seen = new Set<string>(), onOutline = new Set<string>(), queue: Cell[] = [];
    for (let e = 0; e < 4 * nE; e += 4) {
      const dx = E[e + 2] - E[e], dy = E[e + 3] - E[e + 1];
      const cosLat = E[e + 1] * E[e + 3] <= 0 ? 1 : Math.cos(Math.min(Math.abs(E[e + 1]), Math.abs(E[e + 3])) * DEG);
      const n = Math.max(1, Math.ceil(Math.hypot(cosLat * dx, dy) / stepDeg));
      for (let s = 0; s < n; s++) {
        const c = this.lonLatToCell([E[e] + dx * s / n, E[e + 1] + dy * s / n], res), key = cellKey(c);
        onOutline.add(key);
        if (!seen.has(key)) { seen.add(key); queue.push(c); }
      }
    }
    const out: Cell[] = [];
    while (queue.length) {
      const c = queue.pop()!;
      const isIn = inside(this.cellToLonLat(c));
      if (isIn) out.push(c);
      if (!isIn && !onOutline.has(cellKey(c))) continue;
      for (const m of this.neighbors(c)) { const key = cellKey(m); if (!seen.has(key)) { seen.add(key); queue.push(m); } }
    }
    return out;
  }
}

export function cellKey(c: Cell): string { return `${c.res}/${c.face}/${c.i}/${c.j}`; }

/** 64-bit id: res (5 bits) | face (5) | i (27) | j (27), as 16 hex digits */
export function cellToId(c: Cell): string {
  const v = (BigInt(c.res) << 59n) | (BigInt(c.face) << 54n) | (BigInt(c.i) << 27n) | BigInt(c.j);
  return v.toString(16).padStart(16, '0');
}
/** throws a RangeError if the string is not the id of an existing cell */
export function idToCell(id: string): Cell {
  if (/^[0-9a-f]{16}$/i.test(id)) {
    const v = BigInt('0x' + id), m = (1n << 27n) - 1n;
    const c = { res: Number(v >> 59n), face: Number((v >> 54n) & 31n), i: Number((v >> 27n) & m), j: Number(v & m) };
    const k = 2 ** c.res - c.i - c.j;
    if (c.res <= MAX_RES && c.face < 20 && k >= 0) {
      // a cell on a face edge has only one valid id, the one on the lowest face
      if ((c.i > 0 && c.j > 0 && k > 0) || GRID.canonical(c.res, c.face, [c.i, c.j, k]).face === c.face) return c;
    }
  }
  throw new RangeError(`not an E4 cell id: ${id}`);
}

// ------------------------------------------------------------------ functional API on 64-bit hex ids
const GRID = new HexGrid();
/** cell id (16 hex digits) of the cell containing [lon, lat] at resolution res (0..26) */
export const lonLatToCell = (lonLat: LonLat, res: number): string => cellToId(GRID.lonLatToCell(lonLat, res));
/** cell centre as [lon, lat] */
export const cellToLonLat = (id: string): LonLat => GRID.cellToLonLat(idToCell(id));
/** closed boundary ring as [lon, lat][], longitudes unwrapped; dens > 1 adds points along each half edge */
export const cellToBoundary = (id: string, dens = 1): LonLat[] => GRID.cellToBoundary(idToCell(id), dens);
export const getResolution = (id: string): number => idToCell(id).res;
export const isPentagon = (id: string): boolean => GRID.isPentagon(idToCell(id));
/** the 6 (pentagon: 5) neighbouring cells */
export const cellNeighbors = (id: string): string[] => GRID.neighbors(idToCell(id)).map(cellToId);
/** all cells within k grid steps, nearest first (k = 0: the cell itself); 3k(k+1) + 1 cells away from pentagons */
export const gridDisk = (id: string, k: number): string[] => GRID.gridDisk(idToCell(id), k).map(cellToId);
/** the cells exactly k grid steps away (6k cells away from pentagons) */
export const gridRing = (id: string, k: number): string[] => GRID.gridRing(idToCell(id), k).map(cellToId);
/**
 * Cells whose centre lies inside a polygon: rings of [lon, lat] as in GeoJSON (outline first, then holes), edges
 * straight in lon/lat. Across the antimeridian use continuous longitudes (170 -> 190) or split the polygon at +-180.
 */
export const polygonToCells = (polygon: LonLat[][], res: number): string[] => GRID.polygonToCells(polygon, res).map(cellToId);
/** children at res + 1 with the share of each child's area inside this cell (centre child 1, edge children 0.5) */
export const cellToChildren = (id: string) => GRID.cellToChildren(idToCell(id)).map(({ cell, weight }) => ({ id: cellToId(cell), weight }));
/** parents at res - 1 with the share of this cell's area inside each (one parent: 1, two parents: 0.5 each) */
export const cellToParents = (id: string) => GRID.cellToParents(idToCell(id)).map(({ cell, weight }) => ({ id: cellToId(cell), weight }));
/** number of cells at a resolution: 10 * 4^res + 2 */
export const getNumCells = (res: number): number => HexGrid.numCells(res);
/** hexagon area in m^2 at a resolution (the 12 pentagons have 5/6 of it) */
export const cellArea = (res: number): number => HexGrid.cellAreaKm2(res) * 1e6;
