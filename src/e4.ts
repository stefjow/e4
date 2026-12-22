// Copyright 2026 Stefan Weingärtner. SPDX-License-Identifier: Apache-2.0
//
// E4: equal-area hexagon grid on an icosahedron, aperture 4.
// TypeScript version of ../python/e4.py (see ../README.md for the maths and the measurements).
//
//   projection: sphere -> face plane, IVEA (vertex-oriented great circles, van Leeuwen & Strebe 2006), equal area
//   grid:       aperture-4 hexagons, resolution r has n = 2^r lattice steps per face edge, 10*4^r + 2 cells,
//               12 pentagons at the icosahedron vertices (5/6 of the hexagon area, all at sea)

export type Vec3 = [number, number, number];
export type LonLat = [number, number];
/**
 * Cell: lattice point (i, j, k = 2^res - i - j) in face `face`. A point on a face edge or vertex can be written in
 * several faces; the valid one is given by the rhombus that owns the point, see HexGrid.canonical.
 */
export interface Cell { res: number; face: number; i: number; j: number }

// ------------------------------------------------------------------ constants
/** Icosahedron orientation from orient.py (WGS84 position of vertex 0, azimuth to vertex 1): all 12 vertices >= 190 km from land. */
export const ORIENTATION = { lat: 32.897875, lon: 17.200689, az: 15.32087 };
/** Authalic Earth radius (km): sphere with the same area as WGS84. */
export const R_EARTH_KM = 6371.0072;

/** Finest resolution (cells of 11 cm). */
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
  return [Math.atan2(v[1], v[0]) / DEG, authalicToGeodetic(Math.atan2(v[2], Math.hypot(v[0], v[1])) / DEG)];
}

// ------------------------------------------------------------------ icosahedron
function buildIcosahedron(o: { lat: number; lon: number; az: number }): Vec3[] {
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
  return verts;
}
export const VERTS: Vec3[] = buildIcosahedron(ORIENTATION);

/**
 * The 20 faces, paired into 10 rhombi for the cell ids. Vertex 0 is the "north" end, 1-5 the ring around it, 6-10 the
 * ring around vertex 11, the "south" end. Rhombus q has the corners O, P, R, Q; the axes a (O -> P) and b (O -> Q)
 * start at the obtuse corner O. Face 2q = [O, R, P] holds the points with a >= b, face 2q + 1 = [O, Q, R] the rest.
 */
export const FACES: [number, number, number][] = [];
for (let q = 0; q < 10; q++) {
  const k = q % 5, next = (k + 1) % 5;
  const [O, P, Q, R] = q < 5 ? [1 + k, 0, 6 + k, 1 + next] : [6 + k, 1 + next, 11, 6 + next];
  FACES.push([O, R, P], [O, Q, R]);
}
/** face that owns the points on the edge between vertices u and v (index 12u + v), and each vertex (index 13v) */
const OWNER: number[] = [];
for (let q = 0; q < 10; q++) {
  const [O, R, P] = FACES[2 * q], Q = FACES[2 * q + 1][1];
  OWNER[12 * O + P] = OWNER[12 * P + O] = OWNER[12 * O + R] = OWNER[12 * R + O] = OWNER[13 * O] = 2 * q;
  OWNER[12 * O + Q] = OWNER[12 * Q + O] = 2 * q + 1;
}
OWNER[0] = 0; OWNER[13 * 11] = 11;                    // the two ends of the icosahedron belong to no rhombus
const FV: Vec3[][] = FACES.map(f => f.map(v => VERTS[v]));                 // face vertices A, B, C
const FO: Vec3[] = FV.map(([a, b, c]) => unit(add(add(a, b), c)));           // face centres
/** faces around each vertex */
const VERT_FACES: number[][] = VERTS.map((_, v) => FACES.map((f, i) => (f.includes(v) ? i : -1)).filter(i => i >= 0));

// planar face triangle with area pi/5 (= sphere area / 20), centre at the origin
const R_IN = Math.sqrt(Math.PI / (15 * Math.sqrt(3)));
const R_V = 2 * R_IN;
const PLANAR: [number, number][] = [90, 210, 330].map(a => [R_V * Math.cos(a * DEG), R_V * Math.sin(a * DEG)]);
const S3 = Math.sqrt(3);

// Each face is split into thirds, one around each vertex X. Azimuths at X are measured from the direction of the face
// centre O: they run over +-36 degrees on the sphere and +-30 degrees in the plane.
/** per face and vertex: X, unit tangent at X towards O, unit tangent 90 degrees counter-clockwise of it */
const THIRD: [Vec3, Vec3, Vec3][][] = FV.map((vs, f) => vs.map(X => {
  const ex = unit(sub(FO[f], scale(X, dot(FO[f], X))));
  return [X, ex, cross(X, ex)];
}));
/** the same directions in the plane, per vertex */
const THIRD_XY = PLANAR.map(([x, y]) => { const ex = [-x / R_V, -y / R_V]; return { ex, ey: [-ex[1], ex[0]] }; });
/** cosine and sine of half an icosahedron edge (31.7 degrees) */
const COS_H = Math.sqrt((1 + 1 / Math.sqrt(5)) / 2), SIN_H = Math.sqrt((1 - 1 / Math.sqrt(5)) / 2);

/** index of the planar vertex nearest to (x, y) */
function planarThird(x: number, y: number): number {
  const d0 = x * PLANAR[0][0] + y * PLANAR[0][1], d1 = x * PLANAR[1][0] + y * PLANAR[1][1], d2 = x * PLANAR[2][0] + y * PLANAR[2][1];
  return d0 >= d1 ? (d0 >= d2 ? 0 : 2) : (d1 >= d2 ? 1 : 2);
}
/** chord from X to the far side (the line from edge midpoint M to face centre O), at azimuth th from the face edge */
function chordToFarSide(th: number): number {
  const m = Math.tan(th) * SIN_H;                                    // tangent of the arc from M to that point
  return Math.sqrt(2 * (1 - COS_H / Math.sqrt(1 + m * m)));
}

// ------------------------------------------------------------------ projection
/**
 * IVEA, the icosahedral vertex-oriented great circle equal-area projection (van Leeuwen & Strebe 2006). Great circles
 * through the nearest icosahedron vertex X become straight lines through X'. In the right-angled triangle X, M (edge
 * midpoint), O (face centre), with th = angle at X from the edge XM:
 *   slice: the area between the edge and the great circle, E = th - asin(cos(XM) sin(th)), is kept:
 *          the line meets M'O' at the fraction t = E / (pi/30)
 *   dice:  along the line, |X'P'| / |X'Q'| = |XP| / |XQ| (chords), Q = where it meets MO
 */
export class Projection {
  /** unit vector -> face and planar coordinates */
  forward(p: Vec3): { face: number; x: number; y: number } {
    let face = 0, best = -2;
    for (let f = 0; f < 20; f++) { const d = dot(p, FO[f]); if (d > best) { best = d; face = f; } }
    return { face, ...this.forwardInFace(p, face) };
  }

  /** planar coordinates of p in face `face` (p must lie on that face, possibly on its edge) */
  forwardInFace(p: Vec3, face: number): { x: number; y: number } {
    const V = THIRD[face];
    const d0 = dot(p, V[0][0]), d1 = dot(p, V[1][0]), d2 = dot(p, V[2][0]);
    const v = d0 >= d1 ? (d0 >= d2 ? 0 : 2) : (d1 >= d2 ? 1 : 2);
    const [X, ex, ey] = V[v];
    const d = sub(p, X);                                             // chord X -> P, precise also next to X
    const az = Math.atan2(dot(d, ey), dot(d, ex)), th = Math.PI / 5 - Math.abs(az);
    const t = (th - Math.asin(COS_H * Math.sin(th))) * 30 / Math.PI;
    const r = norm(d) / chordToFarSide(th) * R_IN * Math.sqrt(3 + t * t);
    const a = Math.PI / 6 - Math.atan(t / S3), c = r * Math.cos(a), s = az < 0 ? -r * Math.sin(a) : r * Math.sin(a);
    const { ex: qx, ey: qy } = THIRD_XY[v];
    return { x: PLANAR[v][0] + c * qx[0] + s * qy[0], y: PLANAR[v][1] + c * qx[1] + s * qy[1] };
  }

  /** face and planar coordinates -> unit vector */
  inverse(face: number, x: number, y: number): Vec3 {
    const v = planarThird(x, y);
    const { ex: qx, ey: qy } = THIRD_XY[v];
    const dx = x - PLANAR[v][0], dy = y - PLANAR[v][1];
    const az = Math.atan2(dx * qy[0] + dy * qy[1], dx * qx[0] + dy * qx[1]);
    const t = S3 * Math.tan(Math.PI / 6 - Math.abs(az)), E = t * Math.PI / 30;
    const th = Math.atan2(Math.sin(E), Math.cos(E) - COS_H);         // solves E = th - asin(COS_H sin(th))
    const chord = Math.hypot(dx, dy) / (R_IN * Math.sqrt(3 + t * t)) * chordToFarSide(th);
    const cr = 1 - chord * chord / 2, sr = chord * Math.sqrt(1 - chord * chord / 4);
    const a = Math.PI / 5 - th, c = sr * Math.cos(a), s = az < 0 ? -sr * Math.sin(a) : sr * Math.sin(a);
    const [X, ex, ey] = THIRD[face][v];
    return [cr * X[0] + c * ex[0] + s * ey[0], cr * X[1] + c * ex[1] + s * ey[1], cr * X[2] + c * ex[2] + s * ey[2]];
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
  const v = planarThird(x, y), { ex, ey } = THIRD_XY[v];
  const dx = x - PLANAR[v][0], dy = y - PLANAR[v][1];
  // distance from X along the nearer face edge, as a fraction of half the edge
  const s = (S3 / 2 * (dx * ex[0] + dy * ex[1]) + Math.abs(dx * ey[0] + dy * ey[1]) / 2) / (S3 * R_IN), k = 5 * n * n;
  const f = Math.sqrt(dir > 0
    ? (s * n <= 1 ? 6 * n * n / (k + 1) : (k + 1 / (s * s)) / (k + 1))
    : (s * s * (k + 1) <= 6 ? (k + 1) / (6 * n * n) : Math.max(k + 1 - 1 / (s * s), 0) / k));
  return [PLANAR[v][0] + f * dx, PLANAR[v][1] + f * dy];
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

  /** the valid way to write a lattice point (weights w on the vertices of `face`) as a cell */
  canonical(res: number, face: number, w: W3): Cell {
    if (w[0] > 0 && w[1] > 0 && w[2] > 0) return { res, face, i: w[0], j: w[1] };
    const f = FACES[face], n = 2 ** res;
    const x = w[0] > 0 ? 0 : w[1] > 0 ? 1 : 2, y = w[2] > 0 ? 2 : w[1] > 0 ? 1 : 0;      // first and last vertex with weight > 0
    const owner = OWNER[12 * f[x] + f[y]], g = FACES[owner];
    const at = (v: number) => (v === f[x] ? w[x] : v === f[y] ? w[y] : 0);
    const c = { res, face: owner, i: at(g[0]), j: at(g[1]) };
    if (c.i + c.j + at(g[2]) !== n) throw new Error('canonical');
    return c;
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
   * dens = 0: only the corners.
   */
  cellToBoundaryVec(c: Cell, dens = 1): Vec3[] {
    const n = 2 ** c.res;
    const w0 = this.weights(c);
    if (w0[0] > 0 && w0[1] > 0 && w0[2] > 0) return this.interiorBoundary(c, w0, dens);
    type Tri = { face: number; p: W3; q1: W3; q2: W3 };
    const tris: Tri[] = [];
    for (const { face, w: p } of this.incidence(c)) {
      for (let x = 0; x < 3; x++) {                     // up triangles: base = p - e_x
        if (p[x] < 1) continue;
        const base = [...p] as W3; base[x] -= 1;
        const q1 = [...base] as W3; q1[(x + 1) % 3] += 1;
        const q2 = [...base] as W3; q2[(x + 2) % 3] += 1;
        tris.push({ face, p, q1, q2 });
      }
      for (let x = 0; x < 3; x++) {                     // down triangles: base = p - (1 - e_x)
        const base = p.map((v, k) => v - (k === x ? 0 : 1)) as W3;
        if (Math.min(...base) < 0) continue;
        const others = [0, 1, 2].filter(y => y !== x).map(y => base.map((v, k) => v + (k === y ? 0 : 1)) as W3);
        tris.push({ face, p, q1: others[0], q2: others[1] });
      }
    }
    const planar = (w: W3, div: number): [number, number] => fromBary(w[0] / div, w[1] / div, w[2] / div);
    const inv = (face: number, xy: [number, number]): Vec3 => this.toSphere(face, xy[0], xy[1], c.res);
    const centroidXY = (t: Tri) => planar([t.p[0] + t.q1[0] + t.q2[0], t.p[1] + t.q1[1] + t.q2[1], t.p[2] + t.q1[2] + t.q2[2]], 3 * n);
    const corners = tris.map(t => inv(t.face, centroidXY(t)));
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
      if (dens < 1) continue;
      for (let s = 1; s < dens; s++) { const tt = s / dens; out.push(inv(t1.face, [c1[0] + tt * (m1[0] - c1[0]), c1[1] + tt * (m1[1] - c1[1])])); }
      out.push(inv(t1.face, m1));
      for (let s = 1; s < dens; s++) { const tt = s / dens; out.push(inv(t2.face, [m2[0] + tt * (c2[0] - m2[0]), m2[1] + tt * (c2[1] - m2[1])])); }
    }
    return out;
  }

  /** fast path for cells whose centre is inside a face: the 6 micro-triangles are all in that face, fixed CCW order */
  private interiorBoundary(c: Cell, p: W3, dens: number): Vec3[] {
    const n = 2 ** c.res, f = c.face;
    const inv = (s0: number, s1: number, div: number): Vec3 => {
      const [x, y] = fromBary(s0 / div, s1 / div, 1 - s0 / div - s1 / div);
      return this.toSphere(f, x, y, c.res);
    };
    const out: Vec3[] = [];
    for (let k = 0; k < 6; k++) {
      const d1 = DIRS_CCW[k], d2 = DIRS_CCW[(k + 1) % 6];
      // corner = centroid of (p, p + d1, p + d2), in units of 1/(3n); midpoint of p and p + d2 in units of 1/(2n)
      const c0 = 3 * p[0] + d1[0] + d2[0], c1 = 3 * p[1] + d1[1] + d2[1];
      const m0 = 2 * p[0] + d2[0], m1 = 2 * p[1] + d2[1];
      out.push(inv(c0, c1, 3 * n));
      if (dens < 1) continue;
      for (let s = 1; s < dens; s++) {
        const t = s / dens;   // straight in the face plane between corner and midpoint
        out.push(inv((1 - t) * c0 / 3 + t * m0 / 2, (1 - t) * c1 / 3 + t * m1 / 2, n));
      }
      out.push(inv(m0, m1, 2 * n));
      const e0 = 3 * p[0] + d2[0] + DIRS_CCW[(k + 2) % 6][0], e1 = 3 * p[1] + d2[1] + DIRS_CCW[(k + 2) % 6][1];
      for (let s = 1; s < dens; s++) {
        const t = s / dens;
        out.push(inv((1 - t) * m0 / 2 + t * e0 / 3, (1 - t) * m1 / 2 + t * e1 / 3, n));
      }
    }
    return out;
  }

  /** boundary as a closed lon/lat ring, longitudes unwrapped (continuous across the antimeridian) */
  cellToBoundary(c: Cell, dens = 1): LonLat[] {
    const ring = this.cellToBoundaryVec(c, dens).map(vecToLonLat);
    for (let k = 1; k < ring.length; k++) {
      let d = ring[k][0] - ring[k - 1][0];
      d -= 360 * Math.round(d / 360);
      ring[k][0] = ring[k - 1][0] + d;
    }
    ring.push([ring[0][0], ring[0][1]]);
    return ring;
  }

  /**
   * Cells at a finer resolution that overlap this cell, with the share of each one's area that lies inside it. At every
   * depth these are only 1 (whole cells) and 0.5 (cells cut in half by an edge). One level down: the centre child and
   * the 6 (pentagon: 5) children on the edges. Default: one level down; empty at the finest resolution.
   * Area-weighted mean = sum(weight * childArea * value) / sum(weight * childArea).
   * With equalPentagons the shares are only approximate, see cellToParents.
   */
  cellToChildren(c: Cell, res?: number): { cell: Cell; weight: number }[] {
    if (res === undefined) { if (c.res >= MAX_RES) return []; res = c.res + 1; }
    if (!Number.isInteger(res) || res < c.res || res > MAX_RES) throw new RangeError(`child resolution must be an integer from ${c.res} to ${MAX_RES}, got ${res}`);
    // walk outwards from the child in the centre; the cells that overlap a cell are connected
    const d = 2 ** (res - c.res), key = cellKey(c), centre = this.canonical(res, c.face, this.weights(c).map(x => d * x) as W3);
    const seen = new Set([cellKey(centre)]), queue = [centre], out: { cell: Cell; weight: number }[] = [];
    for (let h = 0; h < queue.length; h++) {
      const share = this.cellToParents(queue[h], c.res).find(p => cellKey(p.cell) === key);
      if (!share) continue;
      out.push({ cell: queue[h], weight: share.weight });
      if (share.weight === 1) for (const m of this.neighbors(queue[h])) { const k = cellKey(m); if (!seen.has(k)) { seen.add(k); queue.push(m); } }
    }
    return out;
  }

  /**
   * Cells at a coarser resolution that this cell overlaps, with the share of this cell's area inside each: one cell (1)
   * or two (0.5 each), at any depth. This is the direct share, not a product of one-level steps. Default: one level up;
   * empty at resolution 0.
   * With equalPentagons the grid of each resolution is shifted a little, so the shares are approximate (see README). For
   * one level, a cell between a pentagon and a hexagon lies with 3n^2 / (5n^2 + 1) of its area in the pentagon (n = 2^res).
   */
  cellToParents(c: Cell, res?: number): { cell: Cell; weight: number }[] {
    if (res === undefined) { if (c.res === 0) return []; res = c.res - 1; }
    if (!Number.isInteger(res) || res < 0 || res > c.res) throw new RangeError(`parent resolution must be an integer from 0 to ${c.res}, got ${res}`);
    // The centre lies in a small triangle of the coarse lattice, with the remainders r = w mod d as coordinates. The
    // nearest corner is the parent. A tie means that the centre is on the edge between two parents, which halves the
    // cell. All three can not tie, because d is not divisible by 3.
    const d = 2 ** (c.res - res), w = this.weights(c), q = w.map(x => Math.floor(x / d)), r = w.map(x => x % d);
    const sum = r[0] + r[1] + r[2];                                  // 0: on a lattice point, d: upward, 2d: downward triangle
    if (sum === 0) return [{ cell: this.canonical(res, c.face, q as W3), weight: 1 }];
    const best = sum === d ? Math.max(...r) : Math.min(...r), near = [0, 1, 2].filter(x => r[x] === best);
    const parents = near.map(x => ({ cell: this.canonical(res, c.face, q.map((v, k) => v + ((k === x) === (sum === d) ? 1 : 0)) as W3), weight: 1 / near.length }));
    if (this.equalPentagons && d === 2 && parents.length === 2) {
      const pent = parents.map(p => this.isPentagon(p.cell));
      if (pent[0] !== pent[1]) {
        const n = 2 ** res, wp = 3 * n * n / (5 * n * n + 1);
        parents.forEach((p, k) => { p.weight = pent[k] ? wp : 1 - wp; });
      }
    }
    return parents;
  }

  /**
   * The tree behind the cell ids: every cell has exactly one tree parent, and every cell has 4 tree children: its
   * centre child and 3 of its 6 edge children. Only the cells at vertices 0 and 11 have a single one (the centre
   * child). Use it to store, group and look up cells. For values use cellToChildren / cellToParents, whose weights
   * follow the real areas.
   */
  treeParent(c: Cell, res = c.res - 1): Cell {
    if (!Number.isInteger(res) || res < 0 || res > c.res) throw new RangeError(`parent resolution must be an integer from 0 to ${c.res}, got ${res}`);
    const { q, a, b } = toRhombus(c), d = 2 ** (c.res - res);
    return fromRhombus(res, q, Math.floor(a / d), Math.floor(b / d));
  }
  /** all tree descendants at resolution res, in id order: 4^(res - c.res) cells (1 for the cells at vertices 0 and 11) */
  treeChildren(c: Cell, res = c.res + 1): Cell[] {
    if (!Number.isInteger(res) || res < c.res || res > MAX_RES) throw new RangeError(`child resolution must be an integer from ${c.res} to ${MAX_RES}, got ${res}`);
    let cells = [toRhombus(c)];
    if (cells[0].q < 10) for (let r = c.res; r < res; r++) cells = cells.flatMap(({ q, a, b }) => [0, 1, 2, 3].map(d => ({ q, a: 2 * a + (d >> 1), b: 2 * b + (d & 1) })));
    return cells.map(({ q, a, b }) => fromRhombus(res, q, a, b));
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

// ------------------------------------------------------------------ cell ids
// 64 bits, written as 16 hex digits:  rhombus q (4 bits) | one digit 0-3 per resolution level (2 res bits) | 1 | 0 ... 0
// A digit is 2 (a mod 2) + (b mod 2) at that level, so the ids follow a quadtree in each rhombus. The tree descendants
// of a cell are a contiguous range of ids around it. q = 10 and 11 are the cells at vertices 0 and 11.
type Rhombus = { q: number; a: number; b: number };
function toRhombus(c: Cell): Rhombus {
  const n = 2 ** c.res, q = c.face >> 1;
  if (c.face === 0 && c.i + c.j === 0) return { q: 10, a: 0, b: 0 };
  if (c.face === 11 && c.j === n) return { q: 11, a: 0, b: 0 };
  const a = c.face & 1 ? n - c.i - c.j : n - c.i, b = c.face & 1 ? n - c.i : c.j;
  if (!(q >= 0 && q < 10 && a >= 0 && a < n && b >= 0 && b < n)) throw new RangeError(`not a valid cell: ${cellKey(c)}`);
  return { q, a, b };
}
function fromRhombus(res: number, q: number, a: number, b: number): Cell {
  const n = 2 ** res;
  if (q === 10) return { res, face: 0, i: 0, j: 0 };
  if (q === 11) return { res, face: 11, i: 0, j: n };
  return a >= b ? { res, face: 2 * q, i: n - a, j: b } : { res, face: 2 * q + 1, i: n - b, j: b - a };
}
/** spread the low 13 bits of x to the even bit positions, and back */
function spread(x: number): number {
  x = (x | (x << 8)) & 0x00ff00ff; x = (x | (x << 4)) & 0x0f0f0f0f; x = (x | (x << 2)) & 0x33333333;
  return (x | (x << 1)) & 0x55555555;
}
function squeeze(x: number): number {
  x &= 0x55555555; x = (x | (x >> 1)) & 0x33333333; x = (x | (x >> 2)) & 0x0f0f0f0f;
  x = (x | (x >> 4)) & 0x00ff00ff; return (x | (x >> 8)) & 0x0000ffff;
}
const P13 = 2 ** 13, P25 = 2 ** 25, P26 = 2 ** 26;
const hex = (x: number, digits: number) => x.toString(16).padStart(digits, '0');

/** id of a cell; plain number arithmetic, because digits and marker fit into 53 bits */
export function cellToId(c: Cell): string {
  const { q, a, b } = toRhombus(c);
  const index = (2 * spread(Math.floor(a / P13)) + spread(Math.floor(b / P13))) * P26 + 2 * spread(a % P13) + spread(b % P13);
  const v = (2 * index + 1) * 4 ** (MAX_RES - c.res);                          // digits and marker, 53 bits
  return hex(q, 1) + hex(Math.floor(v / P25), 7) + hex((v % P25) * 128, 8);
}
/** throws a RangeError if the string is not the id of an existing cell */
export function idToCell(id: string): Cell {
  if (/^[0-9a-f]{16}$/i.test(id)) {
    const q = parseInt(id[0], 16), low = parseInt(id.slice(8), 16);
    let v = parseInt(id.slice(1, 8), 16) * P25 + low / 128, res = MAX_RES;
    if (q < 12 && low % 128 === 0 && v > 0) {
      while (v % 4 === 0) { v /= 4; res--; }
      if (v % 2 === 1 && res >= 0) {
        const index = (v - 1) / 2, hi = Math.floor(index / P26), lo = index % P26;
        if (q < 10 || index === 0) return fromRhombus(res, q, squeeze(hi >> 1) * P13 + squeeze(lo >> 1), squeeze(hi) * P13 + squeeze(lo));
      }
    }
  }
  throw new RangeError(`not an E4 cell id: ${id}`);
}
/** smallest and largest id among all tree descendants of a cell, itself included: `id BETWEEN min AND max` in a database */
export function idRange(id: string): [string, string] {
  const { res } = idToCell(id), v = parseInt(id.slice(1, 8), 16) * P25 + parseInt(id.slice(8), 16) / 128, half = 4 ** (MAX_RES - res);
  const str = (x: number) => id[0].toLowerCase() + hex(Math.floor(x / P25), 7) + hex((x % P25) * 128, 8);
  return [str(v - half + 1), str(v + half - 1)];
}

// ------------------------------------------------------------------ functional API on 64-bit hex ids
const GRID = new HexGrid();
/** cell id (16 hex digits) of the cell containing [lon, lat] at resolution res (0..26) */
export const lonLatToCell = (lonLat: LonLat, res: number): string => cellToId(GRID.lonLatToCell(lonLat, res));
/** cell centre as [lon, lat] */
export const cellToLonLat = (id: string): LonLat => GRID.cellToLonLat(idToCell(id));
/**
 * closed boundary ring as [lon, lat][], longitudes unwrapped. dens = 1: corners and edge midpoints, dens > 1: more points
 * along each half edge, for large cells; dens = 0: only the corners, enough to draw small cells
 */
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
/**
 * the cells at a finer resolution (default: one level down) that overlap this cell, with the share of each one's area
 * inside it: 1 for whole cells, 0.5 for cells on an edge
 */
export const cellToChildren = (id: string, res?: number): { id: string; weight: number }[] => GRID.cellToChildren(idToCell(id), res).map(({ cell, weight }) => ({ id: cellToId(cell), weight }));
/**
 * the cells at a coarser resolution (default: one level up) that this cell overlaps, with the share of this cell's area
 * inside each: one cell with 1 or two with 0.5
 */
export const cellToParents = (id: string, res?: number): { id: string; weight: number }[] => GRID.cellToParents(idToCell(id), res).map(({ cell, weight }) => ({ id: cellToId(cell), weight }));
/** the one parent of a cell in the id tree at a coarser resolution (default: one level up) */
export const treeParent = (id: string, res?: number): string => cellToId(GRID.treeParent(idToCell(id), res));
/** the descendants of a cell in the id tree at a finer resolution (default: one level down), in id order: 4 per level */
export const treeChildren = (id: string, res?: number): string[] => GRID.treeChildren(idToCell(id), res).map(cellToId);
/** number of cells at a resolution: 10 * 4^res + 2 */
export const getNumCells = (res: number): number => HexGrid.numCells(res);
/** hexagon area in m^2 at a resolution (the 12 pentagons have 5/6 of it) */
export const cellArea = (res: number): number => HexGrid.cellAreaKm2(res) * 1e6;
