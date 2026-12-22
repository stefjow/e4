# E4

**A hexagon grid for the whole globe in which every hexagon has exactly the same area and stays close to round.**

![A5, ISEA4H and E4 over Austria, coloured by elongation](docs/comparison_austria.png)

E4 stands for **E**qual area and aperture **4**: each resolution has four times as many cells as the one before, so
each resolution matches one web-map zoom level.

**[Live demo](https://stefjow.github.io/e4/)**

> Status: experimental prototype (v0.2). The API and the cell ids may still change. Not on npm yet.

## Why

H3 cells are round, but their areas differ by a factor of two. A5 cells have equal areas, but are elongated.
Equal-area hexagons on an icosahedron lie in between, and how round they are depends on the face projection:

| grid | cell shape | area of the largest vs smallest cell | elongation median / p90 / max |
|---|---|---|---|
| [H3](https://h3geo.org) res 4 | hexagons | **0.60 / 1.19** of the mean | 1.05 / 1.13 / 1.25 |
| [A5](https://a5geo.org) res 7 | pentagons | exactly equal | **1.67 / 1.75 / 1.81** |
| ISEA4H res 7 (Snyder's ISEA projection) | hexagons | exactly equal | 1.16 / 1.28 / 1.33 |
| the same lattice with the RTEA projection | hexagons | exactly equal | 1.15 / 1.23 / 1.26 |
| the same lattice with the IVEA projection | hexagons | exactly equal | 1.15 / 1.19 / 1.21 |
| **E4 res 7** | hexagons | **exactly equal** | **1.16 / 1.19 / 1.21** |

*Elongation* = √(λmax/λmin) of a cell's second-moment tensor (1 = regular hexagon), measured on the cells of
20 000 random points (`python/measure/`). Areas are areas on the WGS84 ellipsoid.

E4's hexagons are as round as those of the IVEA projection, which [DGGAL](https://github.com/ecere/dggal) uses for
its aperture-3 and aperture-7 hexagon grids (see [Face projections compared](#face-projections-compared)). E4 is an
aperture-4 grid: one resolution per web-map zoom level, an exact rule for how the levels stack, and all pentagons
far out at sea.

## How it works

1. **Lattice.** An icosahedron with an aperture-4 hexagon lattice on each of its 20 faces: the ISEA4H structure
   from Sahr, White & Kimerling (2003). Resolution `r` has `n = 2^r` lattice steps per face edge and `10·4^r + 2`
   cells. Twelve of them are pentagons, one at each icosahedron vertex.
2. **Projection.** The map from the sphere to the face plane is `Φ ∘ S`:
   - `S` is Snyder's icosahedral equal-area projection (Snyder 1992), which is exactly equal area. On its own it gives
     ISEA4H, with up to 17.3° of angular deformation and cell elongation up to 1.35.
   - `Φ` is an area-preserving deformation of the face plane. It is the time-1 flow of the divergence-free velocity
     field of a stream function `ψ = w(1−u)(√3u−w) · P(u,w)` on the 1/6 face triangle. `ψ` is zero on that triangle's
     edges, so faces, edges, vertices and the mirror symmetry stay where they are.

   The flow is integrated with 4 steps of the implicit midpoint rule. That rule is symplectic, so in 2D the map is
   exactly area preserving (up to rounding), and its inverse is the same steps run backwards. The polynomial `P` has 9
   coefficients, fitted numerically to minimise elongation (`python/optimize.py`). Result: still exactly equal area,
   maximum angular deformation 11.0°, elongation p90 1.19 and max 1.21. The IVEA projection reaches the same values
   in closed form.
3. **Orientation.** The icosahedron is rotated so that all 12 pentagons are at least 190 km from land
   (`python/orient.py`, see Barnes 2019 below).
4. **Ellipsoid.** Longitude and latitude are WGS84. Each latitude is first converted to its authalic latitude
   (Snyder 1987). This maps the ellipsoid onto a sphere of the same area without changing any area, and the grid is
   built on that sphere. So the cells have equal area on the WGS84 ellipsoid itself, not only on a sphere. The two
   latitudes differ by at most 0.128° (14 km), and shapes change by at most 0.2%.

**Why not rounder?** Around each icosahedron vertex, the sphere's 360° have to fit into 300° of the flat net. For
an equal-area map this forces an elongation of at least 6/5 at the vertex, so E4's maximum of 1.21 is close to the
lowest possible one. Towards the face centre the elongation falls to about 1.05. For the typical value of 1.16 there is
no such proof, only the observation that fits with more coefficients did not lower it (`python/results/`).

## Resolutions and hierarchy

| res | cells | hexagon area | width (flat to flat) |
|---|---|---|---|
| 0 | 12 | 51,006,562 km² | 7,674 km |
| 2 | 162 | 3,187,910 km² | 1,919 km |
| 4 | 2,562 | 199,244 km² | 480 km |
| 6 | 40,962 | 12,453 km² | 120 km |
| 8 | 655,362 | 778 km² | 30 km |
| 9 | 2,621,442 | 195 km² | 15 km |
| 10 | 10,485,762 | 49 km² | 7.5 km |
| 12 | 167,772,162 | 3.04 km² | 1.9 km |
| 16 | 42,949,672,962 | 11,876 m² | 117 m |
| 20 | 10,995,116,277,762 | 46 m² | 7.3 m |
| 26 (max) | 45,035,996,273,704,962 | 0.011 m² | 11 cm |

Areas are areas on the WGS84 ellipsoid (authalic radius 6371.0072 km). Pentagons have 5/6 of the hexagon area.

**How the levels stack.** There is no rotation between resolutions. Every cell consists of:
- one whole child, the centre child, with the same centre;
- six half children: the cell's edges run through the six children on its edges, exactly from corner to corner.

Pentagons work the same way, with 1 + 5 halves. Children do not nest exactly, but because the split is
exactly ½ (the projection is the same at every resolution), aggregation from one level to the next is exact:

```
parent value (area-weighted) = (centre child + ½ · Σ edge children) / 4
```

A pentagon's centre child is a pentagon too, with 5/6 of the area: `(5/6 · centre child + ½ · Σ edge children) / (10/3)`.

`cellToChildren` / `cellToParents` return the cells together with these weights.

![two levels: resolution 8 (teal) under resolution 7 (white)](docs/demo_levels.png)

## Usage (TypeScript)

The library is a single file without dependencies: [`src/e4.ts`](src/e4.ts).

```ts
import { lonLatToCell, cellToLonLat, cellToBoundary, cellNeighbors, gridDisk, gridRing, polygonToCells,
         cellToChildren, cellToParents, cellArea, getNumCells } from './src/e4.ts';

const id = lonLatToCell([16.37, 48.21], 9);   // '4800000bb0000066'
cellToLonLat(id);                             // centre [lon, lat]
cellToBoundary(id);                           // closed ring [lon, lat][], longitudes unwrapped at ±180°
cellNeighbors(id);                            // 6 ids (pentagons: 5)
gridDisk(id, 2);                              // the cell and every cell within 2 steps: 19 ids, nearest first
gridRing(id, 2);                              // only the cells exactly 2 steps away: 12 ids
polygonToCells([[[9.5, 46.4], [17.2, 46.4], [17.2, 49.0], [9.5, 49.0]]], 9);   // cells with their centre in the polygon
cellToChildren(id);                           // [{ id, weight: 1 }, 6 × { id, weight: 0.5 }]
cellToParents(id);                            // [{ id, weight: 1 }] or 2 × { id, weight: 0.5 }
cellArea(9);                                  // m²
getNumCells(9);                               // 2,621,442
```

**Polygons** for `polygonToCells` are lists of rings as in GeoJSON: the outline first, then holes. Edges are straight
lines in lon/lat. A polygon across the antimeridian needs continuous longitudes (170 → 190) or has to be split at
±180°. Austria at resolution 10 (1,726 cells) takes about 50 ms.

**Cell ids** are 64 bits, written as 16 hex digits: `res` (5 bits) | `face` (5) | `i` (27) | `j` (27). Here
`(i, j, 2^res − i − j)` are the cell centre's lattice coordinates on icosahedron face `face`. A centre on a face edge
or vertex belongs to the lowest face index that contains it.

Invalid input (a latitude beyond ±90°, a resolution outside 0–26, a string that is not a cell id) throws a `RangeError`.
Cells at resolution 0 have no parents and cells at resolution 26 no children; both return an empty list.

Point → cell takes about 2 µs and a cell boundary about 15 µs (Node 26, laptop).

## Pentagons

By default the 12 pentagons have 5/6 of the hexagon area, as in every ISEA hexagon grid. `new HexGrid(undefined, { equalPentagons: true })`
gives all `10·4^r + 2` cells of a resolution exactly the same area instead. It moves every point along the ray from
the nearest icosahedron vertex, so that each pentagon grows by 6/5 and everything else shrinks by the same factor
`5n²/(5n²+1)` (`pentagonWarp` in `src/e4.ts`). This is off by default because the shift depends on the resolution, so
the levels no longer stack exactly (measured by `test/pentagons.ts`):

| | equal pentagons | default |
|---|---|---|
| pentagon area / hexagon area | 1.0000 | 0.8333 |
| elongation of the 5 cells around each pentagon | up to 1.25 | up to 1.18 |
| elongation median / p90 / max, res 7 | 1.16 / 1.19 / 1.25 | 1.16 / 1.19 / 1.21 |
| an edge child lies in its parent with | ½ ± 0.07 % (res 6, median), ½ ± 0.007 % (res 9) | exactly ½ |
| the same within 5 cells of a pentagon | ½ ± 3.3 % | exactly ½ |
| points that fall into a different cell than in the default grid | 0.15 % (res 6), 0.02 % (res 9) | |

With the option, `cellToChildren` and `cellToParents` still return ½ for the split cells (and `3n²/(5n²+1)` ≈ 0.6
between a pentagon and its edge children), which is then an approximation. The cell ids do not record the option, so
do not mix ids from the two variants.

## Demo

![the E4 demo on a MapLibre globe](docs/demo_globe.png)

A MapLibre globe with the grid at every zoom level, an A5 comparison and colouring by elongation:
**https://stefjow.github.io/e4/**. To run it locally:

```bash
npm install
npm run build      # -> demo/dist
npm run serve      # http://127.0.0.1:8765
```

Land: [Natural Earth](https://www.naturalearthdata.com) (public domain).

## Python reference

[`python/`](python):
- `e4.py`: projection and grid
- `optimize.py`: fits the flow coefficients
- `orient.py`: the orientation search
- `authalic_coeffs.py`: the series for the authalic latitude
- `checks.py`, `test_grid.py`: tests
- `measure/`: comparison with A5 and H3, and with the ISEA, RTEA and IVEA projections
- `make_reference.py`: test vectors for the TypeScript port

```bash
python -m venv .venv && .venv/bin/pip install -r python/requirements.txt
cd python && ../.venv/bin/python test_grid.py fits/deg2_p4.npy
```

## Tests

`npm test` compares the TypeScript port with the Python reference (to about 1e-15) and checks the latitude
conversion against the ellipsoid, neighbours, cell counts and the parent/child weights. It checks `gridDisk`,
`gridRing` and `polygonToCells` against brute force, and the cell areas with and without equal pentagons.

## Limitations

- The 12 pentagons have 5/6 of the hexagon area (all at sea). There is an option that makes them equal, see
  [Pentagons](#pentagons).
- The demo cannot draw above about 85° latitude (MapLibre globe).

## Related work and credits

E4 uses the ISEA aperture-4 hexagon hierarchy (Sahr et al. 2003, [DGGRID](https://github.com/sahrk/DGGRID)) on top of
Snyder's (1992) equal-area polyhedral projection. Other equal-area face maps are the slice-and-dice projections of
van Leeuwen & Strebe (2006; IVEA), Snyder-type maps on other solids (RTEA in [DGGAL](https://github.com/ecere/dggal),
DSEA in [A5](https://a5geo.org)) and Petroff's (2021) octahedral projection, which has one parameter tuned numerically
for low angular distortion. Two earlier ideas lower distortion in a similar way:
- Dyer & Snyder (1989) compose an equal-area map with area-preserving transforms; Strebe (2019) surveys such transforms.
- Optimal-transport registration (Angenent et al. 2003, Haker et al. 2004) optimises over divergence-free flows,
  building on Moser (1965).

E4 applies this to the ISEA face map, with:
- a low-order polynomial stream function that vanishes on the face sub-triangle edges;
- the symplectic implicit midpoint rule as integrator (Hairer et al. 2006).

As far as we know that construction is new. Its result is not: it ends up very close to IVEA, see below.

### Face projections compared

ISEA, RTEA and IVEA are one construction with three different reference points. The great circles through the face
centre (ISEA), the edge midpoint (RTEA) or the vertex (IVEA) become straight lines, and the distance along them is set
so that areas are kept. This is how DGGAL implements all three. `python/measure/altproj.py` builds them on E4's
lattice, and `compare_projections.py` measures the ratio of the two principal scale factors at 400 000 random points.
That ratio is the elongation of a small cell.

| face map | scale ratio median / p90 / p99 / max | max. angular deformation | distance to E4's map, median / max |
|---|---|---|---|
| ISEA (Snyder 1992) | 1.167 / 1.287 / 1.330 / 1.353 | 17.3° | 14 km / 75 km |
| RTEA | 1.153 / 1.231 / 1.270 / 1.292 | 14.6° | 9 km / 32 km |
| IVEA (van Leeuwen & Strebe 2006) | 1.154 / 1.195 / 1.210 / 1.214 | 11.1° | 4.5 km / 15 km |
| E4 | 1.157 / 1.192 / 1.205 / 1.212 | 11.0° | |

The flow that E4 fits numerically ends up within 15 km of the IVEA map and is no rounder. IVEA has a closed form,
while E4's flow needs a few Newton steps per point. The ISEA row reproduces the maximum that Snyder (1992) gives,
17.27°. RTEA is Snyder's construction on the rhombic triacontahedron, on which Liang et al. (2022) build an
aperture-4 hexagon grid; it is measured here the way DGGAL lays it out, on the icosahedron net.

The orientation follows Fuller's Dymaxion and Barnes (2019), who found icosahedron orientations with all vertices at
sea; E4 maximises the smallest vertex-to-land distance instead.

- Snyder, J. P. (1987). *Map Projections: A Working Manual*. USGS Professional Paper 1395. [doi](https://doi.org/10.3133/pp1395)
- Snyder, J. P. (1992). An equal-area map projection for polyhedral globes. *Cartographica* 29(1), 10–21. [doi](https://doi.org/10.3138/27H7-8K88-4882-1752)
- Sahr, K., White, D., Kimerling, A. J. (2003). Geodesic discrete global grid systems. *Cartography and Geographic Information Science* 30(2), 121–134. [doi](https://doi.org/10.1559/152304003100011090)
- van Leeuwen, D., Strebe, D. (2006). A "slice-and-dice" approach to area equivalence in polyhedral map projections. *CaGIS* 33(4), 269–286. [doi](https://doi.org/10.1559/152304006779500687)
- Liang, X., Ben, J., Wang, R., Liang, Q., Huang, X., Ding, J. (2022). Construction of rhombic triacontahedron discrete global grid systems. *International Journal of Digital Earth* 15(1), 1760–1783. [doi](https://doi.org/10.1080/17538947.2022.2130459)
- Dyer, J. A., Snyder, J. P. (1989). Minimum-error equal-area map projections. *The American Cartographer* 16(1), 39–46. [doi](https://doi.org/10.1559/152304089783875613)
- Strebe, D. (2019). A bevy of area-preserving transforms for map projection designers. *CaGIS* 46(3), 260–276. [doi](https://doi.org/10.1080/15230406.2018.1452632)
- Petroff, M. A. (2021). A square equal-area map projection with low angular distortion, minimal cusps, and closed-form solutions. *ACM TSAS* 7(4). [doi](https://doi.org/10.1145/3460521)
- Angenent, S., Haker, S., Tannenbaum, A. (2003). Minimizing flows for the Monge–Kantorovich problem. *SIAM J. Math. Anal.* 35(1), 61–97. [doi](https://doi.org/10.1137/S0036141002410927)
- Haker, S., Zhu, L., Tannenbaum, A., Angenent, S. (2004). Optimal mass transport for registration and warping. *IJCV* 60(3), 225–240. [doi](https://doi.org/10.1023/B:VISI.0000036836.66311.97)
- Moser, J. (1965). On the volume elements on a manifold. *Trans. AMS* 120(2), 286–294. [doi](https://doi.org/10.1090/S0002-9947-1965-0182927-5)
- Hairer, E., Lubich, C., Wanner, G. (2006). *Geometric Numerical Integration*, 2nd ed. Springer.
- Barnes, R. (2020). Optimal orientations of discrete global grids and the Poles of Inaccessibility. *International Journal of Digital Earth* 13(7), 803–816. [doi](https://doi.org/10.1080/17538947.2019.1576786)

## License

[Apache-2.0](LICENSE)
