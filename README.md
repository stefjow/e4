# E4

**A hexagon grid for the whole globe in which every hexagon has exactly the same area and stays close to round.**

![H3, A5 and E4 cells in Seoul and Sydney at the same scale. H3 cells are 24.9 km² in Seoul and 43.5 km² in Sydney, A5 cells are 32.4 km² and E4 cells 48.6 km² in both](docs/comparison.webp)

*H3, A5 and E4 at the same scale. Seoul and Sydney are close to the extremes for H3; its cells are typically rounder
(elongation 1.05) than those of E4 (1.15). Map: [OpenFreeMap](https://openfreemap.org) ©
[OpenMapTiles](https://www.openmaptiles.org), data © [OpenStreetMap](https://www.openstreetmap.org/copyright) contributors.*

E4 stands for **E**qual area and aperture **4**: each resolution has four times as many cells as the one before, so
each resolution matches one web-map zoom level.

**[Live demo](https://stefjow.github.io/e4/)**

> Status: v1.0. The [cell ids are stable](#stability): an id never changes its meaning.

## Why

H3 cells are round, but their areas differ by a factor of two. A5 cells have equal areas, but are elongated.
Equal-area hexagons on an icosahedron lie in between, and how round they are depends on the face projection:

| grid | cell shape | area of the largest vs smallest cell | elongation median / p90 / max |
|---|---|---|---|
| [H3](https://h3geo.org) res 4 | hexagons | **0.60 / 1.19** of the mean | 1.05 / 1.13 / 1.25 |
| [A5](https://a5geo.org) res 7 | pentagons | exactly equal | **1.67 / 1.75 / 1.81** |
| ISEA4H res 7 (Snyder's ISEA projection) | hexagons | exactly equal | 1.17 / 1.28 / 1.33 |
| the same lattice with the RTEA projection | hexagons | exactly equal | 1.15 / 1.23 / 1.26 |
| **E4 res 7** (IVEA projection) | hexagons | **exactly equal** | **1.15 / 1.20 / 1.21** |

*Elongation* = √(λmax/λmin) of a cell's second-moment tensor (1 = regular hexagon), measured on the cells of
20 000 random points (`python/measure/`). Areas are areas on the WGS84 ellipsoid.

E4 combines known parts: an aperture-4 hexagon lattice, the IVEA projection, which is the roundest of the three, an
orientation with all pentagons far out at sea, and cell ids that form a quadtree.

## How it works

1. **Lattice.** An icosahedron with an aperture-4 hexagon lattice on each of its 20 faces: the ISEA4H structure
   from Sahr, White & Kimerling (2003). Resolution `r` has `n = 2^r` lattice steps per face edge and `10·4^r + 2`
   cells. Twelve of them are pentagons, one at each icosahedron vertex.
2. **Projection.** The sphere is mapped to the icosahedron faces with **IVEA**, the icosahedral vertex-oriented
   equal-area projection (van Leeuwen & Strebe 2006). Great circles through the nearest icosahedron vertex become
   straight lines. For a point at the angle θ from the face edge (seen from that vertex) and the chord length c from the
   vertex, with h = 31.7° (half an icosahedron edge) and the inradius ϱ of the planar face:
   - the area between the edge and the great circle, `E = θ − asin(cos h · sin θ)`, is kept: in the plane, the straight
     line meets the segment from edge midpoint to face centre at the fraction `t = 30 E / π`;
   - the distance along the line is `ϱ √(3 + t²) · c / c_far`, where c_far is the chord from the vertex to
     the point where the great circle meets that segment.

   The inverse is closed as well: `tan θ = sin E / (cos E − cos h)`. PROJ (9.9 or newer) computes the same map with
   `+proj=ivea +ellps=WGS84 +orient_lat=32.897875 +orient_lon=17.200689 +azi=15.32087`; the test suite compares the two.
3. **Orientation.** The icosahedron is rotated so that all 12 pentagons are at least 190 km from land
   (`python/orient.py`, see Barnes 2019 below).
4. **Ellipsoid.** Longitude and latitude are WGS84. Each latitude is first converted to its authalic latitude
   (Snyder 1987). This maps the ellipsoid onto a sphere of the same area without changing any area, and the grid is
   built on that sphere. So the cells have equal area on the WGS84 ellipsoid itself, not only on a sphere. The two
   latitudes differ by at most 0.128° (14 km), and shapes change by at most 0.2%.

**Why not rounder?** Around each icosahedron vertex, the sphere's 360° have to fit into 300° of the flat net. For
an equal-area map this forces an elongation of at least 6/5 at the vertex, so the maximum of 1.21 is close to the
lowest possible one. Towards the face centre the elongation falls to about 1.05. For the typical value of 1.15 there is
no such proof. E4 v0.2 used a projection that was fitted numerically for low elongation; it ended up within 15 km of IVEA
and was no rounder ([code](https://github.com/stefjow/e4/tree/13fded4/python)).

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

The same holds across several levels: a cell consists only of whole cells and cells that an edge cuts exactly in half.

| levels down | whole + half cells in a hexagon | sum |
|---|---|---|
| 1 | 1 + 6 | 4 |
| 2 | 13 + 6 | 16 |
| 3 | 55 + 18 | 64 |
| 4 | 241 + 30 | 256 |

So every cell lies in one cell of any coarser resolution (weight 1) or in two (½ each). `cellToChildren(id, res)` and
`cellToParents(id, res)` return the cells with these weights. For several levels, pass the target resolution instead of
chaining single steps: each step spreads the values further, and after 3 steps 33 % of the weight is in the wrong place.

These functions are for values. To store and look up cells there is also a tree in which every cell has exactly one
parent, see [Cell ids](#cell-ids).

![two levels: resolution 8 (teal) under resolution 7 (white)](docs/demo_levels.png)

## Usage (TypeScript / JavaScript)

```bash
echo "allow-remote=root" >> .npmrc     # npm 12 and newer refuse packages from a URL by default
npm install https://github.com/stefjow/e4/releases/download/v1.0.0/e4-js-1.0.0.tgz
```

This installs compiled JavaScript (ES modules) with type declarations. There are no dependencies: the library is the single
file [`src/e4.ts`](src/e4.ts), which can also be copied into a project.

```ts
import { lonLatToCell, cellToLonLat, cellToBoundary, cellNeighbors, gridDisk, gridRing, polygonToCells, cellToChildren,
         cellToParents, treeParent, treeChildren, idRange, cellArea, getNumCells } from 'e4-js';

const id = lonLatToCell([16.37, 48.21], 9);   // '0a1a620000000000'
cellToLonLat(id);                             // centre [lon, lat]
cellToBoundary(id);                           // closed ring [lon, lat][], longitudes unwrapped at ±180°
cellToBoundary(id, 0);                        // the same with the 6 corners only
cellNeighbors(id);                            // 6 ids (pentagons: 5)
gridDisk(id, 2);                              // the cell and every cell within 2 steps: 19 ids, nearest first
gridRing(id, 2);                              // only the cells exactly 2 steps away: 12 ids
polygonToCells([[[9.5, 46.4], [17.2, 46.4], [17.2, 49.0], [9.5, 49.0]]], 9);   // cells with their centre in the polygon

cellToChildren(id);                           // for values: [{ id, weight: 1 }, 6 × { id, weight: 0.5 }]
cellToChildren(id, 12);                       // the same three levels down: 55 whole and 18 half cells
cellToParents(id);                            // [{ id, weight: 1 }] or 2 × { id, weight: 0.5 }
cellToParents(id, 6);                         // the same three levels up

treeParent(id, 6);                            // for storage: the one ancestor at resolution 6
treeChildren(id, 11);                         // the 16 descendants at resolution 11, in id order
idRange(id);                                  // [min, max] of the ids of all descendants
cellArea(9);                                  // m²
getNumCells(9);                               // 2,621,442
```

**Outlines.** The edges are straight lines in the face plane, so on a map they are very slightly curved. By default the
outline contains the edge midpoints. With `0` as second argument it has the corners only, which moves an edge by at most
0.7 % of the cell width (2.3 % for the cells on an icosahedron edge). Neighbouring cells still fit together without gaps.

**Polygons** for `polygonToCells` are lists of rings as in GeoJSON: the outline first, then holes. Edges are straight
lines in lon/lat. A polygon across the antimeridian needs continuous longitudes (170 → 190) or has to be split at
±180°. Austria at resolution 10 (1,736 cells) takes about 40 ms.

Invalid input (a latitude beyond ±90°, a resolution outside 0–26, a string that is not a cell id) throws a `RangeError`.
Cells at resolution 0 have no parents and cells at resolution 26 no children; both return an empty list.

Point → cell takes about 0.6 µs and a cell boundary about 3 µs (Node 26, laptop).

## Cell ids

An id has 64 bits and is written as 16 hex digits:

```
rhombus (4 bits) | one digit 0–3 per resolution level (2 bits each) | 1 | 0 … 0
```

The 20 faces are paired into 10 rhombi, each with a quadtree on the lattice coordinates of the cell centres. So
- every cell has exactly one **tree parent** and 4 **tree children**: its centre child and 3 of its 6 edge children;
- the ids of all descendants of a cell form one contiguous range, across all resolutions (`idRange`):
  `WHERE id BETWEEN min AND max`;
- a descendant can be addressed as parent plus position, e.g. with a bitmap of 256 bits per parent four levels up;
- up to resolution 13, the first 8 hex digits identify the cell;
- as unsigned 64-bit numbers (`BigInt('0x' + id)`) the ids sort in the same order.

Two of the 12 pentagons lie on no rhombus (first digit `a` and `b`, in the Mediterranean and in the South Pacific) and
have one tree child instead of 4.

The tree is for storage, not for averages. A tree parent contains its edge children only by half, and over several levels
the descendants drift away from the cell. Measured from resolution 10 to 7, only 41 % of the cells lie in the hexagon of
their tree parent, and the centre of the descendants is 26 km away from the centre of the cell, which is 60 km wide. For
averages use `cellToChildren(id, res)`. To find out which stored blocks are in view, use the extent of the descendants, not
the outline of the parent.

### Stability

Since v1.0.0 the ids are frozen, so they can be stored for good: a point keeps its id, and an id keeps its cell. That covers
the bit layout, the order of the digits, the numbering of the rhombi, which rhombus owns the points on edges and vertices,
the orientation, the projection and the conversion from WGS84. A change to any of these would be a new grid with a new name.
`test/frozen_ids.json` holds points and cells with their ids and is never regenerated.

Two limits: a point within rounding error (about 10⁻⁸ m) of a cell boundary can fall on either side, depending on the
platform. And the frozen cells are those of the default grid, not of the `equalPentagons` option.

## Pentagons

By default the 12 pentagons have 5/6 of the hexagon area, as in every ISEA hexagon grid. `new HexGrid(undefined, { equalPentagons: true })`
gives all `10·4^r + 2` cells of a resolution exactly the same area instead. It moves every point along the ray from
the nearest icosahedron vertex, so that each pentagon grows by 6/5 and everything else shrinks by the same factor
`5n²/(5n²+1)` (`pentagonWarp` in `src/e4.ts`). This is off by default because the shift depends on the resolution, so
the levels no longer stack exactly (measured by `test/pentagons.ts`):

| | equal pentagons | default |
|---|---|---|
| pentagon area / hexagon area | 1.0000 | 0.8333 |
| elongation of the 5 cells around each pentagon | up to 1.26 | up to 1.19 |
| elongation median / p90 / max, res 7 | 1.15 / 1.20 / 1.26 | 1.15 / 1.20 / 1.21 |
| an edge child lies in its parent with | ½ ± 0.07 % (res 6, median), ½ ± 0.007 % (res 9) | exactly ½ |
| the same within 5 cells of a pentagon | ½ ± 3.3 % | exactly ½ |
| points that fall into a different cell than in the default grid | 0.15 % (res 6), 0.02 % (res 9) | |

With the option, `cellToChildren` and `cellToParents` still return ½ for the split cells (and, for one level, `3n²/(5n²+1)` ≈ 0.6
between a pentagon and its edge children), which is then an approximation. The cell ids do not record the option, so
do not mix ids from the two variants.

## Demo

![the E4 demo on a MapLibre globe](docs/demo_globe.png)

A MapLibre globe with the grid at every zoom level and colouring by elongation:
**https://stefjow.github.io/e4/**. To run it locally:

```bash
npm install
npm run build      # -> demo/dist
npm run serve      # http://127.0.0.1:8765
```

Land: [Natural Earth](https://www.naturalearthdata.com) (public domain).

## Python reference

[`python/`](python):
- `e4.py`: projection, grid and ids. `lonlat_to_id` and `id_to_lonlat` work on NumPy arrays
- `orient.py`: the orientation search
- `authalic_coeffs.py`: the series for the authalic latitude
- `checks.py`, `test_grid.py`: tests
- `measure/`: comparison with A5 and H3, and with the ISEA and RTEA projections; `compare_grids.py` draws the picture above
- `make_reference.py`, `make_proj_reference.py`: test vectors for the TypeScript library, from Python and from PROJ

```bash
python -m venv .venv && .venv/bin/pip install -r python/requirements.txt
cd python && ../.venv/bin/python test_grid.py
```

## Tests

`npm test` compares the TypeScript library with the Python reference (to about 1e-15) and with PROJ, and checks the
latitude conversion against the ellipsoid, neighbours, cell counts and the parent/child weights. It checks that the ids
are complete, unique and form a tree, that a fixed set of points keeps its ids (`test/frozen_ids.json`), and that the area
weights over 1 to 5 levels match sampled areas. It compares `gridDisk`, `gridRing` and `polygonToCells` with brute force, and measures
the cell areas with and without equal pentagons.

## Limitations

- The 12 pentagons have 5/6 of the hexagon area (all at sea). There is an option that makes them equal, see
  [Pentagons](#pentagons).
- The demo cannot draw above about 85° latitude (MapLibre globe).

## Related work and credits

E4 uses the ISEA aperture-4 hexagon hierarchy (Sahr et al. 2003, [DGGRID](https://github.com/sahrk/DGGRID)) with the
IVEA projection (van Leeuwen & Strebe 2006). [DGGAL](https://github.com/ecere/dggal) uses IVEA for hexagon grids with
aperture 3 and 7, and [A5](https://a5geo.org) uses the same construction for its pentagons. The 10 rhombi plus 2 single
cells are also how DGGRID numbers such grids; the bit layout of the ids follows [S2](https://s2geometry.io).

ISEA, RTEA and IVEA are one construction with three different reference points: the great circles through the face
centre (ISEA), the edge midpoint (RTEA) or the vertex (IVEA) become straight lines. `python/measure/altproj.py` builds
them on E4's lattice, and `compare_projections.py` measures the ratio of the two principal scale factors at 400 000 random
points. That ratio is the elongation of a small cell.

| face map | scale ratio median / p90 / p99 / max | max. angular deformation | distance to IVEA, median / max |
|---|---|---|---|
| ISEA (Snyder 1992) | 1.167 / 1.287 / 1.330 / 1.353 | 17.3° | 10 km / 60 km |
| RTEA | 1.153 / 1.231 / 1.270 / 1.292 | 14.6° | 7 km / 37 km |
| **IVEA**, used by E4 | 1.154 / 1.195 / 1.210 / 1.214 | 11.1° | |

The ISEA row reproduces the maximum that Snyder (1992) gives, 17.27°. RTEA is Snyder's construction on the rhombic
triacontahedron, on which Liang et al. (2022) build an aperture-4 hexagon grid; it is measured here the way DGGAL lays
it out, on the icosahedron net.

The orientation follows Fuller's Dymaxion and Barnes (2019), who found icosahedron orientations with all vertices at
sea; E4 maximises the smallest vertex-to-land distance instead.

- Snyder, J. P. (1987). *Map Projections: A Working Manual*. USGS Professional Paper 1395. [doi](https://doi.org/10.3133/pp1395)
- Snyder, J. P. (1992). An equal-area map projection for polyhedral globes. *Cartographica* 29(1), 10–21. [doi](https://doi.org/10.3138/27H7-8K88-4882-1752)
- Sahr, K., White, D., Kimerling, A. J. (2003). Geodesic discrete global grid systems. *Cartography and Geographic Information Science* 30(2), 121–134. [doi](https://doi.org/10.1559/152304003100011090)
- van Leeuwen, D., Strebe, D. (2006). A "slice-and-dice" approach to area equivalence in polyhedral map projections. *CaGIS* 33(4), 269–286. [doi](https://doi.org/10.1559/152304006779500687)
- Liang, X., Ben, J., Wang, R., Liang, Q., Huang, X., Ding, J. (2022). Construction of rhombic triacontahedron discrete global grid systems. *International Journal of Digital Earth* 15(1), 1760–1783. [doi](https://doi.org/10.1080/17538947.2022.2130459)
- Barnes, R. (2020). Optimal orientations of discrete global grids and the Poles of Inaccessibility. *International Journal of Digital Earth* 13(7), 803–816. [doi](https://doi.org/10.1080/17538947.2019.1576786)

## License

Copyright 2026 Stefan Weingärtner. Licensed under [Apache-2.0](LICENSE).
