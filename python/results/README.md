# Results

- `final_e4.txt`, `final_isea.txt`, `final_rtea.txt`: `measure/measure_e4.py 7 20000`, and with `apex:O` and `apex:M`,
  i.e. the cells of 20 000 random points at resolution 7 with the IVEA (E4), ISEA and RTEA face maps on the same lattice.
- `projections.txt`: `measure/compare_projections.py`, scale ratio and angular deformation of the ISEA, RTEA and IVEA
  face maps at 400 000 random points, and how far they are from each other.
- `orient.txt`: `orient.py <countries.geojson> 0`, the distance of the 12 icosahedron vertices to land for the
  standard, Dymaxion and chosen orientations (WGS84 latitudes). "Raster" is the 0.25 degree land mask that the search
  uses; "coast" is the nearest coastline point of Natural Earth 10m.
