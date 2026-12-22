# Results

- `deg*_p*.log`: fits of the flow polynomial (`optimize.py <deg> <p> 4 <out>`), objective = (mean log(σ1/σ2)^p)^(1/p).
  Degree 2 with p = 4 (`fits/deg2_p4.npy`) is the one E4 uses. Degree 4 converged to the same level; the degree 6 and
  8 runs were stopped by hand once the objective had stopped improving.
- `final_isea.txt`, `final_opt.txt`: `measure/measure_e4.py 7 20000 [fit]`, i.e. 20 000 random points at resolution 7,
  plain ISEA4H vs E4 (DGGRID standard orientation at the time).
- `final_rtea.txt`, `final_ivea.txt`: `measure/measure_e4.py 7 20000 apex:M` and `apex:X`, the same lattice and points
  with the RTEA and IVEA face maps from `measure/altproj.py`.
- `projections.txt`: `measure/compare_projections.py`, scale ratio and angular deformation of the ISEA, RTEA, IVEA and
  E4 face maps at 400 000 random points, and how far E4's map is from the others.
- `orient.txt`: `orient.py <countries.geojson> 0`, the distance of the 12 icosahedron vertices to land for the
  standard, Dymaxion and chosen orientations (WGS84 latitudes). "Raster" is the 0.25 degree land mask that the search
  uses; "coast" is the nearest coastline point of Natural Earth 10m.
