import json, sys
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 2)[0])
from gridmetrics import lonlat_to_xyz, summarize

d = json.load(open(sys.argv[1]))
a5 = [lonlat_to_xyz(np.array(r)) for r in d['a5']['cells']]
h3 = [lonlat_to_xyz(np.array(r)[:-1]) for r in d['h3']['cells']]  # drop closing point
print(f"A5 nominal cell area: {d['a5']['area_m2'] / 1e6:.2f} km2")
summarize(f"A5 res {d['a5']['res']}", a5, dens=2)
summarize(f"H3 res {d['h3']['res']}", h3, dens=8)
