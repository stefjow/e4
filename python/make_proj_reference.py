"""Reference points from PROJ (>= 9.9) for the projection test (../test/reference_proj.json).
usage: python make_proj_reference.py     (needs the `proj` command line tool)

PROJ's IVEA with E4's orientation is the same map; only its net arranges the 20 faces differently."""
import json, subprocess
from pathlib import Path
import numpy as np
from e4 import Projection, xyz_to_lonlat, VERT0_LAT, VERT0_LON, VERT0_AZ

ARGS = ['+proj=ivea', '+ellps=WGS84', f'+orient_lat={VERT0_LAT}', f'+orient_lon={VERT0_LON}', f'+azi={VERT0_AZ}']
rng = np.random.default_rng(31)
v = rng.normal(size=(4000, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
face = Projection().forward(v)[0]
pick = np.concatenate([np.where(face == f)[0][:6] for f in range(20)])          # 6 points per face
ll = np.round(xyz_to_lonlat(v[pick]), 9)
out = subprocess.run(['proj', '-f', '%.9f', *ARGS], input='\n'.join(f'{a} {b}' for a, b in ll), capture_output=True, text=True, check=True).stdout
xy = [[float(x) for x in line.split()[:2]] for line in out.strip().split('\n')]
json.dump([dict(lonlat=p.tolist(), xy=q) for p, q in zip(ll, xy)], open(Path(__file__).parent.parent / 'test/reference_proj.json', 'w'), indent=0)
print('proj', *ARGS, '->', len(xy), 'points')
