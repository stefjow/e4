"""The picture at the top of the README: H3, A5 and E4 cells around two places at the same scale, over a grey map.
Tint = cell area compared with the average of that grid. Areas are areas on the WGS84 ellipsoid.
usage: node measure/region_cells.mjs 24 <cells.json>
       node measure/region_basemap.mjs <cells.json> 21 <basemap.json>
       python measure/compare_grids.py <cells.json> <basemap.json> <out.webp>"""
import json, logging, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PathCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.path import Path
sys.path.insert(0, __file__.rsplit('/', 2)[0])
from gridmetrics import lonlat_to_xyz, cell_metrics, R_EARTH

plt.rcParams['font.family'] = ['Inter', 'Noto Sans', 'DejaVu Sans']
logging.getLogger('matplotlib.font_manager').setLevel(logging.ERROR)
INK, INK2 = '#191919', '#666666'
CMAP = LinearSegmentedColormap.from_list('area', ['#94c3f7', '#ffffff', '#f59f9a'])
NORM = Normalize(-0.35, 0.35)
CELLS = {'H3': 14117882, 'A5': 15728640, 'E4': 10485762}          # number of cells at the resolutions of region_cells.mjs
KIND = {'H3': 'hexagons', 'A5': 'pentagons', 'E4': 'hexagons'}
HALF = 17.5                                                       # half panel width in km

data, basemap = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
places, grids = list(dict.fromkeys(d['place'] for d in data)), list(dict.fromkeys(d['grid'] for d in data))


def plane(xyz, c):
    """km east and north of c, equal-area"""
    east = np.cross([0, 0, 1.0], c); east /= np.linalg.norm(east)
    k = np.sqrt(2 / (1 + xyz @ c)) * R_EARTH
    return np.stack([k * (xyz @ east), k * (xyz @ np.cross(c, east))], 1)


def raster(draw, px=1000):
    """RGB image of one panel (0..1); draw(ax) paints opaque shapes in km"""
    f = plt.figure(figsize=(px / 100, px / 100), dpi=100)
    a = f.add_axes([0, 0, 1, 1]); a.set(xlim=(-HALF, HALF), ylim=(-HALF, HALF)); a.axis('off')
    draw(a); f.canvas.draw()
    img = np.asarray(f.canvas.buffer_rgba())[..., :3] / 255.0
    plt.close(f)
    return img


def draw_map(tiles, c):
    """land, green areas, water and main roads in greys, so that colour is left for the cell size"""
    P = lambda line: plane(lonlat_to_xyz(np.array(line)), c)

    def shapes(polygons):
        paths = []
        for poly in polygons:
            rings = [P(r) for r in poly if len(r) > 3]
            if rings:
                paths.append(Path(np.vstack(rings), np.concatenate([[Path.MOVETO] + [Path.LINETO] * (len(r) - 2) + [Path.CLOSEPOLY] for r in rings])))
        return paths

    def draw(ax):
        ax.add_patch(plt.Rectangle((-HALF, -HALF), 2 * HALF, 2 * HALF, color='#fbfbfa'))
        ax.add_collection(PathCollection(shapes([q for t in tiles for q in t['green']]), facecolors='#f0f1ee', edgecolors='#f0f1ee', linewidths=0.3))
        ax.add_collection(LineCollection([P(l) for t in tiles for l in t['rivers']], colors='#d3d7da', linewidths=1.0))
        ax.add_collection(PathCollection(shapes([q for t in tiles for q in t['water']]), facecolors='#d3d7da', edgecolors='#d3d7da', linewidths=0.3))
        for kinds, width, colour in ((('primary',), 0.7, '#dedcd8'), (('trunk', 'motorway'), 1.3, '#cfccc6')):
            ax.add_collection(LineCollection([P(r['l']) for t in tiles for r in t['roads'] if r['c'] in kinds], colors=colour, linewidths=width))
    return raster(draw)


origin = {d['place']: lonlat_to_xyz(np.array([d['lonlat']]))[0] for d in data}
maps = {p: draw_map(basemap[p], origin[p]) for p in places}
fig, axes = plt.subplots(len(places), len(grids), figsize=(10.2, 8.3), facecolor='white')
fig.subplots_adjust(left=0.075, right=0.995, top=0.898, bottom=0.152, wspace=0.05, hspace=0.24)
for d in data:
    ax = axes[places.index(d['place']), grids.index(d['grid'])]
    centre = lonlat_to_xyz(np.array(d['centre']))
    c = origin[d['place']]
    average = 4 * np.pi * R_EARTH ** 2 / CELLS[d['grid']]
    rings = [lonlat_to_xyz(np.array(r)) for r in d['cells']]
    rel = [cell_metrics(r, 4)[0] / average - 1 for r in rings]
    tint = raster(lambda a: a.add_collection(PolyCollection([plane(r, c) for r in rings], facecolors=CMAP(NORM(rel)), edgecolors='face', linewidths=0.6)))
    ax.imshow(maps[d['place']] * tint, extent=(-HALF, HALF, -HALF, HALF), interpolation='lanczos')      # multiply: the map shows through
    ax.add_collection(PolyCollection([plane(r, c) for r in rings], facecolors='none', edgecolors='#5c5c5c', linewidths=0.9))
    ax.add_collection(PolyCollection([plane(centre, c)], facecolors='none', edgecolors=INK, linewidths=2.2, zorder=3))
    area, _, el = cell_metrics(centre, 4)
    diff = round(100 * (area / average - 1))
    outline = plane(centre, c)
    flat = np.ptp(outline[:, 0]) > 1.4 * np.ptp(outline[:, 1])            # label on one line in a flat cell
    ax.text(*outline.mean(0), f"{area:.1f}{' ' if flat else chr(10)}km²", ha='center', va='center', fontsize=8.4 if flat else 9.5, fontweight='medium', color=INK, linespacing=1.05, zorder=4)
    note = 'average size' if diff == 0 else f"{abs(diff)} % {'larger' if diff > 0 else 'smaller'} than average"
    ax.text(0.5, -0.035, f'{note} · elongation {el:.2f}', transform=ax.transAxes, ha='center', va='top', fontsize=9.8, color=INK2)
    ax.set(xlim=(-HALF, HALF), ylim=(-HALF, HALF), aspect='equal', xticks=[], yticks=[])
    for s in ax.spines.values():
        s.set(color='#c2c2c2', linewidth=0.8)
    print(d['place'], d['grid'], f'{area:.2f} km2, {diff:+d} %, elongation {el:.3f}')
for ax, g in zip(axes[0], grids):
    res = next(d['res'] for d in data if d['grid'] == g)
    ax.text(0.5, 1.115, g, transform=ax.transAxes, ha='center', va='bottom', fontsize=15, fontweight='bold', color=INK)
    ax.text(0.5, 1.03, f'{KIND[g]}, resolution {res}', transform=ax.transAxes, ha='center', va='bottom', fontsize=10, color=INK2)
for ax, p in zip(axes[:, 0], places):
    ax.text(-0.045, 0.5, p, transform=ax.transAxes, ha='right', va='center', rotation=90, fontsize=13, fontweight='bold', color=INK)
# scale bar and colour legend
box = axes[1, 0].get_position()
km = box.width / (2 * HALF)
sb = fig.add_axes([box.x0, 0.072, 10 * km, 0.012]); sb.axis('off'); sb.plot([0, 0, 1, 1], [1, 0, 0, 1], color=INK2, lw=1.4, clip_on=False); sb.set(xlim=(0, 1), ylim=(0, 1))
fig.text(box.x0 + 10 * km + 0.01, 0.078, '10 km, same scale in all panels', fontsize=10, color=INK2, va='center')
right = axes[1, -1].get_position().x1
cb = fig.colorbar(matplotlib.cm.ScalarMappable(NORM, CMAP), cax=fig.add_axes([right - 0.30, 0.072, 0.30, 0.016]), orientation='horizontal', ticks=[-0.3, -0.15, 0, 0.15, 0.3])
cb.ax.set_xticklabels(['−30 %', '−15 %', 'average', '+15 %', '+30 %'], fontsize=9.5, color=INK2); cb.ax.tick_params(length=0, pad=3); cb.outline.set_visible(False)
fig.text(right - 0.31, 0.08, 'cell area vs. grid average', fontsize=10, color=INK2, ha='right', va='center')
fig.text(right, 0.012, 'Map: OpenFreeMap © OpenMapTiles, data © OpenStreetMap contributors', fontsize=8, color=INK2, ha='right', va='bottom')
fig.savefig(sys.argv[3], dpi=140, pil_kwargs=dict(quality=92, method=6) if sys.argv[3].endswith('.webp') else {})
print('wrote', sys.argv[3])
