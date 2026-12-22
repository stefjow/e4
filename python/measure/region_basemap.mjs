// Water, green areas and main roads around the places of region_cells.mjs, for compare_grids.py.
// Source: vector tiles from OpenFreeMap (OpenMapTiles schema, data (c) OpenStreetMap contributors, ODbL).
// usage: node region_basemap.mjs <cells.json> <radius-km> <out.json>
import { createRequire } from 'node:module';
import { readFileSync, writeFileSync } from 'node:fs';
const root = createRequire(new URL('../../package.json', import.meta.url));     // decoders that come with maplibre-gl
const { VectorTile } = await import(root.resolve('@mapbox/vector-tile'));
const pbf = await import(root.resolve('pbf')), Pbf = pbf.default ?? pbf.PbfReader ?? pbf.Pbf;

const Z = 11, ROADS = new Set(['motorway', 'trunk', 'primary']), GREEN = new Set(['wood', 'grass', 'wetland']);
const places = new Map(JSON.parse(readFileSync(process.argv[2], 'utf8')).map(d => [d.place, d.lonlat])), radius = Number(process.argv[3]);
const url = (await (await fetch('https://tiles.openfreemap.org/planet')).json()).tiles[0];
const tx = lon => (lon + 180) / 360 * 2 ** Z, ty = lat => (1 - Math.asinh(Math.tan(lat * Math.PI / 180)) / Math.PI) / 2 * 2 ** Z;
const round = c => (typeof c[0] === 'number' ? c.map(v => Math.round(v * 1e5) / 1e5) : c.map(round));
const out = {};
for (const [place, [lon, lat]] of places) {
  const dLat = radius / 111, dLon = dLat / Math.cos(lat * Math.PI / 180), tiles = [];
  for (let x = Math.floor(tx(lon - dLon)); x <= Math.floor(tx(lon + dLon)); x++) for (let y = Math.floor(ty(lat + dLat)); y <= Math.floor(ty(lat - dLat)); y++) {
    const r = await fetch(url.replace('{z}', Z).replace('{x}', x).replace('{y}', y));
    if (!r.ok) throw new Error(`tile ${Z}/${x}/${y}: HTTP ${r.status}`);
    const t = new VectorTile(new Pbf(new Uint8Array(await r.arrayBuffer()))), got = { water: [], green: [], roads: [], rivers: [] };
    const each = (name, f) => { const l = t.layers[name]; for (let i = 0; l && i < l.length; i++) { const ft = l.feature(i); f(ft.properties, ft.toGeoJSON(x, y, Z).geometry); } };
    const polygons = g => (g.type === 'Polygon' ? [g.coordinates] : g.type === 'MultiPolygon' ? g.coordinates : []), lines = g => (g.type === 'LineString' ? [g.coordinates] : g.type === 'MultiLineString' ? g.coordinates : []);
    each('water', (p, g) => got.water.push(...polygons(g).map(round)));
    each('landcover', (p, g) => { if (GREEN.has(p.class)) got.green.push(...polygons(g).map(round)); });
    each('waterway', (p, g) => { if (p.class === 'river') got.rivers.push(...lines(g).map(round)); });
    each('transportation', (p, g) => { if (ROADS.has(p.class) && !p.ramp) got.roads.push(...lines(g).map(l => ({ c: p.class, l: round(l) }))); });
    tiles.push({ x, y, z: Z, ...got });
  }
  out[place] = tiles;
  console.log(place, tiles.length, 'tiles,', tiles.reduce((s, t) => s + t.water.length, 0), 'water polygons,', tiles.reduce((s, t) => s + t.roads.length, 0), 'roads');
}
writeFileSync(process.argv[4], JSON.stringify(out));
