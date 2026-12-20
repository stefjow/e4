import * as maplibregl from 'maplibre-gl';
import { HexGrid, VERTS, vecToLonLat, R_EARTH_KM } from '../../src/e4.ts';
import type { CoverRequest, CoverResult } from './cover.ts';

const $ = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;
const ui = {
  status: $('status'), res: $('res-label'), area: $('area-label'), count: $('count-label'), time: $('time-label'),
  offset: $<HTMLInputElement>('offset'), offsetVal: $('offset-val'),
  fixed: $<HTMLInputElement>('fixed'), fixedRes: $<HTMLInputElement>('fixed-res'), fixedVal: $('fixed-val'),
  color: $<HTMLInputElement>('color'), mode: $('mode'), parent: $<HTMLInputElement>('parent'),
  opacity: $<HTMLInputElement>('opacity'), opacityVal: $('opacity-val'),
  pent: $<HTMLButtonElement>('pent'), info: $('info'), legend: $('legend'),
  panel: $('panel'), toggle: $<HTMLButtonElement>('toggle'), summary: $('summary'),
};
// phones: the panel body folds out from a one-line header (CSS hides the toggle on wide screens)
ui.toggle.onclick = () => ui.toggle.setAttribute('aria-expanded', String(ui.panel.classList.toggle('open')));

const ACCENT = '#4fd6c2', FLAME = '#e8752a', CORE = '#f6c548', GROUND = '#0a1014';
const EMPTY: GeoJSON.FeatureCollection = { type: 'FeatureCollection', features: [] };
// elongation colour ramp: round = accent, 1.25 = yellow, 1.8 = flame red
const EL_COLOR: maplibregl.ExpressionSpecification = ['interpolate', ['linear'], ['get', 'el'], 1.0, ACCENT, 1.25, CORE, 1.5, FLAME, 1.8, '#e2552b'];

const params = new URLSearchParams(location.hash.slice(1));
const map = new maplibregl.Map({
  container: 'map',
  center: [Number(params.get('lon') ?? 15), Number(params.get('lat') ?? 30)],
  zoom: Number(params.get('z') ?? 1.6),
  maxPitch: 0,
  dragRotate: false,
  attributionControl: { compact: true },
  style: {
    version: 8,
    projection: { type: 'globe' },
    sky: { 'atmosphere-blend': ['interpolate', ['linear'], ['zoom'], 0, 1, 5, 1, 7, 0] },
    sources: {
      land: { type: 'geojson', data: 'land.geojson', attribution: 'Natural Earth' },
      cells: { type: 'geojson', data: EMPTY, promoteId: 'id' },
      a5: { type: 'geojson', data: EMPTY, promoteId: 'id' },
      parent: { type: 'geojson', data: EMPTY },
    },
    layers: [
      { id: 'bg', type: 'background', paint: { 'background-color': GROUND } },
      { id: 'land', type: 'fill', source: 'land', paint: { 'fill-color': '#1b2a33' } },
      { id: 'borders', type: 'line', source: 'land', paint: { 'line-color': '#2c3e48', 'line-width': 0.5 } },
      { id: 'a5-fill', type: 'fill', source: 'a5', layout: { visibility: 'none' },
        paint: { 'fill-color': EL_COLOR, 'fill-opacity': ['case', ['boolean', ['feature-state', 'hover'], false], 0.75, 0.45] } },
      { id: 'a5-line', type: 'line', source: 'a5', paint: { 'line-color': FLAME, 'line-opacity': 0.8, 'line-width': ['interpolate', ['linear'], ['zoom'], 1, 0.6, 8, 1.4] } },
      { id: 'cells-fill', type: 'fill', source: 'cells',
        paint: {
          'fill-color': ACCENT,
          'fill-opacity': ['case', ['boolean', ['feature-state', 'hover'], false], 0.35, 0.04],
        } },
      { id: 'cells-line', type: 'line', source: 'cells',
        paint: { 'line-color': ACCENT, 'line-opacity': 0.7, 'line-width': ['interpolate', ['linear'], ['zoom'], 1, 0.6, 8, 1.4] } },
      { id: 'parent-line', type: 'line', source: 'parent',
        paint: { 'line-color': '#f2f7f6', 'line-opacity': 0.9, 'line-width': ['interpolate', ['linear'], ['zoom'], 1, 1.4, 8, 2.8] } },
      { id: 'pent-line', type: 'line', source: 'cells', filter: ['==', ['get', 'pent'], 1],
        paint: { 'line-color': CORE, 'line-width': 2.5 } },
    ],
  },
});

// ------------------------------------------------------------------ worker round trip
const worker = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });
let reqId = 0, pending = false, again = false;

function resolution(): number {
  if (ui.fixed.checked) return Number(ui.fixedRes.value);
  return Math.max(0, Math.min(24, Math.round(map.getZoom() + Number(ui.offset.value))));
}

/** on-globe screen samples (lon/lat) and their spacing */
function screenSamples(): { samples: number[]; spacingDeg: number } {
  const c = map.getCanvas(), w = c.clientWidth, h = c.clientHeight;
  const nx = 20, ny = Math.max(6, Math.round(nx * h / w));
  const grid: (maplibregl.LngLat | null)[][] = [];
  for (let gy = 0; gy <= ny; gy++) {
    const row: (maplibregl.LngLat | null)[] = [];
    for (let gx = 0; gx <= nx; gx++) {
      const p = new maplibregl.Point(gx * w / nx, gy * h / ny);
      const ll = map.unproject(p);
      const back = map.project(ll);
      row.push(Math.hypot(back.x - p.x, back.y - p.y) < 2 ? ll : null);
    }
    grid.push(row);
  }
  const samples: number[] = [];
  let spacing = 0;
  const ang = (a: maplibregl.LngLat, b: maplibregl.LngLat) => {
    const r = Math.PI / 180, s = Math.sin((b.lat - a.lat) * r / 2) ** 2 + Math.cos(a.lat * r) * Math.cos(b.lat * r) * Math.sin((b.lng - a.lng) * r / 2) ** 2;
    return 2 * Math.asin(Math.min(1, Math.sqrt(s))) / r;
  };
  for (let gy = 0; gy <= ny; gy++) for (let gx = 0; gx <= nx; gx++) {
    const ll = grid[gy][gx];
    if (!ll) continue;
    samples.push(ll.lng, ll.lat);
    if (gx < nx && grid[gy][gx + 1]) spacing = Math.max(spacing, ang(ll, grid[gy][gx + 1]!));
    if (gy < ny && grid[gy + 1][gx]) spacing = Math.max(spacing, ang(ll, grid[gy + 1][gx]!));
  }
  return { samples, spacingDeg: spacing || 5 };
}

let lastRes = -1;
function update(resOverride?: number) {
  if (pending) { again = true; return; }
  const res = resOverride ?? resolution();
  const { samples, spacingDeg } = screenSamples();
  if (!samples.length) return;
  pending = true;
  ui.status.textContent = 'computing …';
  const req: CoverRequest = { id: ++reqId, res, ours: mode !== 'a5', a5: mode !== 'ours', parent: ui.parent.checked && mode !== 'a5', samples, spacingDeg, maxCells: 30000 };
  worker.postMessage(req);
}

worker.onmessage = (e: MessageEvent<CoverResult & { error?: string }>) => {
  pending = false;
  const r = e.data;
  if (r.error) { ui.status.textContent = 'Error: ' + r.error; return; }
  if (r.capped && r.res > 0) { update(r.res - 1); return; }    // too many cells on screen: one level coarser
  (map.getSource('cells') as maplibregl.GeoJSONSource).setData(r.ours ?? EMPTY);
  (map.getSource('a5') as maplibregl.GeoJSONSource).setData(r.a5 ?? EMPTY);
  (map.getSource('parent') as maplibregl.GeoJSONSource).setData(r.parent ?? EMPTY);
  lastRes = r.res;
  ui.res.textContent = String(r.res);
  ui.area.textContent = r.ours && r.a5 ? `${fmtArea(HexGrid.cellAreaKm2(r.res))} · A5 ${fmtArea(a5Area(r.res)).replace(' km²', '')}`
    : r.ours ? fmtArea(HexGrid.cellAreaKm2(r.res)) : `A5 ${fmtArea(a5Area(r.res))}`;
  ui.count.textContent = [r.ours ? r.nOurs.toLocaleString('en-US') : '', r.a5 ? `A5 ${r.nA5.toLocaleString('en-US')}` : ''].filter(Boolean).join(' · ');
  ui.time.textContent = `${r.ms.toFixed(0)} ms`;
  ui.summary.textContent = `res ${r.res} · ${ui.area.textContent}`;
  ui.status.textContent = '';
  (window as unknown as { gridStatus: object }).gridStatus = { id: r.id, res: r.res, n: r.nOurs, nA5: r.nA5, ms: r.ms };
  if (again) { again = false; update(); }
};

const fmtArea = (a: number) => a >= 100 ? `${Math.round(a).toLocaleString('en-US')} km²` : a >= 1 ? `${a.toFixed(1)} km²` : `${(a * 1e6).toLocaleString('en-US', { maximumFractionDigits: 0 })} m²`;

// ------------------------------------------------------------------ hover info
let hovered: { source: string; id: string | number } | null = null;
function setHover(source: string, f: maplibregl.MapGeoJSONFeature | null) {
  if (hovered) map.setFeatureState(hovered, { hover: false });
  hovered = f && f.id !== undefined ? { source, id: f.id } : null;
  if (hovered) map.setFeatureState(hovered, { hover: true });
  if (!f) { ui.info.hidden = true; return; }
  const p = f.properties as Record<string, number | string>;
  ui.info.hidden = false;
  ui.info.innerHTML = source === 'cells'
    ? `<b>E4 ${p.pent ? 'pentagon' : 'hexagon'}</b> <code>${p.id}</code><br>
       resolution ${p.res} · face ${p.face} · i ${p.i} · j ${p.j}<br>
       centre ${Number(p.lat).toFixed(4)}°, ${Number(p.lon).toFixed(4)}°<br>
       area ${fmtArea(Number(p.area))} · elongation <b>${Number(p.el).toFixed(3)}</b>`
    : `<b>A5</b> <code>${p.id}</code><br>resolution ${p.res} · area ${fmtArea(Number(p.area))}<br>elongation <b>${Number(p.el).toFixed(3)}</b>`;
}
map.on('mousemove', e => {
  const layers = mode === 'ours' ? ['cells-fill'] : mode === 'a5' ? ['a5-fill'] : ['cells-fill', 'a5-fill'];
  const fs = map.queryRenderedFeatures(e.point, { layers: layers.filter(l => map.getLayer(l)) });
  const f = fs.find(x => x.source === 'cells') ?? fs[0] ?? null;
  setHover(f?.source ?? 'cells', f);
});
map.on('mouseout', () => setHover('cells', null));

// ------------------------------------------------------------------ controls
// mode: our grid, A5, or both (both = outlines only)
let mode: 'ours' | 'a5' | 'both' = 'ours';
const fillOpacity = (base: number, hover: number): maplibregl.ExpressionSpecification =>
  ['case', ['boolean', ['feature-state', 'hover'], false], hover, base];
function applyStyle() {
  const color = ui.color.checked, both = mode === 'both';
  const a = Number(ui.opacity.value) / 100;              // fill opacity: full value when coloured, faint tint otherwise
  const hov = (base: number) => Math.min(1, base + 0.3);
  const vis = (on: boolean) => (on ? 'visible' : 'none');
  map.setLayoutProperty('cells-line', 'visibility', vis(mode !== 'a5'));
  map.setLayoutProperty('pent-line', 'visibility', vis(mode !== 'a5'));
  map.setLayoutProperty('cells-fill', 'visibility', vis(mode !== 'a5'));
  map.setLayoutProperty('a5-line', 'visibility', vis(mode !== 'ours'));
  map.setLayoutProperty('a5-fill', 'visibility', vis(mode !== 'ours'));
  map.setPaintProperty('cells-fill', 'fill-color', color && !both ? EL_COLOR : ACCENT);
  map.setPaintProperty('cells-fill', 'fill-opacity', color && !both ? fillOpacity(a, hov(a)) : fillOpacity(a * 0.15, hov(a * 0.15)));
  map.setPaintProperty('a5-fill', 'fill-color', color && !both ? EL_COLOR : FLAME);
  map.setPaintProperty('a5-fill', 'fill-opacity', color && !both ? fillOpacity(a, hov(a)) : fillOpacity(0, 0.3));
  ui.legend.hidden = !color || both;
}
ui.color.onchange = applyStyle;
ui.opacity.oninput = () => { ui.opacityVal.textContent = `${ui.opacity.value} %`; applyStyle(); };
ui.parent.onchange = () => update();
ui.mode.querySelectorAll('button').forEach(b => {
  b.onclick = () => {
    mode = b.dataset.mode as typeof mode;
    ui.mode.querySelectorAll('button').forEach(x => x.classList.toggle('on', x === b));
    applyStyle(); update();
  };
});
const a5Area = (res: number) => 4 * Math.PI * R_EARTH_KM ** 2 / (60 * 4 ** (res - 1));
ui.offset.oninput = () => { ui.offsetVal.textContent = `zoom + ${ui.offset.value}`; update(); };
(window as unknown as { setMode: (m: string) => void }).setMode = m => (ui.mode.querySelector(`[data-mode=${m}]`) as HTMLButtonElement).click();
ui.fixed.onchange = () => { ui.fixedRes.disabled = !ui.fixed.checked; ui.offset.disabled = ui.fixed.checked; update(); };
ui.fixedRes.oninput = () => { ui.fixedVal.textContent = ui.fixedRes.value; update(); };
let pentIdx = 0;
ui.pent.onclick = () => {
  const [lon, lat] = vecToLonLat(VERTS[pentIdx++ % 12]);
  map.flyTo({ center: [lon, lat], zoom: 5, duration: 2500 });
};

let timer: number | undefined;
map.on('move', () => {
  const c = map.getCenter();
  history.replaceState(null, '', `#lon=${c.lng.toFixed(3)}&lat=${c.lat.toFixed(3)}&z=${map.getZoom().toFixed(2)}`);
  ui.res.textContent = `${resolution()}${resolution() !== lastRes ? ' …' : ''}`;
});
map.on('moveend', () => { clearTimeout(timer); timer = window.setTimeout(() => update(), 60); });
map.on('load', () => { applyStyle(); update(); });
(window as unknown as { gridMap: maplibregl.Map }).gridMap = map;
