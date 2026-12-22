// Headless screenshots via the Chrome DevTools Protocol: node demo/shot.mjs <url> <out.png> [js-to-run-after-load] [js-probe]
// Waits until the viewer reports a finished cover (window.gridStatus) and the map is idle.
import { spawn } from 'node:child_process';
import { writeFileSync, mkdtempSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

const [url, out, action, probe] = process.argv.slice(2);
const prof = mkdtempSync(join(tmpdir(), 'gridshot-'));
const port = 9300 + Math.floor(Math.random() * 500);
const chrome = spawn('chromium', ['--headless=new', `--remote-debugging-port=${port}`, `--user-data-dir=${prof}`, '--no-first-run',
  '--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--window-size=1400,900', 'about:blank'], { stdio: 'ignore' });
const sleep = ms => new Promise(r => setTimeout(r, ms));
let ws;
for (let i = 0; i < 50 && !ws; i++) {
  try { const t = await (await fetch(`http://127.0.0.1:${port}/json`)).json(); const pg = t.find(x => x.type === 'page'); if (pg) ws = new WebSocket(pg.webSocketDebuggerUrl); } catch { await sleep(200); }
}
await new Promise(r => ws.addEventListener('open', r));
let nid = 0; const waiting = new Map();
ws.addEventListener('message', ev => {
  const m = JSON.parse(ev.data);
  if (m.id && waiting.has(m.id)) { waiting.get(m.id)(m); waiting.delete(m.id); }
  if (m.method === 'Runtime.exceptionThrown') console.log('EXCEPTION', JSON.stringify(m.params.exceptionDetails).slice(0, 400));
  if (m.method === 'Runtime.consoleAPICalled' && ['error', 'warning'].includes(m.params.type)) console.log('CONSOLE', m.params.type, m.params.args.map(a => a.value ?? a.description).join(' ').slice(0, 300));
});
const send = (method, params = {}) => new Promise(r => { const id = ++nid; waiting.set(id, r); ws.send(JSON.stringify({ id, method, params })); });
const evaluate = async expr => (await send('Runtime.evaluate', { expression: expr, awaitPromise: true, returnByValue: true })).result?.result?.value;
await send('Runtime.enable'); await send('Page.enable');
// SHOT_MOBILE=390x844 emulates a phone viewport (device pixel ratio 2, touch)
if (process.env.SHOT_MOBILE) {
  const [width, height] = process.env.SHOT_MOBILE.split('x').map(Number);
  await send('Emulation.setDeviceMetricsOverride', { width, height, deviceScaleFactor: 2, mobile: true });
  await send('Emulation.setTouchEmulationEnabled', { enabled: true });
}
await send('Page.navigate', { url });
const waitReady = async (minId = 0) => {
  for (let i = 0; i < 300; i++) {
    const st = await evaluate(`JSON.stringify(window.gridStatus ?? null) + '|' + (window.gridMap?.loaded() ?? false) + '|' + (window.gridMap?.areTilesLoaded() ?? false)`);
    const [g, loaded, tiles] = (st ?? 'null|false|false').split('|');
    if (g !== 'null' && JSON.parse(g).id > minId && loaded === 'true' && tiles === 'true') return JSON.parse(g);
    await sleep(200);
  }
  return null;
};
let st = await waitReady();
if (action) { const id = st?.id ?? 0; await evaluate(action); await sleep(500); st = await waitReady(id); }
await sleep(800);
// SHOT_MOUSE=700,400 moves the mouse pointer there before the screenshot
if (process.env.SHOT_MOUSE) {
  const [x, y] = process.env.SHOT_MOUSE.split(',').map(Number);
  await send('Input.dispatchMouseEvent', { type: 'mouseMoved', x: x - 5, y }); await send('Input.dispatchMouseEvent', { type: 'mouseMoved', x, y });
  await sleep(500);
}
console.log('status', JSON.stringify(st));
const shot = await send('Page.captureScreenshot', { format: 'png' });
writeFileSync(out, Buffer.from(shot.result.data, 'base64'));
console.log('wrote', out);
if (probe) console.log('probe', JSON.stringify(await evaluate(probe)));
ws.close();
const closed = new Promise(r => chrome.on('exit', r));
chrome.kill(); await closed;
rmSync(prof, { recursive: true, force: true, maxRetries: 5, retryDelay: 200 });
