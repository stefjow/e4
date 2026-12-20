// Bundle the demo viewer into demo/dist/: node demo/build.mjs
import { build } from 'esbuild';
import { cpSync, mkdirSync } from 'node:fs';

const here = new URL('.', import.meta.url).pathname;
process.chdir(here);   // run from anywhere

mkdirSync('dist', { recursive: true });
await build({
  entryPoints: { main: 'src/main.ts', worker: 'src/worker.ts' },
  outdir: 'dist', bundle: true, format: 'esm', target: 'es2022', minify: true, sourcemap: true,
  logLevel: 'info', absWorkingDir: here,
});
cpSync('index.html', 'dist/index.html');
cpSync('style.css', 'dist/style.css');
cpSync('public', 'dist', { recursive: true });
cpSync('../node_modules/maplibre-gl/dist/maplibre-gl.css', 'dist/maplibre-gl.css');
cpSync('../node_modules/maplibre-gl/dist/maplibre-gl-worker.mjs', 'dist/maplibre-gl-worker.mjs');
