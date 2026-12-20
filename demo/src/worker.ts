import { cover, type CoverRequest } from './cover.ts';

self.onmessage = (e: MessageEvent<CoverRequest>) => {
  try {
    (self as unknown as Worker).postMessage(cover(e.data));
  } catch (err) {
    (self as unknown as Worker).postMessage({ id: e.data.id, error: String(err) });
  }
};
