// Cut the hexagon: an offline copy and quiet updates (after the Fence Challenge's sw.js).
// Scope: the lab's folder only (sw-register.js registers it with scope "<folder>/"). Several sites share the origin, so
// the caches carry their own prefix and only those are ever deleted.
// Every file of the lab: the network first, revalidated, so a new version is there at the next open; the cached copy
// after 3 s or offline. Never cached: other sites, anything but GET, test/, failed or opaque answers, no-store answers.
// A new version (VERSION changed with the files) takes over at once, with nothing to tap; the page reloads itself the
// next time it is hidden (lab.js). The cuts, the sides and the cups live in localStorage, which no version touches.
const VERSION = '2026-12-08d';
const PREFIX = 'tarp-cut-';
const CACHE = PREFIX + VERSION;
const ROOT = new URL('./', self.location).pathname;          // the lab's folder, e.g. "/sophie-taeuber-arp-problem/"
const SHELL = [
  '', 'index.html', 'lab.css', 'lab.js', 'engine/lattice-triangular.js', 'sw-register.js', 'manifest.json',
  'icons/favicon.svg', 'icons/icon-192.png', 'icons/icon-512.png', 'icons/icon-maskable-512.png', 'icons/apple-touch-icon.png',
];
const NEVER = ['test/'];

self.addEventListener('install', e => {
  e.waitUntil(caches.open(CACHE)
    .then(c => c.addAll(SHELL.map(p => new Request(ROOT + p, { cache: 'reload' }))))
    .catch(() => {}));
  self.skipWaiting();
});

self.addEventListener('activate', e => {
  e.waitUntil(caches.keys().then(keys => Promise.all(
    keys.filter(k => k.startsWith(PREFIX) && k !== CACHE).map(k => caches.delete(k)))).then(() => self.clients.claim()));
});

function keep(req, res) {
  if (res && res.ok && res.type === 'basic' && !/no-store/i.test(res.headers.get('Cache-Control') || '')) {
    const copy = res.clone();
    caches.open(CACHE).then(c => c.put(req, copy)).catch(() => {});
  }
  return res;
}

self.addEventListener('fetch', e => {
  const req = e.request;
  if (req.method !== 'GET') return;
  let url;
  try { url = new URL(req.url); } catch (_) { return; }
  if (url.origin !== self.location.origin || !url.pathname.startsWith(ROOT)) return;
  const rel = url.pathname.slice(ROOT.length);
  if (NEVER.some(p => rel.startsWith(p))) return;
  e.respondWith(new Promise(resolve => {
    let done = false;
    const fromCache = () => caches.match(req, { ignoreSearch: true })
      .then(r => r || (req.mode === 'navigate' ? caches.match(ROOT + 'index.html').then(x => x || caches.match(ROOT)) : undefined));
    const timer = setTimeout(() => fromCache().then(r => { if (r && !done) { done = true; resolve(r); } }), 3000);
    fetch(req, { cache: 'no-cache' })
      .then(res => { clearTimeout(timer); keep(req, res); if (!done) { done = true; resolve(res); } })
      .catch(() => { clearTimeout(timer); fromCache().then(r => { if (!done) { done = true; resolve(r || Response.error()); } }); });
  }));
});
