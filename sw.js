// Service worker: guarda la app y Pyodide en caché para usarla sin conexión tras la primera carga.
// Si cambias archivos de la app, sube el número de CACHE para que se actualice.
const CACHE = "algebra-v8";
const SHELL = ["./", "index.html", "app.js", "worker.js", "manifest.webmanifest", "catalog.json",
  "katex/katex.min.js", "katex/katex.min.css", "py/engine.py", "py/steps.py", "py/catalog.py", "py/plots.py", "plotly.min.js", "latex2expr.js", "visual.js", "mathlive/mathlive.min.js", "icon-192.png"];
self.addEventListener("install", e => { e.waitUntil(caches.open(CACHE).then(c => c.addAll(SHELL))); self.skipWaiting(); });
self.addEventListener("activate", e => {
  e.waitUntil(caches.keys().then(ks => Promise.all(ks.filter(k => k !== CACHE).map(k => caches.delete(k)))));
  self.clients.claim();
});
self.addEventListener("fetch", e => {
  if (e.request.method !== "GET") return;
  const same = new URL(e.request.url).origin === self.location.origin;
  const store = r => { if (r && r.ok && (r.type === "basic" || r.type === "cors")) { const cp = r.clone(); caches.open(CACHE).then(c => c.put(e.request, cp)); } return r; };
  if (same) {
    // archivos de la app: primero la red (así las actualizaciones se ven sin borrar nada); sin conexión, la caché
    e.respondWith(fetch(e.request).then(store).catch(() => caches.match(e.request)));
  } else {
    // Pyodide y otros CDN: primero la caché (pesan mucho)
    e.respondWith(caches.match(e.request).then(hit => hit || fetch(e.request).then(store)));
  }
});
