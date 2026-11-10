// JILFEMA offline cache. The first visit (online) stores the page, the app code, Python (Pyodide) and the
// packages; later visits are served from this cache, so JILFEMA starts without a network connection.
// App files carry a version tag (?v=...), so a rebuilt JILFEMA is fetched again when online.
const CACHE = "jilfema-v1";
const CACHEABLE = [self.location.origin, "https://cdn.jsdelivr.net", "https://files.pythonhosted.org",
                   "https://pypi.org"];

self.addEventListener("install", () => self.skipWaiting());
self.addEventListener("activate", (event) => event.waitUntil(self.clients.claim()));

self.addEventListener("fetch", (event) => {
  const req = event.request;
  if (req.method !== "GET" || !CACHEABLE.some((origin) => req.url.startsWith(origin))) return;
  const fresh = req.url.endsWith("app.json") || req.url.endsWith("index.html") || req.url.endsWith("/");
  event.respondWith(
    caches.open(CACHE).then(async (cache) => {
      const cached = await cache.match(req);
      if (cached && !fresh) return cached;  // cache first for code and packages
      try {
        const res = await fetch(req);
        if (res.ok) cache.put(req, res.clone());
        return res;
      } catch (err) {
        if (cached) return cached;  // offline: fall back to the stored copy
        throw err;
      }
    }),
  );
});
