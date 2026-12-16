var VERSION = '10';
var CACHE = 'columns-v' + VERSION;
var ASSETS = [
  './',
  './index.html',
  './styles.css?v=' + VERSION,
  './engine.js?v=' + VERSION,
  './app.js?v=' + VERSION,
  './manifest.json',
  './icon-192.png',
  './icon-512.png'
];

// الملفات الأساسية بتتجاب من الشبكة الأول والكاش احتياطي،
// عشان ما تفضلش نسخة قديمة شغالة على الجهاز.
function isCore(url) {
  return /(app\.js|engine\.js|styles\.css|index\.html)$/.test(url.split('?')[0]) ||
    /\/columns\/?$/.test(url.split('?')[0]);
}

self.addEventListener('install', function (e) {
  e.waitUntil(caches.open(CACHE).then(function (c) { return c.addAll(ASSETS); }).then(function () { return self.skipWaiting(); }));
});

self.addEventListener('activate', function (e) {
  e.waitUntil(
    caches.keys().then(function (keys) {
      return Promise.all(keys.filter(function (k) { return k !== CACHE; }).map(function (k) { return caches.delete(k); }));
    }).then(function () { return self.clients.claim(); })
  );
});

self.addEventListener('fetch', function (e) {
  var req = e.request;
  if (req.method !== 'GET') return;
  if (req.url.indexOf('version.json') !== -1) { e.respondWith(fetch(req, { cache: 'no-store' })); return; }
  if (req.mode === 'navigate' || isCore(req.url)) {
    e.respondWith(
      fetch(req, { cache: 'no-store' }).then(function (res) {
        if (res && res.status === 200 && res.type === 'basic') {
          var copy = res.clone();
          caches.open(CACHE).then(function (c) { c.put(req, copy); });
        }
        return res;
      }).catch(function () {
        return caches.match(req).then(function (hit) { return hit || caches.match('./index.html'); });
      })
    );
    return;
  }
  e.respondWith(caches.match(req).then(function (hit) {
    if (hit) return hit;
    return fetch(req).then(function (res) {
      if (res && res.status === 200 && res.type === 'basic') {
        var copy = res.clone();
        caches.open(CACHE).then(function (c) { c.put(req, copy); });
      }
      return res;
    });
  }));
});
