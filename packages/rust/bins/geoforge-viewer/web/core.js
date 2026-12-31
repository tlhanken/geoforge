// The page's core: the renderer and camera, the scene being drawn, navigation by address, the
// side panel, picking, labels and the frame loop. Each level's drawing registers itself in
// `views` (levels.js, body.js, sky.js, weather.js); everything shown is worked out by the server.
import * as THREE from '/three.js';

export { THREE };
export const canvas = document.getElementById('view');
export const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
renderer.outputColorSpace = THREE.SRGBColorSpace;
export const camera = new THREE.PerspectiveCamera(55, 1, 0.001, 1e6);
export const controls = new THREE.OrbitControls(camera, canvas);
controls.enableDamping = true;

// What is drawn now: the three.js scene, what can be picked ({ object, go, label } or
// { object, pick(i), label(i) }), labels ({ position, text, dim }), the mesh that turns, and
// what to do each frame (`tick(dt)`, returning whether anything moved).
export const drawn = { scene: new THREE.Scene(), pickables: [], labels: [], spinning: null, tick: null };
// `aside` is the view shown of a body besides its maps: its 'sky' or its 'weather'.
export const state = { address: null, stars: false, aside: null, when: null, scene: null, layer: 'appearance', flat: false, start: null, spin: true, turn: null, overlays: new Set() };
// Each level's drawing: { draw(scene, reframe), panel(scene) }.
export const views = {};

export const $ = (id) => document.getElementById(id);
export const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]);
export const rgb = (c) => new THREE.Color(c[0] / 255, c[1] / 255, c[2] / 255);
export const q = encodeURIComponent;

export async function api(path, method = 'GET', body = undefined) {
  const r = await fetch(path, { method, body: body && JSON.stringify(body) });
  const j = await r.json();
  if (!r.ok) throw new Error(j.error || r.statusText);
  return j;
}

export function tip(t) { $('tip').textContent = t; }

// ---------------------------------------------------------------- drawing on demand

// A frame is drawn only when something changed: the camera, the scene, a texture arriving,
// or something that moves on its own.
let dirty = true;
let frames = 0;
export function redraw() { dirty = true; }
controls.addEventListener('change', redraw);

// The width the side panel takes from the view: its own on a wide screen, none on a narrow one
// (where it sits below).
export const side = () => (window.innerWidth > 640 ? Math.min(384, window.innerWidth * 0.4) : 0);

function resize() {
  const w = window.innerWidth, h = window.innerHeight;
  renderer.setSize(w, h, false);
  camera.aspect = w / h;
  // Centre what is drawn in the room the panel leaves: left of it on a wide screen, above it
  // on a narrow one.
  camera.setViewOffset(w, h, side() / 2, w > 640 ? 0 : 0.11 * h, w, h);
  redraw();
}
window.addEventListener('resize', resize);

// Textures every scene shares, never freed.
const shared = new Set();
function keep(t) { shared.add(t); return t; }

function spot(paint) {
  const c = document.createElement('canvas');
  c.width = c.height = 64;
  paint(c.getContext('2d'));
  return keep(new THREE.CanvasTexture(c));
}
export const DOT = spot((g) => {
  const grad = g.createRadialGradient(32, 32, 0, 32, 32, 32);
  grad.addColorStop(0, 'rgba(255,255,255,1)');
  grad.addColorStop(0.25, 'rgba(255,255,255,0.8)');
  grad.addColorStop(1, 'rgba(255,255,255,0)');
  g.fillStyle = grad;
  g.fillRect(0, 0, 64, 64);
});
// A crisp disc with a dark rim, to pin what lies at a place.
export const PIN = spot((g) => {
  g.beginPath();
  g.arc(32, 32, 27, 0, 2 * Math.PI);
  g.fillStyle = 'rgba(255,255,255,1)';
  g.fill();
  g.strokeStyle = 'rgba(20,20,30,0.9)';
  g.lineWidth = 7;
  g.stroke();
});
// How big a city is pinned, by area for its people.
export const citySize = (people) => Math.max(0.006, Math.min(0.028, 0.0042 * Math.sqrt(people / 1e4)));
// A thin ring, to circle the stars whose systems hold a world with open water.
export const RING = spot((g) => {
  g.strokeStyle = 'rgba(255,255,255,1)';
  g.lineWidth = 4;
  g.beginPath();
  g.arc(32, 32, 26, 0, 2 * Math.PI);
  g.stroke();
});
// A diamond outline, to mark fictional materials.
export const DIAMOND = spot((g) => {
  g.strokeStyle = 'rgba(255,255,255,1)';
  g.lineWidth = 4;
  g.beginPath();
  g.moveTo(32, 4); g.lineTo(60, 32); g.lineTo(32, 60); g.lineTo(4, 32); g.closePath();
  g.stroke();
});

// Free what a scene holds on the graphics card: its geometries, materials and textures.
function dispose(root) {
  root.traverse((o) => {
    if (o.geometry) o.geometry.dispose();
    for (const m of [].concat(o.material || [])) {
      for (const k of ['map', 'alphaMap']) if (m[k] && !shared.has(m[k])) m[k].dispose();
      if (m.uniforms) for (const u of Object.values(m.uniforms)) if (u.value && u.value.isTexture && !shared.has(u.value)) u.value.dispose();
      m.dispose();
    }
  });
}

// Start a new scene about `far` across, freeing the last.
export function fresh(far, background = 0x05070d) {
  dispose(drawn.scene);
  drawn.scene = new THREE.Scene();
  drawn.scene.background = new THREE.Color(background);
  drawn.pickables = [];
  drawn.labels = [];
  drawn.spinning = null;
  drawn.tick = null;
  drawn.threshold = null;
  camera.near = far / 1e5;
  camera.far = far * 20;
  camera.fov = 55;
  camera.updateProjectionMatrix();
  controls.enabled = true;
  controls.enableZoom = true;
  controls.enableRotate = true;
  controls.enablePan = true;
  controls.rotateSpeed = 1;
  controls.minDistance = 0;
  controls.maxDistance = Infinity;
  redraw();
  return drawn.scene;
}

export function aim(radius, from = [0.55, 0.5, 0.8]) {
  // Further off on a narrow screen, so what is framed fits across it too.
  const d = new THREE.Vector3(...from).normalize().multiplyScalar(radius * 2.2 * Math.max(1, 0.9 / camera.aspect));
  camera.position.copy(d);
  controls.target.set(0, 0, 0);
  controls.update();
  redraw();
}

// What is being fetched: scenes and maps, shown while any is under way.
const pending = { scenes: 0, maps: 0 };
function busy(kind, d) {
  pending[kind] += d;
  const el = $('busy');
  el.textContent = pending.scenes ? 'working…' : 'loading map…';
  el.style.display = pending.scenes || pending.maps ? 'block' : 'none';
}

// A texture from the server, drawn once it arrives.
export function texture(url) {
  busy('maps', 1);
  const done = () => { busy('maps', -1); redraw(); };
  const t = new THREE.TextureLoader().load(url, done, undefined, () => { done(); tip(`could not load ${decodeURIComponent(url)}`); });
  t.colorSpace = THREE.SRGBColorSpace;
  return t;
}

export function points(positions, colours, size, opts = {}) {
  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geo.setAttribute('color', new THREE.Float32BufferAttribute(colours, 3));
  const mat = new THREE.PointsMaterial({ size, vertexColors: true, map: DOT, transparent: true, depthWrite: false, blending: THREE.AdditiveBlending, sizeAttenuation: opts.attenuate ?? true, opacity: opts.opacity ?? 1 });
  const p = new THREE.Points(geo, mat);
  drawn.scene.add(p);
  return p;
}

// A sprite fixed in size on the screen (or growing with nearness), in `colour`.
export function sprite(map, colour, size, at, opts = {}) {
  const m = new THREE.Sprite(new THREE.SpriteMaterial({ map, color: rgb(colour), depthWrite: false, transparent: true, sizeAttenuation: opts.attenuate ?? false, opacity: opts.opacity ?? 1, blending: opts.blending ?? THREE.NormalBlending }));
  m.position.copy(at);
  m.scale.setScalar(size);
  (opts.parent || drawn.scene).add(m);
  return m;
}

// Pins drawn as one, each `{ at, colour, size }` with its size a sprite's; so thousands are as
// quick as one. `label(i)` names one under the pointer and `pick(i)` is what a click on it does.
export function dots(list, { parent = drawn.scene, label = null, pick = () => {} } = {}) {
  const geo = new THREE.BufferGeometry().setFromPoints(list.map((d) => d.at));
  geo.setAttribute('color', new THREE.Float32BufferAttribute(list.flatMap((d) => rgb(d.colour).convertSRGBToLinear().toArray()), 3));
  geo.setAttribute('wide', new THREE.Float32BufferAttribute(list.map((d) => d.size), 1));
  const mat = new THREE.PointsMaterial({ size: tall(), sizeAttenuation: false, vertexColors: true, map: PIN, transparent: true, depthWrite: false });
  mat.onBeforeCompile = (shader) => { shader.vertexShader = shader.vertexShader.replace('uniform float size;', 'uniform float size;\nattribute float wide;').replace('gl_PointSize = size;', 'gl_PointSize = size * wide;'); };
  const p = new THREE.Points(geo, mat);
  p.name = 'pins';
  parent.add(p);
  if (label) drawn.pickables.push({ object: p, pins: list, pick, label });
  return p;
}
// How many pixels a pin of size 1 is tall: more from near by, so they neither crowd a whole world
// nor are lost on a country.
const tall = () => {
  const off = Math.max(0.05, camera.position.length() - (state.flat ? 0 : 1));
  return window.innerHeight / (2 * Math.tan(camera.fov * Math.PI / 360)) * Math.max(1, Math.min(2.2, Math.sqrt(1.2 / off)));
};

export function marker(position, colour, size, text, goTo, opts = {}) {
  const m = sprite(DOT, colour, size, position, { attenuate: true, blending: THREE.AdditiveBlending });
  if (goTo) drawn.pickables.push({ object: m, go: goTo, label: text });
  if (text) drawn.labels.push({ position: position.clone(), text, dim: opts.dim });
  return m;
}

export function circle(r, n) {
  const g = new THREE.BufferGeometry();
  const pts = [];
  for (let k = 0; k < n; k++) { const a = (k / n) * Math.PI * 2; pts.push(r * Math.cos(a), 0, r * Math.sin(a)); }
  g.setAttribute('position', new THREE.Float32BufferAttribute(pts, 3));
  return g;
}

// ---------------------------------------------------------------- navigation

// The link for a scene: its address, and the stars round it, its sky from a place or its
// weather and their date, or the map shown of a body.
const latLon = (p) => `${p.lat.toFixed(2)},${p.lon.toFixed(2)}`;
function link(address, opts) {
  let h = `#at=${q(address)}`;
  if (opts.stars) h += '&stars=1';
  if (opts.sky) h += `&sky=${latLon(opts.sky)}`;
  else if (opts.weather) h += `&weather=${Number.isFinite(opts.weather.lat) ? latLon(opts.weather) : 1}${state.flat ? '&flat=1' : ''}`;
  if (opts.sky || opts.weather) h += `${state.when.on === '0' ? '' : `&on=${q(state.when.on)}`}${state.when.own ? '' : '&days=earth'}`;
  else if (state.scene?.level === 'body' && state.address === address && (state.layer !== 'appearance' || state.flat)) h += `&map=${q(state.layer)}${state.flat ? '&flat=1' : ''}`;
  return h;
}

// Keep the link in step with the map, place and date shown, without a step in the history.
export function relink() {
  const place = state.aside && (state.scene.place || {});
  history.replaceState(null, '', link(state.address, { stars: state.stars, ...(place ? { [state.aside]: place } : {}) }));
}

export async function go(address, opts = {}) {
  busy('scenes', 1);
  try {
    const s = await api(`/api/scene?at=${q(address)}${opts.stars ? '&stars=1' : ''}`);
    const aside = opts.sky ? 'sky' : opts.weather ? 'weather' : null;
    if (aside) s.level = aside;
    s.place = opts.sky || opts.weather || null;
    const changed = address !== state.address || !!opts.stars !== state.stars;
    state.address = address;
    state.stars = !!opts.stars;
    state.aside = aside;
    state.scene = s;
    if (!opts.keepLayer && changed && !aside) { state.layer = 'appearance'; state.flat = false; state.spin = true; }
    if (changed) state.turn = null;
    const hash = link(address, opts);
    if (location.hash !== hash) history.pushState(null, '', hash);
    draw(s, !opts.keepView);
    crumbs();
  } catch (e) {
    tip(`${e.message}`);
  } finally {
    busy('scenes', -1);
  }
}

window.addEventListener('popstate', () => fromHash());
export function fromHash() {
  const p = new URLSearchParams(location.hash.slice(1));
  const at = p.get('at');
  const place = (name) => { const n = p.get(name)?.split(',').map(Number); return n?.length === 2 && n.every(Number.isFinite) ? { lat: n[0], lon: n[1] } : null; };
  if (p.get('map')) { state.layer = p.get('map'); state.flat = p.has('flat'); }
  if (p.has('weather')) state.flat = p.has('flat');
  if (place('sky') || p.has('weather')) Object.assign(state.when, { on: p.get('on') || '0', own: p.get('days') !== 'earth' });
  if (at) go(at, { stars: p.has('stars'), keepLayer: p.has('map'), sky: place('sky'), weather: p.has('weather') ? place('weather') || {} : null });
  else go(state.start.home);
}

function crumbs() {
  const out = (state.scene.crumbs || []).map((c) => ({ a: c.address, label: c.name, stars: c.stars }));
  if (state.aside) out.push({ a: state.address, label: state.aside === 'sky' ? 'Sky' : 'Weather', stars: false });
  $('crumbs').innerHTML = out.map((c, k) => {
    const here = k === out.length - 1 || (c.a === state.address && c.stars === state.stars && !state.aside);
    return `${k ? '<span>›</span>' : ''}<a href="#" data-a="${esc(c.a)}" data-s="${c.stars ? 1 : ''}" class="${here ? 'here' : ''}" title="${esc(c.a)}">${esc(c.label)}</a>`;
  }).join('');
  for (const el of $('crumbs').querySelectorAll('a')) el.onclick = (ev) => { ev.preventDefault(); go(el.dataset.a, { stars: !!el.dataset.s }); };
  $('crumbs').scrollLeft = $('crumbs').scrollWidth;
}

// Up a level: from a sky or the weather to its body, a body to its system, a system to the stars round it,
// the stars to their galaxy, a galaxy to the universe.
export function up() {
  const c = state.scene?.crumbs || [];
  if (state.aside) return go(state.address);
  const k = c.findIndex((x) => x.address === state.address && x.stars === state.stars);
  if (k > 0) go(c[k - 1].address, { stars: c[k - 1].stars });
}

let shown = null;
export function draw(s, reframe) {
  if (shown && shown !== s.level) views[shown].leave?.();
  shown = s.level;
  views[s.level].draw(s, reframe);
  panel(s);
}

export function panel(s) {
  if (s === state.scene) views[s.level].panel(s);
}

// Keys: Escape goes up a level; each view may take others (`key(event, scene)`).
window.addEventListener('keydown', (e) => {
  if (e.target.closest?.('input, select, textarea') || e.ctrlKey || e.metaKey || e.altKey || !state.scene) return;
  if (views[state.scene.level]?.key?.(e, state.scene)) e.preventDefault();
  else if (e.key === 'Escape') { e.preventDefault(); up(); }
});

// ---------------------------------------------------------------- picking, labels and the loop

const ray = new THREE.Raycaster();
const pointer = new THREE.Vector2();
let downAt = null;
canvas.addEventListener('pointerdown', (e) => { downAt = [e.clientX, e.clientY, e.timeStamp]; state.spin = false; $('spin')?.classList.remove('on'); });
canvas.addEventListener('pointerup', (e) => {
  // A click, though the hand slips: the quicker, the further it may.
  if (!downAt || Math.hypot(e.clientX - downAt[0], e.clientY - downAt[1]) > (e.timeStamp - downAt[2] < 400 ? 16 : 6)) return;
  const h = hit(e);
  if (h) h.go();
});
// The pointer is looked under once a frame at most.
let hovering = null;
canvas.addEventListener('pointermove', (e) => {
  if (!hovering) requestAnimationFrame(() => { const h = hit(hovering); tip(h ? h.label : ''); canvas.style.cursor = h ? 'pointer' : ''; hovering = null; });
  hovering = e;
});

export function ndc(e) {
  pointer.set((e.clientX / window.innerWidth) * 2 - 1, -(e.clientY / window.innerHeight) * 2 + 1);
  ray.setFromCamera(pointer, camera);
  return ray;
}

// The pin of `p` nearest to the pointer, if it lies on it.
const spotted = new THREE.Vector3();
function nearestPin(p, e) {
  let found = null, near = Infinity;
  p.pins.forEach((d, index) => {
    p.object.localToWorld(spotted.copy(d.at));
    // As near as the ground it stands on, or that would hide it.
    const distance = spotted.distanceTo(camera.position) - 0.03;
    spotted.project(camera);
    const off = Math.hypot((spotted.x + 1) / 2 * window.innerWidth - e.clientX, (1 - spotted.y) / 2 * window.innerHeight - e.clientY);
    if (off < near && off <= Math.max(5, d.size * tall() / 2)) { near = off; found = { index, distance }; }
  });
  return found;
}

function hit(e) {
  ndc(e);
  ray.params.Points.threshold = drawn.threshold ?? camera.position.distanceTo(controls.target) * 0.012;
  let best = null;
  for (const p of drawn.pickables) {
    const found = p.pins ? nearestPin(p, e) : ray.intersectObject(p.object, false)[0];
    if (!found || (best && found.distance >= best.distance)) continue;
    if (p.pick) best = { distance: found.distance, go: () => p.pick(found.index, found), label: p.label(found.index, found) };
    else best = { distance: found.distance, go: p.go, label: p.label };
  }
  return best;
}

// Labels are kept as elements and moved, not rebuilt.
const pool = [];
const v = new THREE.Vector3();
function placeLabels() {
  const w = window.innerWidth, h = window.innerHeight;
  let n = 0;
  // Where names are written already, the greatest first.
  const written = [];
  for (const l of drawn.labels) {
    v.copy(l.position);
    const across = l.across && nameSize(l, v);
    if (across === 0) continue;
    v.project(camera);
    if (v.z > 1 || v.x < -1.1 || v.x > 1.1 || v.y < -1.1 || v.y > 1.1) continue;
    let el = pool[n];
    if (!el) { el = pool[n] = document.createElement('div'); $('labels').appendChild(el); }
    if (el.textContent !== l.text) el.textContent = l.text;
    const cls = l.cls || (l.dim ? 'dim' : '');
    if (l.across) {
      const font = Math.max(11, Math.min(20, Math.round(8 + across / 24)));
      const [x, y, half] = [((v.x + 1) / 2) * w, ((1 - v.y) / 2) * h, l.text.length * font * 0.29 + 4];
      if (written.some((o) => Math.abs(o.x - x) < o.half + half && Math.abs(o.y - y) < (o.font + font) * 0.65)) continue;
      written.push({ x, y, half, font });
      el.style.fontSize = `${font}px`;
      if (el.textContent !== l.text) el.textContent = l.text;
      if (el.className !== cls) el.className = cls;
      el.style.transform = `translate(${x}px, ${y}px) translate(-50%, -50%)`;
      el.hidden = false;
      n++;
      continue;
    }
    el.style.fontSize = '';
    if (el.className !== cls) el.className = cls;
    el.style.transform = `translate(${((v.x + 1) / 2) * w + 8}px, ${((1 - v.y) / 2) * h}px) translateY(-50%)`;
    el.hidden = false;
    n++;
  }
  for (let k = n; k < pool.length; k++) if (!pool[k].hidden) { pool[k].hidden = true; pool[k].textContent = ''; }
}

// How many pixels across the ground named by `l` is, its place `at` moved to where that is now;
// 0 where its name is not written: too small from here, or on the far side of the globe.
const middle = new THREE.Vector3(), way = new THREE.Vector3();
function nameSize(l, at) {
  if (l.on) {
    at.applyMatrix4(l.on.matrixWorld);
    middle.setFromMatrixPosition(l.on.matrixWorld);
    way.copy(camera.position).sub(at);
    // Past the globe's edge, or so near it that it is seen slantwise.
    if (way.normalize().dot(at.clone().sub(middle).normalize()) < 0.25) return 0;
  }
  const across = l.across * window.innerHeight / (2 * camera.position.distanceTo(at) * Math.tan(camera.fov * Math.PI / 360));
  return across >= l.least ? across : 0;
}

let last = performance.now();
function loop(now) {
  const dt = Math.min(0.1, (now - last) / 1000);
  last = now;
  if (controls.update()) dirty = true;
  if (drawn.spinning && state.spin && !state.flat) { drawn.spinning.rotation.y += 0.05 * dt; state.turn = drawn.spinning.rotation.y; dirty = true; }
  if (drawn.tick && drawn.tick(dt)) dirty = true;
  if (dirty) {
    dirty = false;
    for (const p of drawn.pickables) if (p.pins) p.object.material.size = tall();
    renderer.render(drawn.scene, camera);
    placeLabels();
    frames++;
  }
  requestAnimationFrame(loop);
}

// What is drawn, for the page's tests and the browser's console.
window.geoforge = { get scene() { return drawn.scene; }, state, renderer, camera, get frames() { return frames; } };

export function run() {
  resize();
  requestAnimationFrame(loop);
}
