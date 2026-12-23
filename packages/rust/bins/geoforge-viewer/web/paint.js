// Painting a made world: a round brush on its globe or map that lays kinds of ground and
// raises, levels and smooths heights. Strokes show at once as a tint and can be undone; Apply
// sends them to the server, which keeps them as edits and generates the world again.
import { THREE, $, api, canvas, controls, drawn, esc, ndc, panel, q, redraw, state, tip, views } from '/core.js';
import { onGlobe, onMap } from '/body.js';

const TINTS = { raise: [255, 240, 210], lower: [90, 150, 255], level: [255, 225, 90], smooth: [190, 195, 205], erase: [255, 90, 110] };
const TOOLS = [['move', 'Move'], ['ground', 'Ground'], ['raise', 'Raise'], ['lower', 'Lower'], ['level', 'Level'], ['smooth', 'Smooth'], ['erase', 'Erase']];

// The painting of each world not applied yet, by address, so leaving a world and coming back
// loses nothing; `open` while the page is in paint mode.
const paintings = new Map();
// What each world can be painted with, by address, as the server says.
const offers = new Map();
let open = false;
let tool = 'ground';
let radius = 400;
let metres = 500;
const chosen = { kind: null, rate: {}, age: {} };
// The stroke being drawn, the tint and the brush's ring on the scene drawn now.
let going = null;
let tint = null;
let ring = null;
let ground = null;

const painting = (s) => {
  if (!paintings.has(s.address)) paintings.set(s.address, { strokes: [], undone: [] });
  return paintings.get(s.address);
};
export const isPainting = (s) => open && offers.has(s.address);
const brushes = (s) => offers.get(s.address);
export const underWay = (s) => !!s.job && s.job !== 'done' && !s.job.startsWith('failed');

// ---------------------------------------------------------------- geometry on the globe

const RAD = Math.PI / 180;
const vec = ([lat, lon]) => [Math.cos(lat * RAD) * Math.cos(lon * RAD), Math.cos(lat * RAD) * Math.sin(lon * RAD), Math.sin(lat * RAD)];
const place = (v) => { const n = Math.hypot(...v); return [Math.asin(v[2] / n) / RAD, Math.atan2(v[1], v[0]) / RAD]; };
const apart = (a, b) => { const u = vec(a), v = vec(b); return 2 * Math.asin(Math.min(1, Math.hypot(u[0] - v[0], u[1] - v[1], u[2] - v[2]) / 2)); };

// Fill a cap of `r` radians about `at` on a map as wide as `g`'s canvas: row by row, as wide
// as the cap is at that latitude, over the date line too.
function cap(g, at, r) {
  const { width: w, height: h } = g.canvas;
  const [lat, lon] = [at[0] * RAD, at[1] * RAD];
  const row = (a) => (0.5 - a / Math.PI) * h;
  for (let y = Math.max(0, Math.floor(row(lat + r))); y < Math.min(h, Math.ceil(row(lat - r))); y++) {
    const a = Math.PI * (0.5 - (y + 0.5) / h);
    const c = (Math.cos(r) - Math.sin(a) * Math.sin(lat)) / (Math.cos(a) * Math.cos(lat));
    if (c > 1) continue;
    const half = c <= -1 ? Math.PI : Math.acos(c);
    const from = (lon - half + Math.PI) / (2 * Math.PI) * w, wide = Math.max(1, half / Math.PI * w);
    for (const x of [from - w, from, from + w]) if (x < w && x + wide > 0) g.fillRect(x, y, wide, 1);
  }
}

// The points along a stroke, close enough that its caps read as one band.
function way(path, r) {
  const out = path.slice(0, 1);
  for (let k = 1; k < path.length; k++) {
    const n = Math.max(1, Math.ceil(apart(path[k - 1], path[k]) / (r / 5)));
    const [u, v] = [vec(path[k - 1]), vec(path[k])];
    for (let i = 1; i <= n; i++) out.push(place(u.map((x, j) => x * (1 - i / n) + v[j] * i / n)));
  }
  return out;
}

// ---------------------------------------------------------------- what is shown

const board = document.createElement('canvas');
board.width = 2048;
board.height = 1024;
const colour = (stroke) => (stroke.tool === 'ground' ? stroke.tint : TINTS[stroke.tool === 'raise' && stroke.metres < 0 ? 'lower' : stroke.tool]);

// Draw strokes from the `from`th on.
function lay(s, strokes) {
  const g = board.getContext('2d');
  for (const stroke of strokes) {
    const r = stroke.radius_km / brushes(s).radius_km;
    g.fillStyle = `rgb(${colour(stroke).join(',')})`;
    for (const p of way(stroke.path, r)) cap(g, p, r);
  }
  if (tint) { tint.needsUpdate = true; redraw(); }
}
function relay(s) {
  board.getContext('2d').clearRect(0, 0, board.width, board.height);
  lay(s, painting(s).strokes);
}

// Put the paint on what is drawn now (`surface`, the globe or map of scene `s`).
export function paintOver(s, surface) {
  ground = surface;
  ring = null;
  tint = null;
  if (!isPainting(s)) return;
  tint = new THREE.CanvasTexture(board);
  tint.colorSpace = THREE.SRGBColorSpace;
  const material = new THREE.MeshBasicMaterial({ map: tint, transparent: true, opacity: 0.6, depthWrite: false });
  const m = state.flat ? new THREE.Mesh(new THREE.PlaneGeometry(4, 2), material) : new THREE.Mesh(new THREE.SphereGeometry(1.004, 128, 64), material);
  m.name = 'paint';
  if (state.flat) { m.position.z = 0.008; drawn.scene.add(m); } else surface.add(m);
  ring = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0xffffff, transparent: true, opacity: 0.9, depthWrite: false }));
  ring.name = 'brush';
  ring.visible = false;
  (state.flat ? drawn.scene : surface).add(ring);
  relay(s);
}

// The brush's edge about `at`, or none.
function aimAt(s, at) {
  if (!ring) return;
  ring.visible = !!at && tool !== 'move';
  if (ring.visible) {
    const r = radius / brushes(s).radius_km;
    const [x, y, z] = vec(at);
    const up = Math.abs(z) > 0.9 ? [1, 0, 0] : [0, 0, 1];
    const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    const unit = (a) => { const n = Math.hypot(...a); return a.map((v) => v / n); };
    const e = unit(cross(up, [x, y, z])), n = cross([x, y, z], e);
    const edge = [...Array(65)].map((_, k) => place([x, y, z].map((v, i) => v * Math.cos(r) + (e[i] * Math.cos(k / 32 * Math.PI) + n[i] * Math.sin(k / 32 * Math.PI)) * Math.sin(r))));
    const points = [];
    for (let k = 1; k < edge.length; k++) {
      if (state.flat && Math.abs(edge[k][1] - edge[k - 1][1]) > 180) continue;
      for (const p of [edge[k - 1], edge[k]]) points.push(state.flat ? onMap(...p, 0.02) : onGlobe(...p, 1.006));
    }
    ring.geometry.dispose();
    ring.geometry = new THREE.BufferGeometry().setFromPoints(points);
  }
  redraw();
}

// ---------------------------------------------------------------- the brush

const here = () => state.scene?.level === 'body' && !state.sky && isPainting(state.scene) && !underWay(state.scene) ? state.scene : null;

function under(e) {
  const found = ground && ndc(e).intersectObject(ground, false)[0];
  if (!found) return null;
  if (state.flat) return [Math.max(-90, Math.min(90, found.point.y * 90)), Math.max(-180, Math.min(180, found.point.x * 90))];
  const p = ground.worldToLocal(found.point.clone());
  return [Math.asin(Math.max(-1, Math.min(1, p.y / p.length()))) / RAD, Math.atan2(-p.z, p.x) / RAD];
}

const kindOf = (s) => brushes(s).grounds.find((g) => g.kind === chosen.kind) || brushes(s).grounds[0];
const setting = (kind, what, slider) => chosen[what][kind] ?? slider.start;

function stroke(s, at) {
  const base = { radius_km: radius, path: [at] };
  if (tool === 'ground') {
    const g = kindOf(s);
    return { tool, kind: g.kind, rate_cm_yr: g.rate ? setting(g.kind, 'rate', g.rate) : 0, age_ma: g.age ? setting(g.kind, 'age', g.age) : g.age_ma, tint: g.colour, ...base };
  }
  if (tool === 'raise' || tool === 'lower') return { tool: 'raise', metres: tool === 'raise' ? metres : -metres, ...base };
  return { tool, ...base };
}

// These come before the page's own picking and turning, which never see a stroke. The right
// button, Shift, and the Move tool still turn the globe.
window.addEventListener('pointerdown', (e) => {
  const s = here();
  if (!s || e.target !== canvas || e.button !== 0 || e.shiftKey || tool === 'move' || going) return;
  const at = under(e);
  if (!at) return;
  e.stopPropagation();
  state.spin = false;
  going = { s, id: e.pointerId, stroke: stroke(s, at) };
  lay(s, [going.stroke]);
}, true);
window.addEventListener('pointermove', (e) => {
  const s = here();
  if (!s || (e.target !== canvas && !going)) { if (ring?.visible) aimAt(s, null); return; }
  const at = under(e);
  aimAt(s, at);
  if (!going || e.pointerId !== going.id) return;
  e.stopPropagation();
  const { path, radius_km } = going.stroke;
  // A point every quarter of the brush is as good as every pixel.
  if (at && apart(path.at(-1), at) > radius_km / brushes(s).radius_km / 4) {
    path.push(at);
    lay(s, [{ ...going.stroke, path: path.slice(-2) }]);
  }
}, true);
function end(e) {
  if (!going || e.pointerId !== going.id) return;
  e.stopPropagation();
  const { s, stroke: done } = going;
  going = null;
  const p = painting(s);
  p.strokes.push(done);
  p.undone = [];
  panel(s);
}
window.addEventListener('pointerup', end, true);
window.addEventListener('pointercancel', end, true);

function step(s, from, to) {
  const p = painting(s);
  if (!p[from].length) return;
  p[to].push(p[from].pop());
  relay(s);
  panel(s);
}
window.addEventListener('keydown', (e) => {
  const s = here();
  if (!s || e.target.closest?.('input, select, textarea') || !(e.ctrlKey || e.metaKey) || e.key.toLowerCase() !== 'z') return;
  e.preventDefault();
  if (e.shiftKey) step(s, 'undone', 'strokes'); else step(s, 'strokes', 'undone');
});
window.addEventListener('beforeunload', (e) => { if ([...paintings.values()].some((p) => p.strokes.length)) e.preventDefault(); });

// ---------------------------------------------------------------- the panel

// The paint mode's part of the side panel.
export function paintPanel(s) {
  const p = painting(s);
  const busy = underWay(s);
  const { grounds, heights } = brushes(s);
  const can = (t) => t === 'move' || t === 'erase' || (t === 'ground' ? grounds.length > 0 : heights);
  if (!can(tool)) tool = 'raise';
  const slider = (id, label, { low, high }, value, stepBy, unit) => `<label class="slider" for="${id}">${label}<input id="${id}" type="range" min="${low}" max="${high}" step="${stepBy}" value="${value}"><output>${value} ${unit}</output></label>`;
  let settings = '';
  if (tool === 'ground') {
    const g = kindOf(s);
    settings = `<select id="kind" aria-label="Kind of ground">${grounds.map((k) => `<option value="${esc(k.kind)}" ${k.kind === g.kind ? 'selected' : ''}>${esc(k.name)}</option>`).join('')}</select>` +
      `<div class="note"><i class="chip" style="background:rgb(${g.colour.join(',')})"></i>${esc(g.note)}.</div>` +
      (g.rate ? slider('rate', 'Squeezed', g.rate, setting(g.kind, 'rate', g.rate), 0.5, 'cm/yr') : '') +
      (g.age ? slider('age', 'Age', g.age, setting(g.kind, 'age', g.age), 50, 'Myr') : '');
  } else if (tool === 'raise' || tool === 'lower') settings = slider('metres', 'By', { low: 100, high: 3000 }, metres, 100, 'm');
  else if (tool === 'level') settings = '<div class="note">Brings the ground to the height where the stroke begins.</div>';
  else if (tool === 'erase') settings = '<div class="note">Takes paint off, back to what the world made. Yellow shows where it is painted.</div>';
  else if (tool === 'move') settings = '<div class="note">Drag to turn the globe. With any other tool, hold Shift or use the right button.</div>';
  return `<div id="paint"><h3>Paint</h3>` +
    `<div class="row" id="tools">${TOOLS.filter(([t]) => can(t)).map(([t, label]) => `<button data-tool="${t}" class="${t === tool ? 'on' : ''}" ${busy ? 'disabled' : ''}>${label}</button>`).join('')}</div>` +
    settings + (tool === 'move' ? '' : slider('radius', 'Brush', { low: 50, high: 2000 }, radius, 50, 'km')) +
    `<div class="row"><button id="undo" ${p.strokes.length && !busy ? '' : 'disabled'}>Undo</button><button id="redo" ${p.undone.length && !busy ? '' : 'disabled'}>Redo</button>` +
    `<button id="discard" ${p.strokes.length && !busy ? '' : 'disabled'}>Discard</button><button id="apply" class="on" ${p.strokes.length && !busy ? '' : 'disabled'}>Apply</button></div>` +
    `<div class="row"><button id="unpaint" ${busy ? 'disabled' : ''}>Remove all paint</button><button id="unpainting">Close</button></div>` +
    `<div class="note">${busy ? 'The heights come first, then climate, rivers and biomes.' : p.strokes.length ? `${p.strokes.length} stroke${p.strokes.length === 1 ? '' : 's'} not applied yet.` : ''}</div></div>`;
}

// What the panel's buttons do; `redrawn` draws the body and its panel again and `follow`
// watches it being generated.
export function paintButtons(s, redrawn, follow) {
  if (!$('paint')) return;
  const p = painting(s);
  for (const b of $('tools').querySelectorAll('button')) b.onclick = () => { tool = b.dataset.tool; overlay(s); redrawn(); };
  if ($('kind')) $('kind').onchange = (e) => { chosen.kind = e.target.value; panel(s); };
  const slide = (id, set) => {
    const el = $(id);
    if (el) el.oninput = () => { set(+el.value); el.nextElementSibling.textContent = `${el.value} ${el.nextElementSibling.textContent.split(' ').at(-1)}`; };
  };
  slide('radius', (v) => { radius = v; });
  slide('metres', (v) => { metres = v; });
  slide('rate', (v) => { chosen.rate[kindOf(s).kind] = v; });
  slide('age', (v) => { chosen.age[kindOf(s).kind] = v; });
  $('undo').onclick = () => step(s, 'strokes', 'undone');
  $('redo').onclick = () => step(s, 'undone', 'strokes');
  $('discard').onclick = () => { p.undone = p.strokes.reverse(); p.strokes = []; relay(s); panel(s); };
  $('unpainting').onclick = () => close(s, redrawn);
  const send = async (path, strokes) => {
    try {
      await api(`/api/${path}?at=${q(s.address)}`, 'POST', strokes);
      paintings.delete(s.address);
      // The rough heights are the first map to follow the paint.
      if (state.layer === 'appearance' || state.layer === 'elevation') state.layer = 'rough_elevation';
      follow();
    } catch (e) { tip(e.message); }
  };
  $('apply').onclick = () => send('paint', p.strokes.map(({ tint: _, ...stroke }) => stroke));
  // Asked twice: it cannot be undone.
  $('unpaint').onclick = (e) => { if (e.target.dataset.sure) send('unpaint'); else { e.target.dataset.sure = 1; e.target.textContent = 'Remove it all? Press again'; } };
}

// Erasing shows where the world is painted.
let shown = false;
function overlay(s) {
  const want = open && tool === 'erase';
  if (want && !state.overlays.has('painted')) { state.overlays.add('painted'); shown = true; }
  if (!want && shown) { state.overlays.delete('painted'); shown = false; }
}

export async function begin(s, redrawn) {
  let offer;
  try { offer = await api(`/api/brushes?at=${q(s.address)}`); } catch (e) { tip(e.message); return; }
  if (!offer.heights) { tip('Generate this world to paint it.'); return; }
  offers.set(s.address, offer);
  open = true;
  state.spin = false;
  s.here = null;
  redrawn();
}

export function close(s, redrawn) {
  open = false;
  going = null;
  overlay(s);
  redrawn();
}
