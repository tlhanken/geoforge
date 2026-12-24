// Plates and which way they go, as the server says for a world with the strokes not applied
// yet: each plate's arrow, from its middle to where it goes, drawn on the globe or the map.
import { THREE, api, camera, drawn, q, redraw, state, tip } from '/core.js';
import { onGlobe, onMap } from '/body.js';

const RAD = Math.PI / 180;
export const vec = ([lat, lon]) => [Math.cos(lat * RAD) * Math.cos(lon * RAD), Math.cos(lat * RAD) * Math.sin(lon * RAD), Math.sin(lat * RAD)];
export const place = (v) => { const n = Math.hypot(...v); return [Math.asin(v[2] / n) / RAD, Math.atan2(v[1], v[0]) / RAD]; };
export const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const apart = (a, b) => { const u = vec(a), v = vec(b); return 2 * Math.asin(Math.min(1, Math.hypot(u[0] - v[0], u[1] - v[1], u[2] - v[2]) / 2)); };

// What the server said last of each world's plates, by address.
const told = new Map();
export const plates = (s) => told.get(s.address);

// Ask which way the plates go under `strokes`; only the last answer asked for counts.
let asked = 0;
export async function ask(s, strokes) {
  const mine = ++asked;
  try {
    const answer = await api(`/api/plates?at=${q(s.address)}`, 'POST', { strokes });
    if (mine === asked) told.set(s.address, answer);
    return mine === asked;
  } catch (e) { tip(e.message); return false; }
}

// ---------------------------------------------------------------- the arrows

// Half the width of an arrow's shaft and head, and its head's length, radians.
const [SHAFT, HEAD, LONG] = [0.011, 0.038, 0.085];
const RIM = 0.007;
let group = null;

// Triangles of an arrow from `from` to `to`, `more` wider all round, `up` above the ground.
function outline(from, to, more, up) {
  const at = (p) => (state.flat ? onMap(...place(p), up) : onGlobe(...place(p), 1 + up));
  const far = apart(from, to);
  const a = vec(from), side = cross(a, vec(to)), n = Math.hypot(...side);
  const points = [];
  const face = (...corners) => {
    const lons = corners.map((p) => place(p)[1]);
    // On the map none stretches over the date line.
    if (!state.flat || Math.max(...lons) - Math.min(...lons) < 180) points.push(...corners.map(at));
  };
  const dot = (r) => {
    const e = cross(Math.abs(a[2]) > 0.9 ? [1, 0, 0] : [0, 0, 1], a), m = Math.hypot(...e), u = e.map((x) => x / m), v = cross(a, u);
    const rim = (k) => a.map((x, i) => x + r * (u[i] * Math.cos(k * Math.PI / 8) + v[i] * Math.sin(k * Math.PI / 8)));
    for (let k = 0; k < 16; k++) face(a, rim(k), rim(k + 1));
  };
  dot(2 * SHAFT + more);
  if (n < 1e-6) return points;
  const left = side.map((x) => x / n), ahead = cross(left, a);
  const along = (d, w) => a.map((x, i) => x * Math.cos(d) + ahead[i] * Math.sin(d) + left[i] * w);
  const long = Math.min(LONG, far * 0.8), neck = far - long;
  const steps = Math.max(1, Math.ceil(neck / 0.05));
  for (let k = 0; k < steps; k++) {
    const [d, e, w] = [neck * k / steps, neck * (k + 1) / steps, SHAFT + more];
    face(along(d, -w), along(e, -w), along(e, w));
    face(along(d, -w), along(e, w), along(d, w));
  }
  const wide = HEAD * long / LONG;
  face(along(neck - more, -wide - 1.6 * more), along(far + 2 * more, 0), along(neck - more, wide + 1.6 * more));
  return points;
}

// Draw the arrows of world `s` on `surface`, the one `held` as it is being dragged.
export function drawArrows(s, surface, held = null) {
  if (group) { group.removeFromParent(); group.traverse((o) => { o.geometry?.dispose(); o.material?.dispose(); }); }
  group = null;
  if (!surface || !plates(s)) return;
  group = new THREE.Group();
  group.name = 'arrows';
  const layers = [[RIM, 0x10141c, 0.012], [0, 0xffffff, 0.014]];
  for (const arrow of plates(s).plates) {
    const { from, to } = held?.plate === arrow.plate ? held : arrow;
    layers.forEach(([more, color, up], k) => {
      const material = new THREE.MeshBasicMaterial({ color: k && held?.plate === arrow.plate ? 0xffe15a : color, side: THREE.DoubleSide, depthWrite: false, transparent: true });
      const m = new THREE.Mesh(new THREE.BufferGeometry().setFromPoints(outline(from, to, more, up)), material);
      m.renderOrder = 2 + k;
      group.add(m);
    });
  }
  (state.flat ? drawn.scene : surface).add(group);
  redraw();
}

// How far from the pointer the place `p` is seen, pixels; not at all from behind the globe.
export function seen(p, e, surface) {
  const v = state.flat ? onMap(...p) : surface.localToWorld(onGlobe(...p));
  if (!state.flat && v.dot(camera.position.clone().sub(v)) <= 0) return Infinity;
  v.project(camera);
  return Math.hypot((v.x + 1) / 2 * window.innerWidth - e.clientX, (1 - v.y) / 2 * window.innerHeight - e.clientY);
}

// The plate whose arrow lies under the pointer, within a few pixels.
export function arrowAt(s, e, surface) {
  if (!surface || !plates(s)) return null;
  let best = null, near = 14;
  for (const arrow of plates(s).plates) {
    const [a, b] = [vec(arrow.from), vec(arrow.to)];
    for (let k = 0; k <= 8; k++) {
      const d = seen(place(a.map((x, i) => x * (1 - k / 8) + b[i] * k / 8)), e, surface);
      if (d < near) [best, near] = [arrow, d];
    }
  }
  return best;
}
