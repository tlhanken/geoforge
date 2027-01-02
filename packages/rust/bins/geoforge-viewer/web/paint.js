// Painting a made world: a round brush on its globe or map that lays kinds of ground and
// changes any map of one number a place, gives ground to plates and drives them by their
// arrows, gives land to peoples and changes them, sets towns, homelands and other places down
// (pins.js), and draws kinds, regions, winds, rivers and roads (marks.js).
// Strokes show at once as a tint and can be undone; Apply
// sends them to the server, which keeps them as edits and generates the world again.
import { THREE, $, api, canvas, controls, drawn, esc, ndc, panel, q, redraw, state, tip, views } from '/core.js';
import { animalMap, isAnimals, picked } from '/animals.js';
import { pickButton, wirePicker } from '/picker.js';
import { mapUrl, onGlobe, onMap, RAD } from '/geo.js';
import { canMark, isLine, isMark, markButtons, markMap, markPanel, markStroke, number, onto, pick, picks, reset, select, suggested, text } from '/marks.js';
import { drawPins, homelands, isPinned, letGo, livings, namers, pinButtons, pinPanel, press, release } from '/pins.js';
import { apart, arrowAt, ask, cross, drawArrows, place, plates, vec } from '/plates.js';

const TINTS = { raise: [255, 240, 210], lower: [90, 150, 255], set: [150, 235, 160], level: [255, 225, 90], smooth: [190, 195, 205], erase: [255, 90, 110] };
// The tools, by what they are for.
const TOOLS = [
  ['', [['move', 'Move'], ['erase', 'Erase']]],
  ['Any map', [['raise', 'Raise'], ['lower', 'Lower'], ['set', 'Set'], ['level', 'Level'], ['smooth', 'Smooth'], ['kind', 'Kinds'], ['region', 'Regions']]],
  ['Land and sea', [['ground', 'Ground'], ['plate', 'Plates'], ['river', 'Rivers'], ['comb', 'Winds and currents'], ['animal', 'Animals']]],
  ['People', [['people', 'Peoples'], ['homeland', 'Homelands'], ['town', 'Towns'], ['road', 'Roads'], ['place', 'Places']]],
];
// Those that change a map of one number a place, and the heights, the one they start on.
const NUMBERS = ['raise', 'lower', 'set', 'level', 'smooth'];
const HEIGHTS = 'rough_elevation';
const NEW_PEOPLE = [255, 120, 220];

// The painting of each world not applied yet, by address, so leaving a world and coming back
// loses nothing; `open` while the page is in paint mode.
const paintings = new Map();
// What each world can be painted with, by address, as the server says.
const offers = new Map();
let open = false;
let tool = 'ground';
let radius = 400;
let shade = HEIGHTS;
const amounts = { by: {}, to: {} };
const chosen = { kind: null, rate: {}, age: {} };
// Whether the next stroke makes a plate or a people, or changes one, and what that is like.
let making = false;
let changing = false;
// The animal let live or taken away, and which of the two.
const beast = { id: null, here: true };
const folk = { name: '', namer: '', living: '', way: '', technology: '', family: false };
// The map shown before a tool brought its own, and the pictures of maps of regions, by map.
let before = null;
const owners = {};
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

// The way from `u` to `v`, `share` of it.
function slerp(u, v, share) {
  const a = 2 * Math.asin(Math.min(1, Math.hypot(...u.map((x, i) => x - v[i])) / 2));
  return u.map((x, i) => (x * Math.sin((1 - share) * a) + v[i] * Math.sin(share * a)) / Math.sin(a));
}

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

const sheet = () => Object.assign(document.createElement('canvas'), { width: 2048, height: 1024 });
const board = sheet();
// The ground given to regions alone, by map, in their colours, to tell whose it is.
const hands = {};
const REGIONS = { plate: 'plates', culture: 'cultures' };
const handed = (stroke) => (stroke.tool === 'region' ? stroke.map : REGIONS[stroke.tool]);
const colour = (stroke) => stroke.tint || TINTS[stroke.tool === 'raise' && stroke.by < 0 ? 'lower' : stroke.tool];

// Draw strokes from the `from`th on.
function lay(s, strokes) {
  const pen = (c) => c.getContext('2d', { willReadFrequently: true });
  // What changes no ground leaves none.
  for (const stroke of strokes.filter(colour)) {
    const r = stroke.radius_km / brushes(s).radius_km;
    const map = handed(stroke);
    if (map) hands[map] ??= sheet();
    const pens = [board, ...Object.keys(hands).filter((k) => map === k || stroke.tool === 'erase').map((k) => hands[k])].map(pen);
    pens.forEach((g, k) => { g.fillStyle = `rgb(${colour(stroke).join(',')})`; g.globalCompositeOperation = k && stroke.tool === 'erase' ? 'destination-out' : 'source-over'; });
    for (const p of way(stroke.path, r)) for (const g of pens) cap(g, p, r);
  }
  if (tint) { tint.needsUpdate = true; redraw(); }
}
function relay(s) {
  for (const c of [board, ...Object.values(hands)]) c.getContext('2d').clearRect(0, 0, c.width, c.height);
  lay(s, painting(s).strokes);
}

// The colour of the region of `map` at `at`: as painted, or as on the map.
function ownColour(map, at) {
  const read = (img) => {
    const g = Object.assign(document.createElement('canvas'), { width: 1, height: 1 }).getContext('2d');
    g.drawImage(img, Math.min(img.width - 1, Math.floor((at[1] + 180) / 360 * img.width)), Math.min(img.height - 1, Math.floor((90 - at[0]) / 180 * img.height)), 1, 1, 0, 0, 1, 1);
    return [...g.getImageData(0, 0, 1, 1).data];
  };
  const painted = hands[map] ? read(hands[map]) : [];
  if (painted[3]) return painted.slice(0, 3);
  const img = owners[map];
  return img?.complete && img.width ? read(img).slice(0, 3) : [230, 230, 230];
}

// What the server is sent of a stroke, and which of them move plates.
const sent = ({ tint: _, ...stroke }) => stroke;
const moving = (p) => p.strokes.filter((x) => ['plate', 'drive', 'erase'].includes(x.tool)).map(sent);
// Ask which way the plates go now and draw it.
async function follow(s) {
  if (tool === 'plate' && await ask(s, moving(painting(s))) && here() === s && tool === 'plate') { drawArrows(s, ground); panel(s); }
}

// Put the paint on what is drawn now (`surface`, the globe or map of scene `s`).
export function paintOver(s, surface) {
  ground = surface;
  ring = null;
  tint = null;
  if (!isPainting(s)) return;
  tint = new THREE.CanvasTexture(board);
  tint.colorSpace = THREE.SRGBColorSpace;
  const material = new THREE.MeshBasicMaterial({ map: tint, transparent: true, opacity: ['plate', 'people', 'region', 'kind', 'river', 'road'].includes(tool) ? 0.95 : 0.6, depthWrite: false });
  const m = state.flat ? new THREE.Mesh(new THREE.PlaneGeometry(4, 2), material) : new THREE.Mesh(new THREE.SphereGeometry(1.004, 128, 64), material);
  m.name = 'paint';
  if (state.flat) { m.position.z = 0.008; drawn.scene.add(m); } else surface.add(m);
  ring = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0xffffff, transparent: true, opacity: 0.9, depthWrite: false }));
  ring.name = 'brush';
  ring.visible = false;
  (state.flat ? drawn.scene : surface).add(ring);
  relay(s);
  if (tool === 'plate') drawArrows(s, surface);
  showPins(s);
}
const showPins = (s, held) => drawPins(s, ground, tool, brushes(s), painting(s).strokes, held);
// Whether the towns are drawn by their own tool, and need no overlay.
export const drawsTowns = (s) => isPainting(s) && tool === 'town';

// Whether a drag paints, rather than turns, moves or picks.
const brushing = () => tool !== 'move' && !isPinned(tool) && !changing && !picks(tool);

// The brush's edge about `at`, or none.
function aimAt(s, at) {
  if (!ring) return;
  ring.visible = !!at && brushing() && !isLine(tool);
  if (ring.visible) {
    const r = radius / brushes(s).radius_km;
    const [x, y, z] = vec(at);
    const up = Math.abs(z) > 0.9 ? [1, 0, 0] : [0, 0, 1];
    const unit = (a) => { const n = Math.hypot(...a); return a.map((v) => v / n); };
    const e = unit(cross(up, [x, y, z])), n = cross([x, y, z], e);
    const edge = [...Array(65)].map((_, k) => place([x, y, z].map((v, i) => v * Math.cos(r) + (e[i] * Math.cos(k / 32 * Math.PI) + n[i] * Math.sin(k / 32 * Math.PI)) * Math.sin(r))));
    const points = [];
    for (let k = 1; k < edge.length; k++) {
      if (state.flat && Math.abs(edge[k][1] - edge[k - 1][1]) > 180) continue;
      for (const p of [edge[k - 1], edge[k]]) points.push(state.flat ? onMap(...p, 0.008) : onGlobe(...p, 1.006));
    }
    ring.geometry.dispose();
    ring.geometry = new THREE.BufferGeometry().setFromPoints(points);
  }
  redraw();
}

// ---------------------------------------------------------------- the brush

const here = () => state.scene?.level === 'body' && !state.aside && isPainting(state.scene) && !underWay(state.scene) ? state.scene : null;

function under(e) {
  const found = ground && ndc(e).intersectObject(ground, false)[0];
  if (!found) return null;
  if (state.flat) return [Math.max(-90, Math.min(90, found.point.y * 90)), Math.max(-180, Math.min(180, found.point.x * 90))];
  const p = ground.worldToLocal(found.point.clone());
  return [Math.asin(Math.max(-1, Math.min(1, p.y / p.length()))) / RAD, Math.atan2(-p.z, p.x) / RAD];
}

const kindOf = (s) => brushes(s).grounds.find((g) => g.kind === chosen.kind) || brushes(s).grounds[0];
const setting = (kind, what, slider) => chosen[what][kind] ?? slider.start;

const shades = (s) => brushes(s).maps;
const shadeOf = (s) => shades(s).find((m) => m.map === shade) || shades(s)[0];
const amount = (s, what) => amounts[what][shade] ?? (what === 'by' ? shadeOf(s).by : Math.max(shadeOf(s).low, Math.min(shadeOf(s).high, 0)));
const beastOf = (s) => (brushes(s).animals.find(([id]) => id === beast.id) || brushes(s).animals[0])[0];
// What is said of a people, what is not left out.
const said = () => Object.fromEntries(Object.entries({ name: folk.name.trim(), namer: folk.namer, living: folk.living, way: folk.way.trim(), technology: +folk.technology }).filter(([, v]) => v));
// The key the next people painted takes, past those painted and not applied.
const nextPeople = (s) => Math.max(brushes(s).new_culture, ...painting(s).strokes.map((x) => (x.culture || 0) + 1));

function stroke(s, at) {
  const base = { radius_km: radius, path: [at] };
  if (tool === 'ground') {
    const g = kindOf(s);
    return { tool, kind: g.kind, rate_cm_yr: g.rate ? setting(g.kind, 'rate', g.rate) : 0, age_ma: g.age ? setting(g.kind, 'age', g.age) : g.age_ma, tint: g.colour, ...base };
  }
  if (tool === 'animal') return { tool: 'live', animal: beastOf(s), here: beast.here, tint: beast.here ? TINTS.set : TINTS.erase, ...base };
  if (tool === 'plate') return making && plates(s) ? { tool, plate: plates(s).new.plate, tint: plates(s).new.colour, ...base } : { tool, tint: ownColour('plates', at), ...base };
  if (tool === 'people') {
    if (changing) return { tool, family: folk.family, ...said(), ...base, radius_km: 100 };
    return making ? { tool: 'culture', culture: nextPeople(s), tint: NEW_PEOPLE, ...said(), ...base } : { tool: 'culture', tint: ownColour('cultures', at), ...base };
  }
  if (isMark(tool)) return markStroke(tool, brushes(s), painting(s).strokes, base, (map) => ownColour(map, at));
  if (tool === 'raise' || tool === 'lower') return { tool: 'raise', map: shade, by: tool === 'raise' ? amount(s, 'by') : -amount(s, 'by'), ...base };
  if (tool === 'set') return { tool, map: shade, to: amount(s, 'to'), ...base };
  return NUMBERS.includes(tool) ? { tool, map: shade, ...base } : { tool, ...base };
}

// Point the arrow being dragged at `at`, no longer than a plate goes fast.
function drive(s, held, at) {
  const { km_per_cm_yr, most_cm_yr } = plates(s);
  const from = held.path[0];
  const speed = apart(from, at) * brushes(s).radius_km / km_per_cm_yr;
  const [u, v] = [vec(from), vec(at)], share = Math.min(1, most_cm_yr / speed);
  held.path[1] = share < 1 ? place(slerp(u, v, share)) : at;
  drawArrows(s, ground, { plate: held.plate, from, to: held.path[1] });
  if ($('driven')) $('driven').textContent = `${Math.min(speed, most_cm_yr).toFixed(1)} cm a year`;
}

// These come before the page's own picking and turning, which never see a stroke. The right
// button, Shift, and the Move tool still turn the globe.
window.addEventListener('pointerdown', (e) => {
  const s = here();
  if (!s || e.target !== canvas || e.button !== 0 || e.shiftKey || tool === 'move' || going) return;
  const at = under(e);
  if (!at) return;
  if (isPinned(tool)) {
    const held = press(s, e, ground, at, tool, brushes(s), painting(s).strokes);
    // A drag on neither pin nor new ground turns the globe.
    if (!held) return;
    e.stopPropagation();
    state.spin = false;
    going = { s, id: e.pointerId, at: [e.clientX, e.clientY], ...held };
    return;
  }
  e.stopPropagation();
  state.spin = false;
  if (picks(tool)) { pick(s, tool, brushes(s), at).then((done) => done && add(s, done)); return; }
  const arrow = tool === 'plate' && !making && arrowAt(s, e, ground);
  if (arrow) {
    going = { s, id: e.pointerId, stroke: { tool: 'drive', plate: arrow.plate, radius_km: radius, path: [arrow.from, at] } };
    drive(s, going.stroke, at);
    return;
  }
  const begun = stroke(s, at);
  if (!begun) return;
  going = { s, id: e.pointerId, stroke: begun };
  lay(s, [begun]);
}, true);
window.addEventListener('pointermove', (e) => {
  const s = here();
  if (!s || (e.target !== canvas && !going)) { if (ring?.visible) aimAt(s, null); return; }
  const at = under(e);
  if (going && isPinned(tool)) {
    if (e.pointerId !== going.id) return;
    e.stopPropagation();
    // A press that trembles picks, and does not move.
    if (at && going.from && Math.hypot(e.clientX - going.at[0], e.clientY - going.at[1]) > 4) { going.to = at; showPins(s, going); }
    return;
  }
  const arrow = !going && tool === 'plate' && !making && arrowAt(s, e, ground);
  canvas.style.cursor = arrow || going?.stroke.tool === 'drive' ? 'grab' : '';
  aimAt(s, arrow || going?.stroke.tool === 'drive' ? null : at);
  if (!going || e.pointerId !== going.id) return;
  e.stopPropagation();
  if (going.stroke.tool === 'drive') { if (at) drive(s, going.stroke, at); return; }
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
  const { s, stroke: drawn } = going;
  const done = drawn || release(s, going, tool, brushes(s), painting(s).strokes);
  going = null;
  if (done) add(s, done); else { showPins(s); panel(s); }
}
// Take up a stroke that is done.
function add(s, done) {
  const p = painting(s);
  p.strokes.push(done);
  p.undone = [];
  // One that is made is given its name once.
  if (making || done.tool === 'region') { making = false; reset(); }
  if (['people', 'change', 'remove'].includes(done.tool)) tip('It is changed once you apply.');
  follow(s);
  showPins(s);
  panel(s);
}
window.addEventListener('pointerup', end, true);
window.addEventListener('pointercancel', end, true);

function step(s, from, to) {
  const p = painting(s);
  if (!p[from].length) return;
  p[to].push(p[from].pop());
  letGo();
  relay(s);
  showPins(s);
  follow(s);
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

// Whether `offer` has something to paint with tool `t`.
const can = (offer, t) => ({ move: true, erase: true, ground: offer.grounds.length > 0, plate: offer.plates, people: !!offer.new_culture, homeland: !!offer.new_culture, town: offer.towns, animal: offer.animals.length > 0 })[t] ?? (NUMBERS.includes(t) ? offer.maps.length > 0 : canMark(offer, t));

// The paint mode's part of the side panel.
export function paintPanel(s) {
  const p = painting(s);
  const busy = underWay(s);
  const offer = brushes(s);
  const { grounds } = offer;
  if (!can(offer, tool)) tool = 'move';
  const slider = (id, label, { low, high }, value, stepBy, unit) => `<label class="slider" for="${id}">${label}<input id="${id}" type="range" min="${low}" max="${high}" step="${stepBy}" value="${value}"><output>${value} ${unit}</output></label>`;
  let settings = '';
  if (tool === 'ground') {
    const g = kindOf(s);
    settings = `<select id="kind" aria-label="Kind of ground">${grounds.map((k) => `<option value="${esc(k.kind)}" ${k.kind === g.kind ? 'selected' : ''}>${esc(k.name)}</option>`).join('')}</select>` +
      `<div class="note"><i class="chip" style="background:rgb(${g.colour.join(',')})"></i>${esc(g.note)}.</div>` +
      (g.rate ? slider('rate', 'Squeezed', g.rate, setting(g.kind, 'rate', g.rate), 0.5, 'cm/yr') : '') +
      (g.age ? slider('age', 'Age', g.age, setting(g.kind, 'age', g.age), 50, 'Myr') : '');
  } else if (tool === 'plate') {
    settings = `<div class="note">${making ? 'Brush where the new plate lies: it starts out moving as the one it is cut from.' : 'Drag an arrow to set which way its plate goes, and how fast. Brush from a plate to give it ground.'} <b id="driven"></b></div>` +
      `<div class="row"><button id="making" class="${making ? 'on' : ''}" ${busy || !plates(s) ? 'disabled' : ''}>New plate</button></div>` +
      (plates(s)?.afresh ? '<div class="note">More than half the map has changed hands, so the world\'s past no longer fits: its ranges will be drawn from these plates alone.</div>' : '');
  } else if (NUMBERS.includes(tool)) {
    const m = shadeOf(s);
    settings = select('shade', 'Map', m.map, shades(s).map((x) => [x.map, x.name])) + `<div class="note">${esc(m.note)}.${tool === 'level' ? ' Level brings it to what it is where the stroke begins.' : ''}</div>` +
      (tool === 'raise' || tool === 'lower' ? slider('by', 'By', { low: m.step, high: m.by * 6 }, amount(s, 'by'), m.step, m.unit) : '') +
      (tool === 'set' ? slider('to', 'To', m, amount(s, 'to'), m.step, m.unit) : '');
  } else if (tool === 'people') {
    settings = `<div class="note">${changing ? 'Press on a people to make it so. What is left as it is stays.' : making ? 'Brush where the new people lives.' : 'Brush from a people\'s land to give it more.'}</div>` +
      `<div class="row"><button id="making" class="${making ? 'on' : ''}" ${busy ? 'disabled' : ''}>New people</button><button id="changing" class="${changing ? 'on' : ''}" ${busy ? 'disabled' : ''}>Change a people</button></div>` +
      (making || changing ? text('folkname', 'Name', folk.name, making ? 'drawn in its style' : 'as it is, or in its new style') + namers('folknamer', folk.namer, offer, making ? 'drawn' : 'as they are') + livings('folkliving', folk.living, making ? 'Farmers' : 'as it is') + suggested('folkway', 'Way of life', folk.way, making ? 'as its land makes it' : 'as it is', offer.ways) + number('folktechnology', 'Technology', folk.technology, 1, 6, 0.1) : '') +
      (changing ? `<label class="check"><input id="folkfamily" type="checkbox" ${folk.family ? 'checked' : ''}> and all its family, in kindred styles</label>` : '');
  } else if (tool === 'animal') {
    settings = `<div class="field">Animal ${pickButton('beast', offer.animals.find(([id]) => id === beastOf(s))[1], 'Find an animal')}</div><div class="row"><button data-here="1" class="${beast.here ? 'on' : ''}">Lives here</button><button data-here="" class="${beast.here ? '' : 'on'}">Does not</button></div>` +
      `<div class="note">${beast.here ? 'Brush where it lives, whether the land suits it or not.' : 'Brush where it does not live.'}</div>`;
  } else if (isMark(tool)) settings = markPanel(s, tool, offer, busy, slider);
  else if (isPinned(tool)) settings = pinPanel(s, tool, offer, p.strokes, busy);
  else if (tool === 'erase') settings = '<div class="note">Takes paint off, back to what the world made. Yellow shows where it is painted.</div>';
  else if (tool === 'move') settings = '<div class="note">Drag to turn the globe. With any other tool, hold Shift or use the right button.</div>';
  return `<div id="paint"><h3>Paint</h3>` +
    `<div id="tools">${TOOLS.map(([group, tools]) => [group, tools.filter(([t]) => can(offer, t))]).filter(([, tools]) => tools.length).map(([group, tools]) => `<div class="row">${group ? `<h4>${group}</h4>` : ''}${tools.map(([t, label]) => `<button data-tool="${t}" class="${t === tool ? 'on' : ''}" ${busy ? 'disabled' : ''}>${label}</button>`).join('')}</div>`).join('')}</div>` +
    `<div id="settings">${settings}` + (!brushing() || isLine(tool) ? '' : slider('radius', 'Brush', { low: 50, high: 2000 }, radius, 50, 'km')) + '</div>' +
    `<div id="actions"><div class="row"><button id="undo" ${p.strokes.length && !busy ? '' : 'disabled'}>Undo</button><button id="redo" ${p.undone.length && !busy ? '' : 'disabled'}>Redo</button>` +
    `<button id="discard" ${p.strokes.length && !busy ? '' : 'disabled'}>Discard</button><button id="apply" class="on" ${p.strokes.length && !busy ? '' : 'disabled'}>Apply</button></div>` +
    `<div class="row"><button id="unpaint" ${busy ? 'disabled' : ''}>Remove all paint</button><button id="unpainting">Close</button></div>` +
    `<div class="note">${busy ? 'What was painted comes first, then all that follows from it.' : p.strokes.length ? `${p.strokes.length} stroke${p.strokes.length === 1 ? '' : 's'} not applied yet.` : ''}</div></div></div>`;
}

// What the panel's buttons do; `redrawn` draws the body and its panel again and `watch`
// watches it being generated.
export function paintButtons(s, redrawn, watch) {
  if (!$('paint')) return;
  const p = painting(s);
  for (const b of $('tools').querySelectorAll('button')) b.onclick = () => choose(s, b.dataset.tool, redrawn);
  if ($('making')) $('making').onclick = () => { making = !making; changing = false; panel(s); };
  if ($('changing')) $('changing').onclick = () => { changing = !changing; making = false; panel(s); };
  for (const k of ['name', 'namer', 'living', 'way', 'technology']) if ($(`folk${k}`)) $(`folk${k}`).oninput = (e) => { folk[k] = e.target.value; };
  if ($('folkfamily')) $('folkfamily').onchange = (e) => { folk.family = e.target.checked; };
  if ($('beast')) wirePicker('beast', { items: brushes(s).animals.map(([id, name]) => ({ id, name })), value: beastOf(s), chosen: (id) => { beast.id = id; choose(s, tool, redrawn); } });
  for (const b of $('paint').querySelectorAll('[data-here]')) b.onclick = () => { beast.here = !!b.dataset.here; panel(s); };
  if ($('shade')) $('shade').onchange = (e) => { shade = e.target.value; choose(s, tool, redrawn); };
  pinButtons(s, tool, brushes(s), p.strokes, (done) => add(s, done));
  if ($('kind')) $('kind').onchange = (e) => { chosen.kind = e.target.value; panel(s); };
  const slide = (id, set) => {
    const el = $(id);
    if (el) el.oninput = () => { set(+el.value); el.nextElementSibling.textContent = `${el.value} ${el.nextElementSibling.textContent.split(' ').at(-1)}`; };
  };
  if (isMark(tool) || tool === 'place') markButtons(s, tool, brushes(s), slide, () => { letGo(); choose(s, tool, redrawn); }, (done) => add(s, done));
  slide('radius', (v) => { radius = v; });
  slide('by', (v) => { amounts.by[shade] = v; });
  slide('to', (v) => { amounts.to[shade] = v; });
  slide('rate', (v) => { chosen.rate[kindOf(s).kind] = v; });
  slide('age', (v) => { chosen.age[kindOf(s).kind] = v; });
  $('undo').onclick = () => step(s, 'strokes', 'undone');
  $('redo').onclick = () => step(s, 'undone', 'strokes');
  $('discard').onclick = () => { p.undone = p.strokes.reverse(); p.strokes = []; letGo(); relay(s); showPins(s); follow(s); panel(s); };
  $('unpainting').onclick = () => close(s, redrawn);
  const send = async (path, body) => {
    try {
      await api(`/api/${path}?at=${q(s.address)}`, 'POST', body);
      // The rough heights are the first map to follow ground.
      const ground = !body || p.strokes.some((x) => ['ground', 'plate', 'drive', 'erase'].includes(x.tool) || x.map === HEIGHTS);
      if (ground && ['appearance', 'elevation', 'plates'].includes(state.layer)) state.layer = HEIGHTS;
      paintings.delete(s.address);
      letGo();
      // What is offered may be another: homelands kept, the next people's key.
      offers.set(s.address, await api(`/api/brushes?at=${q(s.address)}`));
      watch();
    } catch (e) { tip(e.message); }
  };
  $('apply').onclick = () => {
    const moved = p.strokes.some((x) => x.tool === 'homelands');
    send('paint', { strokes: p.strokes.filter((x) => x.tool !== 'homelands').map(sent), ...(moved ? { homelands: homelands(brushes(s), p.strokes) } : {}) });
  };
  // Asked twice: it cannot be undone.
  $('unpaint').onclick = (e) => { if (e.target.dataset.sure) send('unpaint'); else { e.target.dataset.sure = 1; e.target.textContent = 'Remove it all? Press again'; } };
}

// The map a tool is best used over, if not whichever is shown; giant deposits have none.
const mapOf = (s, t) => {
  const map = ({ plate: 'plates', people: 'cultures', homeland: 'cultures', town: 'settlements' })[t] ?? (NUMBERS.includes(t) ? (shadeOf(s).map === HEIGHTS ? null : shadeOf(s).map) : isMark(t) || t === 'place' ? markMap(brushes(s), t) : null);
  if (t === 'animal') return animalMap(beastOf(s));
  return s.layers.includes(map) ? map : null;
};

// Take up a tool, over its own map if it has one; the one before comes back after.
function choose(s, t, redrawn) {
  const map = mapOf(s, t);
  before = before || { layer: state.layer, own: null };
  // Another map picked by hand meanwhile stays.
  if (before.own && state.layer !== before.own) before.layer = state.layer;
  state.layer = map || before.layer;
  if (map) before.own = map; else before = null;
  tool = t;
  making = changing = false;
  reset();
  letGo();
  overlay(s);
  if (['plate', 'people', 'region'].includes(t)) (owners[map] = new Image()).src = mapUrl(s, map);
  redrawn();
  follow(s);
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
  if (!TOOLS.slice(1).some(([, tools]) => tools.some(([t]) => can(offer, t)))) { tip('Generate this world to paint it.'); return; }
  offers.set(s.address, offer);
  open = true;
  state.over = null;
  state.spin = false;
  s.here = null;
  // The map shown is what is likely meant.
  choose(s, toolFor(s, offer), redrawn);
}

// The tool for the map shown.
function toolFor(s, offer) {
  const own = { plates: 'plate', cultures: 'people', settlements: 'town', rivers: 'river', roads: 'road' }[state.layer];
  if (own && can(offer, own)) return own;
  if (isAnimals(state.layer) && can(offer, 'animal')) { beast.id = picked(state.layer) || beast.id; return 'animal'; }
  for (const [t, list] of [['kind', offer.kinds], ['region', offer.regions], ['place', offer.places]]) if (list.some((x) => x.map === state.layer)) { onto(t, state.layer); return t; }
  if (offer.flows.some(([map]) => map === state.layer)) { onto('comb', state.layer); return 'comb'; }
  if (state.layer !== HEIGHTS && offer.maps.some((m) => m.map === state.layer)) { shade = state.layer; return 'raise'; }
  return offer.grounds.length ? 'ground' : 'raise';
}

export function close(s, redrawn) {
  open = false;
  state.over = null;
  going = null;
  if (mapOf(s, tool)) choose(s, 'move', () => {});
  overlay(s);
  redrawn();
}
