// A body: a turning globe or a flat map of any of its layers with the map's key, its
// fictional deposits pinned, what every layer holds at a place picked on it, and making and
// generating it.
import { THREE, $, api, aim, camera, controls, drawn, esc, fresh, go, panel, q, redraw, relink, renderer, side, sprite, state, texture, tip, views, citySize, dots, DIAMOND, DOT } from '/core.js';
import { degrees, fromGlobe, fromMap, mapUrl, onGlobe, onMap } from '/geo.js';
import { animalTitle, animalsButtons, animalsPanel, isAnimals, mapOf, residents } from '/animals.js';
import { addRing, facts, head } from '/levels.js';
import { begin, close, drawsTowns, isPainting, paintButtons, paintOver, paintPanel } from '/paint.js';
import { pastButtons, pastOpen, pastPanel } from '/past.js';
import { placeColour } from '/pins.js';

export { degrees, mapUrl, onGlobe, onMap };

// Lay picture `map` round the globe or out flat in the scene begun, and frame it: the surface,
// and the place found at a point picked on it.
export function layGround(s, map, reframe) {
  const bare = !drawn.scene.children.length;
  if (state.flat) {
    const surface = new THREE.Mesh(new THREE.PlaneGeometry(4, 2), new THREE.MeshBasicMaterial({ map }));
    drawn.scene.add(surface);
    controls.enableRotate = false;
    // Far enough off that the map fits the room the panel leaves.
    const room = (window.innerWidth - side()) / window.innerHeight;
    if (reframe) { camera.position.set(0, 0, Math.max(2.4, 4 / (0.92 * room) / (2 * Math.tan(camera.fov * Math.PI / 360)))); controls.target.set(0, 0, 0); controls.update(); }
    return { surface, place: (found) => fromMap(found.point) };
  }
  // Without lights of its own, the scene shows the picture as it is.
  const surface = new THREE.Mesh(new THREE.SphereGeometry(1, 128, 64), bare ? new THREE.MeshBasicMaterial({ map }) : new THREE.MeshStandardMaterial({ map, roughness: 1, metalness: 0 }));
  drawn.scene.add(surface);
  drawn.spinning = surface;
  // First facing its land.
  if (state.turn === null) state.turn = s.facing === null || s.facing === undefined ? 0 : facing(s.facing);
  surface.rotation.y = state.turn;
  if (reframe) aim(s.ring && s.ring.icy ? 2.2 : 1.1, [0.0, 0.25, 1.0]);
  return { surface, place: (found) => fromGlobe(surface.worldToLocal(found.point.clone())) };
}

// How far the globe is turned when longitude `lon` faces the camera.
const facing = (lon) => (-90 - lon) * Math.PI / 180;
const readable = (s) => s.made && s.layers.length > 1;
const hasWeather = (s) => s.made && s.layers.includes('precipitation');

function drawBody(s, reframe) {
  const scene = fresh(10);
  const plain = state.layer === 'appearance';
  scene.add(new THREE.AmbientLight(0xffffff, plain ? 0.25 : 1.6));
  const sun = new THREE.DirectionalLight(0xffffff, plain ? 2.4 : 0.6);
  sun.position.set(5, 2, 4);
  scene.add(sun);
  const map = texture(mapUrl(s, state.layer));
  const { surface, place } = layGround(s, map, reframe);
  // Fictional deposits, pinned where they are (they turn with the globe).
  for (const d of s.deposits) sprite(DIAMOND, d.colour, 0.03, state.flat ? onMap(d.lat, d.lon) : onGlobe(d.lat, d.lon, 1.01), { parent: state.flat ? null : surface });
  if (!state.flat && s.ring) addRing(s.ring, 1, new THREE.Vector3());
  // A place on the surface: named under the pointer, read when picked.
  drawn.pickables.push({ object: surface, pick: (i, found) => pickPlace(s, place(found)), label: (i, found) => { const p = place(found); return `${degrees(p.lat, p.lon)}${readable(s) ? isPainting(s) ? '' : ' · click to read every layer here' : ' · click to mark it'}`; } });
  for (const name of state.overlays) if (name === 'painted' || name === 'grid' || s.overlays.includes(name)) overlay(s, name, surface);
  if (s.here) pin(s.here, surface);
  paintOver(s, surface);
  showKey(s);
}

// ---------------------------------------------------------------- overlays

const OVERLAYS = [['clouds', 'Clouds'], ['coast', 'Coasts'], ['rivers', 'Rivers'], ['plates', 'Plates'], ['borders', 'Borders'], ['roads', 'Roads'], ['names', 'Names'], ['cities', 'Cities'], ['landmarks', 'Forts and holy places'], ['passes', 'Mountain passes'], ['deposits', 'Giant deposits'], ['grid', 'Grid']];
const overlaysOf = (s) => (s.overlays.length ? OVERLAYS.filter(([n]) => n === 'grid' || s.overlays.includes(n)) : []);
// The places on lists last fetched, by map, and whose they are.
const lists = {};

// Maps of whose land is where: over them the names are the owners'.
const OWNED = ['cultures', 'states', 'faiths'];
// What the seas, lands, mountains, lakes and rivers are called, or on a map of whose land is where
// who holds it, the greatest first.
async function named(s, map = 'features') {
  const key = s.address + s.stamp + map;
  if (lists.names?.key !== key) lists.names = { key, list: s.overlays.includes('names') ? await api(`/api/places?at=${q(s.address)}&map=${map}`) : [] };
  return lists.names.list;
}
// From how many pixels across a name is written: a river's bed is narrow however long
// it is, and whose land it is matters though it is small.
const LEAST = { river: 60, lake: 26, cultures: 16, states: 16, faiths: 16 };
const LOOK = { ocean: 'water', sea: 'water', lake: 'water', river: 'water', mountains: 'height' };
// Write the names over the map, more of them the nearer it is seen.
function nameIt(s, list, surface) {
  // A globe is 1 in radius, and a flat map 4 about.
  const perKm = (state.flat ? 4 / (2 * Math.PI) : 1) / s.radius_km;
  for (const f of list) {
    drawn.labels.push({ position: state.flat ? onMap(f.lat, f.lon, 0.01) : onGlobe(f.lat, f.lon, 1.004), on: state.flat ? null : surface, text: f.told, cls: LOOK[f.kind] || 'land', across: f.across_km * perKm, least: LEAST[f.kind] || 44 });
  }
}

// Lay overlay `name` over the map: a transparent picture from the server, or the grid of
// latitude and longitude every 30°.
function overlay(s, name, surface) {
  // Pinned, and named under the pointer.
  const pinned = (list, up) => dots(list.map((c) => ({ ...c, at: state.flat ? onMap(c.lat, c.lon, 0.007 + up / 10) : onGlobe(c.lat, c.lon, 1 + up) })), { parent: state.flat ? drawn.scene : surface, pick: (i) => pickPlace(s, list[i]), label: (i) => list[i].label });
  if (name === 'cities') {
    // By area for their people.
    if (!drawsTowns(s)) pinned(s.cities.map((c) => ({ lat: c.lat_deg, lon: c.lon_deg, colour: [200, 30, 40], size: citySize(c.people), label: `${c.name}: ${c.people.toLocaleString('en')} people` })), 0.008);
    return;
  }
  if (name === 'names') {
    const scene = drawn.scene;
    named(s, OWNED.includes(state.layer) ? state.layer : undefined).then((list) => { if (drawn.scene === scene && state.overlays.has('names')) { nameIt(s, list, surface); redraw(); } }, (e) => tip(e.message));
    return;
  }
  if (['landmarks', 'passes', 'deposits'].includes(name)) {
    const key = s.address + s.stamp;
    if (lists[name]?.key === key) { pinned(lists[name].list, 0.007); return; }
    const scene = drawn.scene;
    api(`/api/places?at=${q(s.address)}&map=${name}`).then((list) => {
      lists[name] = { key, list: list.map((p) => ({ lat: p.lat, lon: p.lon, label: p.told, colour: placeColour(p.kind), size: 0.008 })) };
      if (drawn.scene === scene) { pinned(lists[name].list, 0.007); redraw(); }
    }, (e) => tip(e.message));
    return;
  }
  if (name === 'grid') {
    const pts = [];
    const at = (lat, lon) => (state.flat ? onMap(lat, lon, 0.006) : onGlobe(lat, lon, 1.003));
    for (let lat = -60; lat <= 60; lat += 30) for (let lon = -180; lon < 180; lon += 5) pts.push(at(lat, lon), at(lat, lon + 5));
    for (let lon = -180; lon < 180; lon += 30) for (let lat = -90; lat < 90; lat += 5) pts.push(at(lat, lon), at(lat + 5, lon));
    const lines = new THREE.LineSegments(new THREE.BufferGeometry().setFromPoints(pts), new THREE.LineBasicMaterial({ color: 0xffffff, transparent: true, opacity: 0.3, depthWrite: false }));
    lines.name = 'overlay grid';
    (state.flat ? drawn.scene : surface).add(lines);
    return;
  }
  const map = texture(`/api/overlay?at=${q(s.address)}&name=${q(name)}${s.stamp ? `&v=${s.stamp}` : ''}`);
  // Clouds are lit as the ground is, and stand a little over all else.
  const clouds = name === 'clouds';
  const material = new (clouds && !state.flat ? THREE.MeshStandardMaterial : THREE.MeshBasicMaterial)({ map, transparent: true, depthWrite: false });
  const m = state.flat ? new THREE.Mesh(new THREE.PlaneGeometry(4, 2), material) : new THREE.Mesh(new THREE.SphereGeometry(clouds ? 1.006 : 1.002, 128, 64), material);
  m.name = `overlay ${name}`;
  if (state.flat) { m.position.z = clouds ? 0.005 : 0.004; drawn.scene.add(m); } else surface.add(m);
}

// ---------------------------------------------------------------- a place

// Mark the place picked: a pin that turns with the globe, or sits on the map.
export function pin(place, surface) {
  const at = state.flat ? onMap(place.lat, place.lon, 0.009) : onGlobe(place.lat, place.lon, 1.012);
  const parent = state.flat ? null : surface;
  sprite(DOT, [255, 255, 255], 0.035, at, { parent });
  sprite(DOT, [255, 90, 60], 0.02, at, { parent });
}

// A box to name a place in, since a click on the map is easily missed: what for, and the towns
// it knows.
export function placeBox(s, why) {
  return `<div class="ask">Click the ${state.flat ? 'map' : 'globe'} to pick a place ${why}, or name one:</div><form id="find" class="row"><input id="place" list="towns" autocomplete="off" aria-label="Place" placeholder="12.5N 30E${s.cities.length ? ', or a city' : ''}"><button>Go</button></form><datalist id="towns">${s.cities.map((c) => `<option value="${esc(c.name)}">`).join('')}</datalist>`;
}

// The place `text` names: one of `cities`, or a latitude and longitude; null if it is neither.
export function readPlace(text, cities) {
  const town = cities.find((c) => c.name.toLowerCase() === text.trim().toLowerCase());
  if (town) return { lat: town.lat_deg, lon: town.lon_deg };
  const m = text.replace(/[−–]/g, '-').match(/^\s*([+-]?\d+(?:\.\d+)?)\s*°?\s*([NS])?(?:\s*,\s*|\s+|(?<=[NS]))([+-]?\d+(?:\.\d+)?)\s*°?\s*([EW])?\s*$/i);
  if (!m) return null;
  const lat = Number(m[1]) * (/s/i.test(m[2] || '') ? -1 : 1), lon = Number(m[3]) * (/w/i.test(m[4] || '') ? -1 : 1);
  return Math.abs(lat) > 90 || Math.abs(lon) > 360 ? null : { lat, lon: ((lon + 540) % 360) - 180 };
}

// Turn the globe to a place not pointed at, and still it there.
export function findPlace(place) {
  state.spin = false;
  state.turn = facing(place.lon);
  return place;
}

export function wirePlaceBox(s, picked) {
  // Seas, lands and the like are known by their names too, once one is typed.
  let known = [];
  $('place').onfocus = () => {
    $('place').onfocus = null;
    named(s).then((list) => {
      known = list.map((f) => ({ name: f.told, lat_deg: f.lat, lon_deg: f.lon }));
      if ($('towns')) $('towns').insertAdjacentHTML('beforeend', known.map((f) => `<option value="${esc(f.name)}">`).join(''));
    }, () => {});
  };
  $('find').onsubmit = (e) => {
    e.preventDefault();
    const place = readPlace($('place').value, [...s.cities, ...known]);
    if (place) { document.activeElement.blur(); picked(findPlace(place)); } else { $('place').setCustomValidity('A latitude and longitude, such as 12.5N 30E, or a city or sea on this world'); $('place').reportValidity(); }
  };
  $('place').oninput = () => $('place').setCustomValidity('');
}

async function pickPlace(s, place) {
  s.here = { lat: place.lat, lon: place.lon, readings: null, why: readable(s) ? null : `Nothing to read here yet: ${s.made ? 'generate its layers' : 'make and generate this world'} first (the button below).` };
  views.body.draw(s, false);
  panel(s);
  $('panel').scrollTop = 0;
  if (s.here.why) return;
  try {
    const h = await api(`/api/here?at=${q(s.address)}&lat=${place.lat}&lon=${place.lon}&layer=${q(state.layer)}`);
    if (s.here && s.here.lat === place.lat && s.here.lon === place.lon) { s.here = { ...h, picked: place }; panel(s); }
  } catch (e) { if (s.here) { s.here.why = e.message; panel(s); } }
}

function herePanel(s) {
  const h = s.here;
  if (!h.readings) return `<h3>Here: ${esc(degrees(h.lat, h.lon))}</h3>${h.why ? `<div class="why">${esc(h.why)}</div><div class="row"><button id="unpin">Clear the place</button></div>` : '<div class="note">reading every layer…</div>'}`;
  const groups = [];
  for (const r of h.readings) {
    let g = groups.find((x) => x.name === r.group);
    if (!g) groups.push((g = { name: r.group, rows: [] }));
    g.rows.push(r);
  }
  const all = `<div id="here">${groups.map((g) => `<h4>${esc(g.name)}</h4><dl>${g.rows.map((r) => `<dt>${esc(r.name)}</dt><dd class="${r.map === mapOf(state.layer) ? 'shown' : ''}">${esc(r.value)}</dd>`).join('')}</dl>`).join('')}</div>`;
  // Beside its animals, the rest is folded away.
  return `<h3>Here: ${esc(degrees(h.lat, h.lon))}</h3>${isAnimals(state.layer) ? `<details><summary>All that is here</summary>${all}</details>` : residents(h) + all}` +
    `<div class="row"><a class="button" id="localmap" target="_blank" rel="noopener" href="/api/local?at=${q(s.address)}&lat=${h.lat}&lon=${h.lon}">Map this country</a><button id="skyhere">Night sky from here</button>${hasWeather(s) ? '<button id="weatherhere">Weather here</button>' : ''}<button id="unpin">Clear the place</button></div>`;
}

// ---------------------------------------------------------------- the map's key

const hex = (c) => `#${c.map((x) => x.toString(16).padStart(2, '0')).join('')}`;
const short = (v) => (Math.abs(v) >= 1000 ? `${(v / 1000).toFixed(Math.abs(v) % 1000 ? 1 : 0)}k` : Math.abs(v) >= 10 || v === Math.round(v) ? String(Math.round(v)) : v.toFixed(1)).replace('-', '−');

async function showKey(s) {
  const box = $('key');
  const shown = state.layer;
  const info = (s.maps || []).find((m) => m.name === mapOf(shown));
  if (!info || state.layer === 'appearance') { box.hidden = true; return; }
  box.hidden = false;
  box.innerHTML = `<b>${esc(animalTitle(s, shown) || info.title)}</b>`;
  let key;
  try { key = await api(mapUrl(s, state.layer, 'legend')); } catch (e) { return; }
  if (state.scene !== s || state.layer !== shown || state.aside) return;
  if (!key) { box.innerHTML += '<div class="note">Colours tell areas apart.</div>'; return; }
  if (key.ramp) {
    const { stops, units } = key.ramp;
    const n = stops.length;
    const at = (i) => (100 * i / Math.max(1, n - 1)).toFixed(1);
    const label = (v) => (['chance', 'share'].includes(units) ? `${Math.round(100 * v)}%` : short(v));
    box.innerHTML += `<div class="bar" style="background:linear-gradient(to right, ${stops.map(([, c], i) => `${hex(c)} ${at(i)}%`).join(', ')})"></div>` +
      `<div class="ticks">${stops.map(([v], i) => `<span style="left:${at(i)}%">${n > 8 && i % 2 ? '' : esc(label(v))}</span>`).join('')}</div><div class="units">${esc(units)}</div>`;
  } else {
    box.innerHTML += `<ul class="swatches">${key.classes.map(([name, c]) => `<li><i style="background:${hex(c)}"></i>${esc(name)}</li>`).join('')}</ul>`;
  }
}

// ---------------------------------------------------------------- the panel

function layerPicker(s) {
  const groups = [];
  for (const m of s.maps || s.layers.map((name) => ({ name, label: name, title: name, group: '' }))) {
    let g = groups.find((x) => x.name === m.group);
    if (!g) groups.push((g = { name: m.group, maps: [] }));
    g.maps.push(m);
  }
  const option = (m) => `<option value="${esc(m.name)}" title="${esc(m.title)}" ${m.name === mapOf(state.layer) ? 'selected' : ''}>${esc(m.label)}</option>`;
  return `<select id="layer" aria-label="Map">${groups.map((g) => (g.name ? `<optgroup label="${esc(g.name)}">${g.maps.map(option).join('')}</optgroup>` : g.maps.map(option).join(''))).join('')}</select>`;
}

function bodyPanel(s) {
  const p = $('panel');
  const make = s.made
    ? (s.layers.length > 1 ? '' : `<button id="gen">Generate its layers</button>`)
    : `<button id="make">Make this world</button><button id="gen">Make and generate</button>`;
  const painting = isPainting(s);
  const note = s.job && s.job !== 'done' ? `Generating: ${esc(s.job)}` : s.made ? (s.layers.length > 1 ? 'Generated here: every layer can be shown.' : 'Made, not generated yet: true colour is drawn from what it is.') : 'Not made: true colour is drawn from what it is.';
  p.innerHTML = head(s.name, s.address) +
    `<div class="row">${layerPicker(s)}<button id="sphere" class="${state.flat ? '' : 'on'}" title="Globe (G)">Globe</button><button id="flat" class="${state.flat ? 'on' : ''}" title="Map (M)">Map</button>${state.flat ? '' : `<button id="spin" class="${state.spin ? 'on' : ''}" title="Turn the globe (space)">Turn</button>`}${s.made && !s.here && !painting ? '<button id="sky" title="The night sky from 30°N, 0°E: pick a place for its own">Sky</button>' : ''}${hasWeather(s) && !s.here && !painting ? '<button id="weather" title="Its weather, on any date">Weather</button>' : ''}${readable(s) && !painting ? '<button id="painting" title="Paint any of its maps, its rivers, roads and places (P)">Paint</button>' : ''}${s.past && !painting ? `<button id="pastbutton" class="${pastOpen() ? 'on' : ''}" title="What happened on it, and where">Past</button>` : ''}${s.layers.includes('creatures') && !painting ? `<button id="animalsbutton" class="${isAnimals(state.layer) ? 'on' : ''}" title="Its animals, and where each lives">Animals</button>` : ''}</div>` +
    (painting ? '' : animalsPanel(s, state.layer)) +
    (overlaysOf(s).length ? `<details id="over" ${state.over ?? !(painting || isAnimals(state.layer)) ? 'open' : ''}><summary>Laid over it</summary><div class="row" id="overlays">${overlaysOf(s).map(([n, label]) => `<button data-overlay="${n}" class="${state.overlays.has(n) ? 'on' : ''}">${label}</button>`).join('')}</div></details>` : '') +
    (painting ? `${paintPanel(s)}<div class="note">While Paint is open a click paints: close it to pick places.</div>` : readable(s) ? placeBox(s, 'to read every layer there') : '') +
    (s.here ? herePanel(s) : '') +
    (painting ? '' : pastPanel(s)) +
    `<details id="facts" ${s.here || painting || isAnimals(state.layer) || window.innerWidth <= 640 ? '' : 'open'}><summary>About ${esc(s.name)}</summary>${facts(s.facts)}</details>` +
    (make ? `<div class="row">${make}</div>` : '') +
    `<div class="note">${note}</div>` +
    `<div class="hint">Keys: ${s.layers.length > 1 ? '← → maps, ' : ''}G globe, M map, ${painting ? 'Ctrl+Z undoes, Esc closes paint' : 'P paints, space turns, Esc up'}.</div>`;
  const redrawn = () => { views.body.draw(s, false); panel(s); };
  paintButtons(s, redrawn, async () => { await go(s.address, { keepLayer: true, keepView: true }); poll(s.address); });
  if ($('painting')) $('painting').onclick = () => begin(s, redrawn);
  animalsButtons(s, state.layer, (layer) => show(s, layer), () => panel(s));
  pastButtons(s, () => panel(s), (place) => pickPlace(s, findPlace(place)));
  $('layer').onchange = (e) => show(s, e.target.value);
  $('sphere').onclick = () => lay(s, false);
  $('flat').onclick = () => lay(s, true);
  if ($('spin')) $('spin').onclick = () => { state.spin = !state.spin; panel(s); };
  // Folded or not by hand, it stays so until Paint is opened or closed.
  if ($('over')) $('over').querySelector('summary').onclick = () => { state.over = !$('over').open; };
  for (const b of p.querySelectorAll('[data-overlay]')) {
    b.onclick = () => {
      const n = b.dataset.overlay;
      if (state.overlays.has(n)) state.overlays.delete(n); else state.overlays.add(n);
      views.body.draw(s, false);
      panel(s);
    };
  }
  if ($('skyhere')) $('skyhere').onclick = () => go(s.address, { sky: { lat: s.here.lat, lon: s.here.lon } });
  if ($('sky')) $('sky').onclick = () => go(s.address, { sky: { lat: 30, lon: 0 } });
  if ($('weatherhere')) $('weatherhere').onclick = () => go(s.address, { weather: { lat: s.here.lat, lon: s.here.lon } });
  if ($('weather')) $('weather').onclick = () => go(s.address, { weather: {} });
  if ($('find')) wirePlaceBox(s, (found) => pickPlace(s, found));
  if ($('unpin')) $('unpin').onclick = () => { s.here = null; views.body.draw(s, false); panel(s); };
  if ($('make')) $('make').onclick = () => act('make', s.address);
  if ($('gen')) $('gen').onclick = async () => { await act('generate', s.address); poll(s.address); };
}

// Show map `layer`, the place picked read again.
function show(s, layer) {
  state.layer = layer;
  views.body.draw(s, false);
  panel(s);
  relink();
  // Which animal is shown changes nothing at the place picked.
  if (s.here && !(isAnimals(layer) && s.here.readings)) pickPlace(s, s.here.picked || s.here);
}

// Lay the map flat, or wrap it round the globe.
function lay(s, flat) {
  state.flat = flat;
  views.body.draw(s, true);
  panel(s);
  relink();
}

// The body's keys: ← and → step through its maps, G and M choose globe or map, space turns it.
function key(e, s) {
  const names = (s.maps || []).map((m) => m.name);
  const k = names.indexOf(mapOf(state.layer));
  if ((e.key === 'ArrowRight' || e.key === 'ArrowLeft') && names.length > 1) show(s, names[(k + (e.key === 'ArrowRight' ? 1 : names.length - 1)) % names.length]);
  else if (e.key === 'g' || e.key === 'm') lay(s, e.key === 'm');
  else if (e.key === ' ') { state.spin = !state.spin; panel(s); }
  else if (e.key === 'p' && s.made && s.layers.length > 1) begin(s, () => { views.body.draw(s, false); panel(s); });
  else if (e.key === 'Escape' && isPainting(s)) close(s, () => { views.body.draw(s, false); panel(s); });
  else return false;
  return true;
}

async function act(what, address) {
  try { await api(`/api/${what}?at=${q(address)}`, 'POST'); } catch (e) { tip(e.message); }
  go(address, { keepLayer: true, keepView: true });
}

// Ask how generation goes until it is done, then show what it made.
function poll(address) {
  const t = setInterval(async () => {
    if (state.address !== address || state.aside) { clearInterval(t); return; }
    const s = await api(`/api/scene?at=${q(address)}`);
    if (!s.job || s.job === 'done' || s.job.startsWith('failed')) {
      clearInterval(t);
      go(address, { keepLayer: true, keepView: true });
      return;
    }
    const was = state.scene;
    s.crumbs = was.crumbs;
    state.scene = s;
    // Some of its maps may be made already: the heights come first.
    if (s.stamp !== was.stamp) views.body.draw(s, false);
    panel(s);
  }, 3000);
}

views.body = { draw: drawBody, panel: bodyPanel, key, leave: () => { $('key').hidden = true; } };
