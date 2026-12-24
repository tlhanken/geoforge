// Towns and homelands, painted as pins: dragged to move them, picked to change them, and new
// ones set down. What they come to under the strokes not applied yet is worked out here as the
// server will: a stroke means the town nearest to where it begins.
import { THREE, $, PIN, citySize, drawn, esc, panel, redraw, sprite, state, tip } from '/core.js';
import { onGlobe, onMap } from '/body.js';
import { apart, seen } from '/plates.js';

const LIVINGS = [['farming', 'Farmers'], ['herding', 'Herders'], ['hunting', 'Hunters']];
export const isPinned = (tool) => tool === 'town' || tool === 'homeland';
// The pin picked, by its place in the list, and whether the next press sets a new one down.
let chosen = null;
let adding = false;
let group = null;
export function letGo() { chosen = null; adding = false; }

// ---------------------------------------------------------------- what there is

const at = (p) => [p.lat, p.lon];
function towns(s, strokes) {
  const list = s.cities.map((c) => ({ name: c.name, people: c.people, lat: c.lat_deg, lon: c.lon_deg }));
  const nearest = (from) => list.reduce((best, t, i) => (best < 0 || apart(at(t), from) < apart(at(list[best]), from) ? i : best), -1);
  for (const x of strokes) {
    const [from, to] = [x.path?.[0], x.path?.at(-1)];
    if (x.tool === 'found') { list.push({ name: x.name || 'A new town', people: x.people, lat: from[0], lon: from[1] }); continue; }
    if (!['move_town', 'change_town', 'raze'].includes(x.tool) || !list.length) continue;
    const i = nearest(from);
    if (x.tool === 'move_town') Object.assign(list[i], { lat: to[0], lon: to[1] });
    else if (x.tool === 'raze') list.splice(i, 1);
    else Object.assign(list[i], { name: x.name || list[i].name, people: x.people ?? list[i].people });
  }
  return list;
}
// Homelands are sent whole, so the last list stands.
export const homelands = (offer, strokes) => strokes.filter((x) => x.tool === 'homelands').at(-1)?.list ?? offer.homelands;
const pins = (s, tool, offer, strokes) => (tool === 'town' ? towns(s, strokes) : homelands(offer, strokes));

// ---------------------------------------------------------------- drawing

// Draw the pins of `tool`, one `held` at the place it is dragged to.
export function drawPins(s, surface, tool, offer, strokes, held = null) {
  if (group) { group.removeFromParent(); group.traverse((o) => o.material?.dispose()); }
  drawn.pickables = drawn.pickables.filter((p) => !p.pin);
  group = null;
  if (!surface || !isPinned(tool)) return;
  group = new THREE.Group();
  group.name = 'pins';
  pins(s, tool, offer, strokes).forEach((p, i) => {
    const [lat, lon] = held?.pin === i ? held.to : at(p);
    const where = state.flat ? onMap(lat, lon, 0.03) : onGlobe(lat, lon, 1.02);
    const size = tool === 'town' ? citySize(p.people) : 0.022;
    if (i === chosen) sprite(PIN, [255, 255, 255], size + 0.012, where, { parent: group });
    const m = sprite(PIN, tool === 'town' ? [200, 30, 40] : [255, 205, 60], size, where, { parent: group });
    drawn.pickables.push({ pin: true, object: m, pick: () => {}, label: () => (tool === 'town' ? `${p.name}: ${p.people.toLocaleString('en')} people` : `${p.name || 'A homeland'}: ${Math.round(p.years).toLocaleString('en')} years ago`) });
  });
  (state.flat ? drawn.scene : surface).add(group);
  redraw();
}

// ---------------------------------------------------------------- the hand

// What a press at `place` takes hold of: a pin to drag, or a new one set down (its stroke).
export function press(s, e, surface, place, tool, offer, strokes) {
  const list = pins(s, tool, offer, strokes);
  let [pin, near] = [-1, 14];
  list.forEach((p, i) => { const d = seen(at(p), e, surface); if (d < near) [pin, near] = [i, d]; });
  if (pin >= 0) return { pin, from: at(list[pin]), to: at(list[pin]) };
  if (!adding) return null;
  adding = false;
  chosen = null;
  const told = read(tool);
  if (tool === 'town') return { stroke: { tool: 'found', radius_km: 100, path: [place], name: told.name || null, people: told.people || 10000 } };
  return { stroke: { tool: 'homelands', list: [...list, { years: 8000, living: 'farming', ...told, lat: place[0], lon: place[1] }] } };
}

// The stroke that letting go of pin `held` makes; none if it was only picked.
export function release(s, held, tool, offer, strokes) {
  if (apart(held.from, held.to) < 1e-4) { chosen = held.pin; adding = false; return null; }
  if (tool === 'town') return { tool: 'move_town', radius_km: 100, path: [held.from, held.to] };
  const list = homelands(offer, strokes).map((h, i) => (i === held.pin ? { ...h, lat: held.to[0], lon: held.to[1] } : h));
  return { tool: 'homelands', list };
}

// ---------------------------------------------------------------- the panel

export const field = (id, label, control) => `<label class="field" for="${id}">${label}${control}</label>`;
export const text = (id, label, value, hint) => field(id, label, `<input id="${id}" type="text" maxlength="60" value="${esc(value ?? '')}" placeholder="${esc(hint)}">`);
export const number = (id, label, value, low, high, step) => field(id, label, `<input id="${id}" type="number" min="${low}" max="${high}" step="${step}" value="${value ?? ''}">`);
export const select = (id, label, value, options) => field(id, label, `<select id="${id}">${options.map(([v, name]) => `<option value="${esc(v)}" ${v === value ? 'selected' : ''}>${esc(name)}</option>`).join('')}</select>`);
export const livings = (id, value, unsaid) => select(id, 'Living', value ?? '', [...(unsaid ? [['', unsaid]] : []), ...LIVINGS]);
// The naming styles there are, or a style of its own as it is.
export const namers = (id, value, offer, unsaid) => {
  const known = [...offer.namers, 'invented'];
  const own = value && !known.includes(value) ? [[value, `${value.replace(/^name /, '').split(/[;\s]/)[0]} (as it is)`]] : [];
  return select(id, 'Names', value ?? '', [...own, ...(own.length ? [] : [['', unsaid]]), ...known.map((n) => [n, n])]);
};

// What the fields of the panel say, those left empty left out.
function read(tool) {
  const said = (id) => $(id)?.value.trim() || undefined;
  const told = tool === 'town'
    ? { name: said('pinname'), people: said('pinpeople') && +said('pinpeople') }
    : { name: said('pinname'), years: said('pinyears') && +said('pinyears'), technology: said('pinable') && +said('pinable'), living: said('pinliving'), namer: said('pinnamer') };
  return Object.fromEntries(Object.entries(told).filter(([, v]) => v !== undefined));
}

export function pinPanel(s, tool, offer, strokes, busy) {
  const list = pins(s, tool, offer, strokes);
  const p = chosen === null ? null : list[chosen];
  const what = tool === 'town' ? 'town' : 'homeland';
  const fields = tool === 'town'
    ? text('pinname', 'Name', p?.name, 'as its people call it') + number('pinpeople', 'People', p?.people ?? 10000, 100, 1e9, 100)
    : text('pinname', 'Name', p?.name, 'drawn') + number('pinyears', 'Years ago', p ? Math.round(p.years) : 8000, 1, 1e6, 100) + number('pinable', 'Technology', p?.technology ? +p.technology.toFixed(2) : 3, 1, 6, 0.1) + livings('pinliving', p?.living ?? 'farming') + namers('pinnamer', p?.namer, offer, 'drawn');
  const note = tool === 'town'
    ? `Drag a town to move it; pick one to change it. ${s.cities.length} are shown, the greatest.`
    : `Where peoples begin and spread from. Drag one to move it; pick one to change it. ${offer.homelands_by_hand || strokes.some((x) => x.tool === 'homelands') ? '' : 'These are the ones the world drew.'}`;
  return `<div class="note">${note}</div>` +
    `<div class="row"><button id="adding" class="${adding ? 'on' : ''}" ${busy ? 'disabled' : ''}>New ${what}</button>${tool === 'homeland' ? `<button id="afresh" ${busy ? 'disabled' : ''}>Let the world draw them</button>` : ''}</div>` +
    (adding ? '<div class="note">Press where it lies.</div>' : '') +
    (adding || p ? `<div id="pin">${fields}</div>` : '') +
    (p ? `<div class="row"><button id="pinsave" ${busy ? 'disabled' : ''}>Change it</button><button id="pinraze" ${busy ? 'disabled' : ''}>Remove it</button></div>` : '');
}

// `add` takes a stroke; what the buttons do.
export function pinButtons(s, tool, offer, strokes, add) {
  if (!$('adding')) return;
  $('adding').onclick = () => { adding = !adding; chosen = null; panel(s); };
  const p = chosen === null ? null : pins(s, tool, offer, strokes)[chosen];
  const all = homelands(offer, strokes);
  if ($('afresh')) $('afresh').onclick = () => { letGo(); add({ tool: 'homelands', list: [] }); tip('Apply to let the world draw them again.'); };
  if (!p) return;
  $('pinsave').onclick = () => {
    const told = read(tool);
    add(tool === 'town' ? { tool: 'change_town', radius_km: 100, path: [at(p)], ...told } : { tool: 'homelands', list: all.map((h, i) => (i === chosen ? { lat: h.lat, lon: h.lon, ...told } : h)) });
  };
  $('pinraze').onclick = () => {
    const gone = chosen;
    letGo();
    add(tool === 'town' ? { tool: 'raze', radius_km: 100, path: [at(p)] } : { tool: 'homelands', list: all.filter((_, i) => i !== gone) });
  };
}
