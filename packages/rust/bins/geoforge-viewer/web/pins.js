// Towns, homelands, and the places on lists (forts, holy places, passes, giant deposits), painted as
// pins: dragged to move them, picked to change them, and new ones set down. What they come to under the strokes not applied yet is worked out here as the
// server will: a stroke means the town nearest to where it begins.
import { $, citySize, dots, drawn, panel, redraw, state, tip } from '/core.js';
import { onGlobe, onMap } from '/geo.js';
import { filled, form, mapPicker, number, offered, select, text } from '/marks.js';
import { apart, seen } from '/plates.js';

const LIVINGS = [['farming', 'Farmers'], ['herding', 'Herders'], ['hunting', 'Hunters']];
export const isPinned = (tool) => ['town', 'homeland', 'place'].includes(tool);
// The pin picked, by its place in the list, and whether the next press sets a new one down.
let chosen = null;
let adding = false;
let group = null;
export const GOLD = [250, 214, 70], RED = [214, 64, 48], GREEN = [120, 230, 190];
const COLOURS = { fort: RED, 'holy place': GOLD, pack_beasts: [222, 140, 28], on_foot: [150, 100, 180] };
export const placeColour = (kind) => COLOURS[kind] || GREEN;
export function letGo() { chosen = null; adding = false; }

// ---------------------------------------------------------------- what there is

const at = (p) => [p.lat, p.lon];
const nearestTo = (list, from) => list.reduce((best, t, i) => (best < 0 || apart(at(t), from) < apart(at(list[best]), from) ? i : best), -1);
const TOWN = { put: 'found', move: 'move_town', change: 'change_town', remove: 'raze' };
const PLACE = { put: 'put', move: 'move', change: 'change', remove: 'remove' };

// `list` once `strokes` are drawn on it, whose tools are called as in `named`; `told` reads what
// a stroke says of a pin.
function after(list, strokes, named, told) {
  for (const x of strokes) {
    const [from, to] = [x.path?.[0], x.path?.at(-1)];
    if (x.tool === named.put) { list.push({ ...told(x), lat: from[0], lon: from[1] }); continue; }
    if (![named.move, named.change, named.remove].includes(x.tool) || !list.length) continue;
    const i = nearestTo(list, from);
    if (x.tool === named.move) list[i] = { ...list[i], lat: to[0], lon: to[1] };
    else if (x.tool === named.remove) list.splice(i, 1);
    else list[i] = { ...list[i], ...told(x, list[i]) };
  }
  return list;
}
const towns = (s, strokes) => after(s.cities.map((c) => ({ name: c.name, people: c.people, lat: c.lat_deg, lon: c.lon_deg })), strokes, TOWN,
  (x, was) => ({ name: x.name || was?.name || 'A new town', people: x.people ?? was?.people }));
const placesOf = (offer, strokes) => {
  const { map, list } = offered(offer, 'place');
  return after([...list], strokes.filter((x) => x.map === map), PLACE, (x, was) => ({ said: { ...was?.said, ...x.said } }));
};
// Homelands are sent whole, so the last list stands.
export const homelands = (offer, strokes) => strokes.filter((x) => x.tool === 'homelands').at(-1)?.list ?? offer.homelands;
const pins = (s, tool, offer, strokes) => (tool === 'town' ? towns(s, strokes) : tool === 'place' ? placesOf(offer, strokes) : homelands(offer, strokes));
const placeName = (said) => [said.name, said.kind?.replace(/_/g, ' ')].filter(Boolean).join(', ') || 'a new one';

// ---------------------------------------------------------------- drawing

const LOOKS = {
  town: { size: (p) => citySize(p.people), colour: () => [200, 30, 40], label: (p) => `${p.name}: ${p.people.toLocaleString('en')} people` },
  homeland: { size: () => 0.022, colour: () => [255, 205, 60], label: (p) => `${p.name || 'A homeland'}: ${Math.round(p.years).toLocaleString('en')} years ago` },
  place: { size: () => 0.011, colour: (p) => placeColour(p.said.kind ?? p.said.hauled), label: (p) => placeName(p.said) },
};

// Draw the pins of `tool`, one `held` at the place it is dragged to.
export function drawPins(s, surface, tool, offer, strokes, held = null) {
  if (group) { group.removeFromParent(); group.geometry.dispose(); group.material.dispose(); }
  drawn.pickables = drawn.pickables.filter((p) => p.object !== group);
  group = null;
  if (!surface || !isPinned(tool)) return;
  const look = LOOKS[tool], list = pins(s, tool, offer, strokes);
  const pin = (p, i) => {
    const [lat, lon] = held?.pin === i ? held.to : at(p);
    return { at: state.flat ? onMap(lat, lon, 0.009) : onGlobe(lat, lon, 1.02), colour: look.colour(p), size: look.size(p) };
  };
  const shown = list.map(pin);
  // The one picked stands on a white disc, at the end so no other's pin moves its place.
  if (list[chosen]) shown.push({ ...shown[chosen], colour: [255, 255, 255], size: shown[chosen].size + 0.012 }, shown[chosen]);
  group = dots(shown, { parent: state.flat ? drawn.scene : surface, label: (i) => look.label(list[i] || list[chosen]) });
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
  const told = read(tool, offer);
  if (!told) return null;
  adding = false;
  chosen = null;
  if (tool === 'place') return { stroke: { tool: 'put', map: offered(offer, tool).map, said: told, radius_km: 100, path: [place] } };
  if (tool === 'town') return { stroke: { tool: 'found', radius_km: 100, path: [place], name: told.name || null, people: told.people || 10000 } };
  return { stroke: { tool: 'homelands', list: [...list, { years: 8000, living: 'farming', ...told, lat: place[0], lon: place[1] }] } };
}

// The stroke that letting go of pin `held` makes; none if it was only picked.
export function release(s, held, tool, offer, strokes) {
  if (apart(held.from, held.to) < 1e-4) { chosen = held.pin; adding = false; return null; }
  if (tool === 'town') return { tool: 'move_town', radius_km: 100, path: [held.from, held.to] };
  if (tool === 'place') return { tool: 'move', map: offered(offer, tool).map, radius_km: 100, path: [held.from, held.to] };
  const list = homelands(offer, strokes).map((h, i) => (i === held.pin ? { ...h, lat: held.to[0], lon: held.to[1] } : h));
  return { tool: 'homelands', list };
}

// ---------------------------------------------------------------- the panel

export const livings = (id, value, unsaid) => select(id, 'Living', value ?? '', [...(unsaid ? [['', unsaid]] : []), ...LIVINGS]);
// The naming styles there are, or a style of its own as it is.
export const namers = (id, value, offer, unsaid) => {
  const known = [...offer.namers, 'invented'];
  const own = value && !known.includes(value) ? [[value, `${value.replace(/^name /, '').split(/[;\s]/)[0]} (as it is)`]] : [];
  return select(id, 'Names', value ?? '', [...own, ...(own.length ? [] : [['', unsaid]]), ...known.map((n) => [n, n])]);
};

// What the fields of the panel say, those left empty left out.
function read(tool, offer, was) {
  if (tool === 'place') return filled(offered(offer, tool).asked, was);
  const said = (id) => $(id)?.value.trim() || undefined;
  const told = tool === 'town'
    ? { name: said('pinname'), people: said('pinpeople') && +said('pinpeople') }
    : { name: said('pinname'), years: said('pinyears') && +said('pinyears'), technology: said('pinable') && +said('pinable'), living: said('pinliving'), namer: said('pinnamer') };
  return Object.fromEntries(Object.entries(told).filter(([, v]) => v !== undefined));
}

function asked(tool, offer, p) {
  if (tool === 'place') return form(offered(offer, tool).asked, p?.said);
  return tool === 'town'
    ? text('pinname', 'Name', p?.name, 'as its people call it') + number('pinpeople', 'People', p?.people ?? 10000, 100, 1e9, 100)
    : text('pinname', 'Name', p?.name, 'drawn') + number('pinyears', 'Years ago', p ? Math.round(p.years) : 8000, 1, 1e6, 100) + number('pinable', 'Technology', p?.technology ? +p.technology.toFixed(2) : 3, 1, 6, 0.1) + livings('pinliving', p?.living ?? 'farming') + namers('pinnamer', p?.namer, offer, 'drawn');
}

export function pinPanel(s, tool, offer, strokes, busy) {
  const p = chosen === null ? null : pins(s, tool, offer, strokes)[chosen];
  const note = {
    town: `Drag a town to move it; pick one to change it. ${s.cities.length} are shown, the greatest.`,
    homeland: `Where peoples begin and spread from. Drag one to move it; pick one to change it. ${offer.homelands_by_hand || strokes.some((x) => x.tool === 'homelands') ? '' : 'These are the ones the world drew.'}`,
    place: 'Drag one to move it; pick one to change it.',
  }[tool];
  return (tool === 'place' ? mapPicker(s, offer, tool) : '') + `<div class="note">${note}</div>` +
    `<div class="row"><button id="adding" class="${adding ? 'on' : ''}" ${busy ? 'disabled' : ''}>New ${tool}</button>${tool === 'homeland' ? `<button id="afresh" ${busy ? 'disabled' : ''}>Let the world draw them</button>` : ''}</div>` +
    (adding ? '<div class="note">Press where it lies.</div>' : '') +
    (adding || p ? `<div id="pin">${asked(tool, offer, p)}</div>` : '') +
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
  // What is done to the pin picked, by what `named` calls it.
  const done = (named, what, told) => ({ tool: named[what], ...(tool === 'place' ? { map: offered(offer, tool).map, ...(told && { said: told }) } : told), radius_km: 100, path: [at(p)] });
  const named = tool === 'town' ? TOWN : PLACE;
  $('pinsave').onclick = () => {
    const told = read(tool, offer, p.said);
    if (!told) return;
    if (tool === 'homeland') add({ tool: 'homelands', list: all.map((h, i) => (i === chosen ? { lat: h.lat, lon: h.lon, ...(h.kind && { kind: h.kind }), ...told } : h)) });
    else if (Object.keys(told).length) add(done(named, 'change', told));
    else tip('Nothing said of it has changed.');
  };
  $('pinraze').onclick = () => {
    const gone = chosen;
    letGo();
    add(tool === 'homeland' ? { tool: 'homelands', list: all.filter((_, i) => i !== gone) } : done(named, 'remove'));
  };
}
