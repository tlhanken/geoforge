// A world's animals, on one map: how many kinds live where, or the range of the one picked. One
// is found by its name or its sort, or among those that live at the place picked.
import { $, api, esc, q, tip } from '/core.js';
import { degrees } from '/geo.js';
import { pickButton, wirePicker } from '/picker.js';

const MAP = 'creatures';
const GROUPS = { hunter: 'Hunters', grazer: 'Grazers', small: 'Small', ape: 'Apes and monkeys', bird: 'Birds', reptile: 'Reptiles', fish: 'Fish', 'sea beast': 'Sea beasts' };
// Each world's animals, and what each one is like, by address and stamp.
const lists = new Map();
const abouts = new Map();
// The map to go back to.
let before = 'appearance';

const key = (s) => s.address + s.stamp;
export const mapOf = (layer) => layer.split('/')[0];
export const isAnimals = (layer) => mapOf(layer) === MAP;
export const animalMap = (id) => `${MAP}/${id}`;
// Whose map `layer` is, if one animal's.
export const picked = (layer) => layer.split('/')[1];
const nameOf = (s, id) => lists.get(key(s))?.find((a) => a.id === id)?.name;
// What the map shown is called, when it is one animal's.
export const animalTitle = (s, layer) => (picked(layer) ? `Where the ${(nameOf(s, picked(layer)) || picked(layer)).toLowerCase()} lives` : null);
const titled = (g) => GROUPS[g] || `${g[0].toUpperCase()}${g.slice(1)}s`;

// Who lives at the place read, as a drop-down.
export function residents(h) {
  const n = h.animals?.length;
  return n ? pickButton('residents', `${n} ${n === 1 ? 'animal lives' : 'animals live'} at ${degrees(h.lat, h.lon)}`, 'Find one that lives here') : '';
}

// The part of the panel about animals, while their map is shown.
export function animalsPanel(s, layer) {
  if (!isAnimals(layer)) return '';
  const all = lists.get(key(s));
  if (!all) return '<div id="animals"><div class="note">reading its animals…</div></div>';
  const id = picked(layer);
  const about = abouts.get(key(s) + id);
  const here = s.here?.readings ? residents(s.here) || '<div class="note">No animals live at the place picked.</div>' : '';
  return `<div id="animals">${pickButton('animal', id ? nameOf(s, id) || id : `All ${all.length} kinds of animal`, 'Find an animal')}` +
    (about ? `<dl>${about.facts.map(([k, v]) => `<dt>${esc(k)}</dt><dd>${esc(v)}</dd>`).join('')}</dl>` : '') +
    `${here || '<div class="note">Click a place to see who lives there.</div>'}</div>`;
}

// `show` shows a map, and `redrawn` draws the panel again.
export function animalsButtons(s, layer, show, redrawn) {
  if ($('animalsbutton')) $('animalsbutton').onclick = () => { if (!isAnimals(layer)) before = layer; show(isAnimals(layer) ? before : MAP); };
  const chosen = (id) => show(id ? animalMap(id) : MAP);
  const value = picked(layer) || '';
  wirePicker('residents', { items: (s.here?.animals || []).map((a) => ({ id: a.id, name: a.name, note: a.told })), value, chosen });
  if (!isAnimals(layer)) return;
  const fetched = async (kept, k, path) => {
    if (kept.has(k)) return;
    try { kept.set(k, await api(path)); redrawn(); } catch (e) { tip(e.message); }
  };
  fetched(lists, key(s), `/api/animals?at=${q(s.address)}`);
  if (value) fetched(abouts, key(s) + value, `/api/animal?at=${q(s.address)}&id=${q(value)}`);
  const items = (lists.get(key(s)) || []).map((a) => ({ id: a.id, name: a.name, note: titled(a.group), find: `${a.plural} ${titled(a.group)}` }));
  wirePicker('animal', { items, top: { id: '', name: 'All animals', note: 'how many live where' }, value, chosen });
}
