// A world's animals, on one map: how many kinds live where, or the range of the one picked. One
// is found by its name, among its like, or where it lives: at the place picked.
import { $, api, esc, q, tip } from '/core.js';
import { degrees } from '/geo.js';

const MAP = 'creatures';
const GROUPS = { hunter: 'Hunters', grazer: 'Grazers', small: 'Small', ape: 'Apes and monkeys', bird: 'Birds', reptile: 'Reptiles', fish: 'Fish', 'sea beast': 'Sea beasts' };
// The most told at once.
const MOST = 40;
// Each world's animals, and what each one is like, by address and stamp.
const lists = new Map();
const abouts = new Map();
let typed = '';
let group = null;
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

const button = (a, layer) => `<button data-animal="${esc(a.id)}" class="${picked(layer) === a.id ? 'on' : ''}">${esc(a.name)}${a.told ? ` <small>${esc(a.told)}</small>` : ''}</button>`;

// Those to pick from: what is typed, or else one sort, or else who lives at the place picked.
function choices(s, layer) {
  const all = lists.get(key(s));
  const words = typed.trim().toLowerCase();
  const found = words ? all.filter((a) => `${a.name} ${a.plural}`.toLowerCase().includes(words)) : group ? all.filter((a) => a.group === group) : s.here?.animals || [];
  const more = found.length - MOST;
  const where = !words && !group && s.here?.readings ? `<div class="note">${found.length ? `Living at ${esc(degrees(s.here.lat, s.here.lon))}:` : 'No animals live here.'}</div>` : '';
  return where + (words && !found.length ? '<div class="note">No such animal on this world.</div>' : '') +
    `<div class="choices">${found.slice(0, MOST).map((a) => button(a, layer)).join('')}</div>${more > 0 ? `<div class="note">and ${more} more: type a name</div>` : ''}`;
}

// The part of the panel about animals, while their map is shown.
export function animalsPanel(s, layer) {
  if (!isAnimals(layer)) return '';
  const all = lists.get(key(s));
  if (!all) return '<div id="animals"><h3>Animals</h3><div class="note">reading them…</div></div>';
  const id = picked(layer);
  const about = abouts.get(key(s) + id);
  const card = id ? `<div class="picked"><div class="row"><b>${esc(nameOf(s, id) || id)}</b><button id="allanimals">All animals</button></div>${about ? `<dl>${about.facts.map(([k, v]) => `<dt>${esc(k)}</dt><dd>${esc(v)}</dd>`).join('')}</dl>` : ''}</div>` : '';
  const sorts = [...new Set(all.map((a) => a.group))].sort((a, b) => titled(a).localeCompare(titled(b)));
  return `<div id="animals">${card || `<h3>${all.length} kinds of animal. Find one, or click a place to see who lives there.</h3>`}` +
    `<input id="animal" type="search" autocomplete="off" aria-label="Find an animal" placeholder="Find an animal" value="${esc(typed)}">` +
    `<div class="row sorts">${sorts.map((g) => `<button data-sort="${esc(g)}" class="${g === group ? 'on' : ''}">${esc(titled(g))}</button>`).join('')}</div><div id="choices">${choices(s, layer)}</div></div>`;
}

// `show` shows a map, and `redrawn` draws the panel again.
export function animalsButtons(s, layer, show, redrawn) {
  if ($('animalsbutton')) $('animalsbutton').onclick = () => { if (!isAnimals(layer)) before = layer; show(isAnimals(layer) ? before : MAP); };
  const pick = () => { for (const b of document.querySelectorAll('[data-animal]')) b.onclick = () => show(animalMap(b.dataset.animal)); };
  pick();
  if (!isAnimals(layer)) return;
  const fetched = async (kept, k, path) => {
    if (kept.has(k)) return;
    try { kept.set(k, await api(path)); redrawn(); } catch (e) { tip(e.message); }
  };
  fetched(lists, key(s), `/api/animals?at=${q(s.address)}`);
  if (picked(layer)) fetched(abouts, key(s) + picked(layer), `/api/animal?at=${q(s.address)}&id=${q(picked(layer))}`);
  if (!$('animal')) return;
  // The box stays as it is while one types in it.
  $('animal').oninput = (e) => { typed = e.target.value; $('choices').innerHTML = choices(s, layer); pick(); };
  $('animal').onkeydown = (e) => {
    e.stopPropagation();
    if (e.key === 'Enter') document.querySelector('#choices [data-animal]')?.click();
  };
  for (const b of document.querySelectorAll('[data-sort]')) b.onclick = () => { group = group === b.dataset.sort ? null : b.dataset.sort; typed = ''; redrawn(); };
  if ($('allanimals')) $('allanimals').onclick = () => show(MAP);
}

// Who lives at the place read, for the list of all that is there.
export function residents(h) {
  return h.animals?.length ? `<details id="residents"><summary>${h.animals.length} animals live here</summary><div class="choices">${h.animals.map((a) => button(a, '')).join('')}</div></details>` : '';
}
// A place picked is asked about, not what was typed before.
export function animalsHere() { typed = ''; group = null; }
