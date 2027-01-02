// The tools for what is told of the ground rather than measured: kinds, regions, what flows,
// rivers and roads, and the forms that ask what is said of a region or a place, as the server
// says it may be.
import { $, api, esc, panel, q, tip } from '/core.js';

// ---------------------------------------------------------------- forms

export const field = (id, label, control) => `<label class="field" for="${id}">${label}${control}</label>`;
export const text = (id, label, value, hint) => field(id, label, `<input id="${id}" type="text" maxlength="60" value="${esc(value ?? '')}" placeholder="${esc(hint)}">`);
// Text, with some to choose from.
export const suggested = (id, label, value, hint, some) => text(id, label, value, hint).replace('<input ', `<input list="${id}s" `) + `<datalist id="${id}s">${some.map((x) => `<option value="${esc(x)}"></option>`).join('')}</datalist>`;
export const number = (id, label, value, low, high, step) => field(id, label, `<input id="${id}" type="number" min="${low}" max="${high}" step="${step}" value="${value ?? ''}">`);
export const select = (id, label, value, options) => field(id, label, `<select id="${id}">${options.map(([v, name]) => `<option value="${esc(v)}" ${v === value ? 'selected' : ''}>${esc(name)}</option>`).join('')}</select>`);

const round = (v) => +(+v).toPrecision(4);
// The fields `asked`, holding what is `said`.
export const form = (asked, said = {}) => `<div id="form">${asked.map((a) => {
  const [id, v] = [`said-${a.name}`, said[a.name]];
  if (a.ask === 'flag') return select(id, a.label, v === undefined ? '' : String(v), [['', '—'], ['true', 'Yes'], ['false', 'No']]);
  if (a.ask === 'choice') return select(id, a.label, v ?? '', [['', '—'], ...a.of]);
  if (a.ask === 'number') return number(id, `${a.label}${a.unit ? `, ${a.unit}` : ''}`, v === undefined ? '' : round(v), a.low, a.high, 'any');
  return text(id, a.label, v, 'drawn');
}).join('')}</div>`;

// What the form says that is not `said` already; null, with why, if a field is out of its ends.
export function filled(asked, said = {}) {
  const out = {};
  for (const a of asked) {
    const el = $(`said-${a.name}`);
    if (!el) continue;
    if (!el.checkValidity()) { el.reportValidity(); return null; }
    const v = el.value.trim();
    if (!v || (a.ask === 'number' && said[a.name] !== undefined && +v === round(said[a.name]))) continue;
    const now = a.ask === 'flag' ? v === 'true' : a.ask === 'number' ? +v : v;
    if (now !== said[a.name]) out[a.name] = now;
  }
  return out;
}

// ---------------------------------------------------------------- the tools

const NEW = [255, 120, 220];
const WATER = [80, 170, 255];
const EARTH = [214, 160, 96];
// The map each tool is on, where it has several, and what it does there.
const on = {};
const how = { kind: {}, speed: {}, flow: 1000, mode: null };
// The region picked to be changed: its map, where, and what is said of it.
let picked = null;
export function reset() { how.mode = null; picked = null; }

const listed = (offer, tool) => ({ kind: offer.kinds, region: offer.regions, comb: offer.flows.map(([map, fastest]) => ({ map, fastest })), place: offer.places })[tool] || [];
const MAPS = { river: 'rivers', road: 'roads' };
export const isMark = (tool) => tool in MAPS || ['kind', 'region', 'comb'].includes(tool);
// What the server offers for the map `tool` is on.
export const offered = (offer, tool) => listed(offer, tool).find((x) => x.map === on[tool]) || listed(offer, tool)[0];
export const onto = (tool, map) => { on[tool] = map; };
export const markMap = (offer, tool) => MAPS[tool] ?? offered(offer, tool)?.map;
export const canMark = (offer, tool) => ({ river: offer.rivers, road: offer.roads })[tool] ?? listed(offer, tool).length > 0;
// Whether a press picks something, and the brush paints nothing.
export const picks = (tool) => (tool === 'region' && how.mode === 'change') || (tool === 'road' && how.mode === 'remove');
// Whether what is drawn is a line, and no broader.
export const isLine = (tool) => tool === 'road' || (tool === 'river' && how.mode !== 'dry');

const LINE_KM = 25;
const chosenKind = (o) => o.kinds.find((k) => k.kind === how.kind[o.map]) || o.kinds[0];
const speed = (o) => how.speed[o.map] ?? round(o.fastest / 4);

// The stroke `tool` begins at `at`, its colour from `own`, the map's own at that place; null
// if there is none to draw.
export function markStroke(tool, offer, strokes, base, own) {
  const o = offered(offer, tool);
  if (tool === 'kind') { const k = chosenKind(o); return { tool, map: o.map, kind: k.kind, tint: k.colour, ...base }; }
  if (tool === 'comb') return { tool, map: o.map, speed: speed(o), tint: WATER, ...base };
  if (tool === 'river') return how.mode === 'dry' ? { tool: 'dry', tint: EARTH, ...base } : { tool, flow: how.flow, tint: WATER, ...base, radius_km: LINE_KM };
  if (tool === 'road') return { tool, tint: EARTH, ...base, radius_km: LINE_KM };
  if (how.mode !== 'new') return { tool, map: o.map, tint: own(o.map), ...base };
  const said = filled(o.asked);
  // Past those painted and not applied.
  const region = Math.max(o.new, ...strokes.filter((x) => x.tool === 'region' && x.map === o.map).map((x) => (x.region || 0) + 1));
  return said && { tool, map: o.map, region, said, tint: NEW, ...base };
}

// A press at `at` where the tool picks: the stroke it makes, or none once a region is asked about.
export async function pick(s, tool, offer, at) {
  if (tool === 'road') return { tool: 'remove', map: 'roads', radius_km: LINE_KM, path: [at] };
  const { map } = offered(offer, tool);
  try {
    const said = await api(`/api/told?at=${q(s.address)}&map=${q(map)}&lat=${at[0]}&lon=${at[1]}`);
    picked = said && { map, at, said };
    if (!said) tip('There is none there.');
  } catch (e) { tip(e.message); }
  panel(s);
  return null;
}

// ---------------------------------------------------------------- the panel

const mode = (name, label, busy) => `<button data-mode="${name}" class="${how.mode === name ? 'on' : ''}" ${busy ? 'disabled' : ''}>${label}</button>`;
const note = (t) => `<div class="note">${t}</div>`;

// Choose which of a tool's maps it is on, by the names the menu gives them.
export function mapPicker(s, offer, tool) {
  const maps = listed(offer, tool);
  const label = (map) => (s.maps.find((m) => m.name === map) || { label: { deposits: 'Giant deposits' }[map] || map }).label;
  return maps.length > 1 ? select('markmap', 'Map', offered(offer, tool).map, maps.map((x) => [x.map, label(x.map)])) : '';
}

export function markPanel(s, tool, offer, busy, slider) {
  const o = offered(offer, tool);
  if (tool === 'kind') {
    const k = chosenKind(o);
    return mapPicker(s, offer, tool) + select('markkind', 'Paint', String(k.kind), o.kinds.map((x) => [String(x.kind), x.name])) + note(`<i class="chip" style="background:rgb(${k.colour.join(',')})"></i>What is brushed becomes ${esc(k.name.toLowerCase())}.`);
  }
  if (tool === 'comb') return mapPicker(s, offer, tool) + note('Brush the way it should go.') + slider('speed', 'Speed', { low: 0, high: o.fastest }, speed(o), o.fastest / 100, 'm/s');
  if (tool === 'river') {
    return `<div class="row">${mode('dry', 'Dry rivers up', busy)}</div>` + (how.mode === 'dry' ? note('Brush over rivers to dry them up.') : note('Draw a river from its spring down to the sea, a lake or another river.') +
      number('flow', 'Water, m³/s', how.flow, 1, 1e6, 'any'));
  }
  if (tool === 'road') return `<div class="row">${mode('remove', 'Remove a road', busy)}</div>` + note(how.mode === 'remove' ? 'Press on a road to take it away.' : 'Draw a road from one town to another.');
  const said = picked?.map === o.map ? picked.said : null;
  return mapPicker(s, offer, tool) +
    `<div class="row">${o.new ? mode('new', 'New one', busy) : ''}${o.asked.length ? mode('change', 'Change one', busy) : ''}</div>` +
    note(how.mode === 'new' ? 'Say what it is like, and brush where it lies.' : how.mode !== 'change' ? 'Brush from one to give it more ground.' : said ? 'Change what is said of it.' : 'Press on one to change it.') +
    (how.mode === 'new' || said ? form(o.asked, said || {}) : '') +
    (said && how.mode === 'change' ? `<div class="row"><button id="marksave" ${busy ? 'disabled' : ''}>Change it</button></div>` : '');
}

// `rechosen` takes the tool up again, over another map; `add` takes a stroke.
export function markButtons(s, tool, offer, slide, rechosen, add) {
  const o = offered(offer, tool);
  if ($('markmap')) $('markmap').onchange = (e) => { on[tool] = e.target.value; reset(); rechosen(); };
  if ($('markkind')) $('markkind').onchange = (e) => { how.kind[o.map] = +e.target.value; panel(s); };
  if ($('flow')) $('flow').oninput = (e) => { if (e.target.checkValidity() && e.target.value) how.flow = +e.target.value; };
  if (tool === 'place') return;
  slide('speed', (v) => { how.speed[o.map] = v; });
  for (const b of $('paint').querySelectorAll('[data-mode]')) b.onclick = () => { how.mode = how.mode === b.dataset.mode ? null : b.dataset.mode; picked = null; panel(s); };
  if ($('marksave')) {
    $('marksave').onclick = () => {
      const said = filled(o.asked, picked.said);
      if (!said) return;
      if (!Object.keys(said).length) { tip('Nothing said of it has changed.'); return; }
      const done = { tool: 'change', map: o.map, said, radius_km: LINE_KM, path: [picked.at] };
      picked = null;
      add(done);
    };
  }
}
