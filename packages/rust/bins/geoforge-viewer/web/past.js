// A world's past, as its layers tell it: a list by age, each event leading to where it was.
import { $, api, esc, q, tip } from '/core.js';
import { degrees } from '/geo.js';

// What was told of each world, by address and stamp.
const told = new Map();
let open = false;
let telling = 0;

const age = (e) => {
  const words = (ma) => (ma >= 1000 ? `${+(ma / 1000).toPrecision(3)} billion` : ma >= 1 ? `${+ma.toPrecision(3)} million` : Math.round(ma * 1e6).toLocaleString('en'));
  return `${words(e.ma)} years ago${e.to_ma === null ? '' : ` until ${words(e.to_ma)}`}`;
};

// The part of the panel that lists the past; empty while it is closed.
export function pastPanel(s) {
  const list = told.get(s.address + s.stamp);
  if (!open || !s.past) return '';
  if (!list) return '<div id="past"><h3>Its past</h3><div class="note">reading it…</div></div>';
  const t = list[telling] || list[0];
  if (!t) return '<div id="past"><h3>Its past</h3><div class="note">Its layers tell of none.</div></div>';
  return `<div id="past"><h3>Its past</h3><select id="telling" aria-label="What of its past">${list.map((x, i) => `<option value="${i}" ${x === t ? 'selected' : ''}>${esc(x.title)}</option>`).join('')}</select>` +
    `<ol>${t.events.map((e, i) => `<li><button data-event="${i}"><small>${esc(age(e))} · ${esc(degrees(e.lat, e.lon))}</small>${esc(e.what)}</button></li>`).join('')}</ol></div>`;
}

// `redrawn` draws the panel again; `to` goes to a place.
export function pastButtons(s, redrawn, to) {
  if ($('pastbutton')) {
    $('pastbutton').onclick = async () => {
      open = !open;
      redrawn();
      const key = s.address + s.stamp;
      if (!open || told.has(key)) return;
      try { told.set(key, await api(`/api/past?at=${q(s.address)}`)); } catch (e) { tip(e.message); open = false; }
      redrawn();
    };
  }
  if ($('telling')) $('telling').onchange = (e) => { telling = +e.target.value; redrawn(); };
  for (const b of document.querySelectorAll('[data-event]')) b.onclick = () => { const e = (told.get(s.address + s.stamp)[telling] || {}).events[+b.dataset.event]; to({ lat: e.lat, lon: e.lon }); };
}
export const pastOpen = () => open;
