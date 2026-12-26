// The date the sky and the weather share: boxes for a year and a day of it, in the world's own
// days or in Earth's (a real date in the Solar System), and buttons to step it. The server
// counts: a date is asked for as it is typed (`local:0:65`, `earth:0:91`, `real:2026-06-18`, or
// Earth days from the present) and told back every way there is.
import { $, esc, relink, state, tip } from '/core.js';

// The present, until a link or the boxes say otherwise.
export const PRESENT = '0';
export const when = state.when = { on: PRESENT, own: true, why: '' };
let asked = 0;

// Go to the date `on`: `ask` it of the server, then `show` what comes. A date that cannot be
// keeps the one shown, and says why.
export async function goTo(on, ask, show, why = '') {
  const turn = ++asked;
  try {
    const told = await ask(on);
    if (turn !== asked) return;
    when.on = on;
    when.why = why;
    show(told);
    relink();
  } catch (e) {
    if (turn !== asked) return;
    tip(e.message);
    // A link's date that cannot be gives way to the present.
    if (on === when.on && on !== PRESENT) { when.on = PRESENT; goTo(PRESENT, ask, show, e.message); return; }
    when.why = e.message;
    show(null);
  }
}

// The date `n` days on from `told`, of the days counted in.
export function stepped(told, n) {
  if (when.own) return `local:${told.local.year}:${told.local.day + n}`;
  return told.real ? String(told.day + n) : `earth:${told.earth.year}:${told.earth.day + n}`;
}

const span = (d) => `year ${d.year}, day ${d.day} of ${d.days}`;
const hours = (told) => (told.local_day_h ? `${told.local_day_h.toFixed(1)} h` : 'its star never sets');

// The boxes, showing `told`.
export function dateBox(told) {
  const at = when.own ? told.local : told.earth;
  const real = !when.own && told.real;
  const boxes = real
    ? `<input id="real" type="date" aria-label="Date" value="${esc(told.real.slice(0, 10))}">`
    : `<label>Year <input id="year" type="number" step="1" value="${at.year}"></label><label>Day <input id="day" type="number" step="1" value="${at.day}"> of ${at.days}</label>`;
  const step = (n, label, title) => `<button data-step="${n}" title="${title}">${label}</button>`;
  return `<div id="date"><div class="row"><select id="datein" aria-label="Days counted in"><option value="local" ${when.own ? 'selected' : ''}>Local days (${hours(told)})</option><option value="earth" ${when.own ? '' : 'selected'}>Earth days (24 h)</option></select></div><div class="row">${boxes}</div>` +
    `<div class="row">${step(-30, '−30', 'Thirty days back')}${step(-1, '−1', 'The day before ([)')}<button id="present" title="Year 0, day 1">Present</button>${step(1, '+1', 'The day after (])')}${step(30, '+30', 'Thirty days on')}</div>` +
    `<div class="note" id="told">Local ${span(told.local)} · Earth ${told.real ? esc(told.real.slice(0, 10)) : span(told.earth)}</div>${when.why ? `<div class="why">${esc(when.why)}</div>` : ''}</div>`;
}

// Whether a date is being typed: the panel then waits.
export const typing = () => !!document.activeElement?.closest?.('#date input');

// Make the boxes work: `to(on)` goes to a date, `again()` shows the panel anew.
export function wireDates(told, to, again) {
  const typed = () => {
    if ($('real')) return $('real').value ? `real:${$('real').value}` : 'no date';
    return `${when.own ? 'local' : 'earth'}:${$('year').value}:${$('day').value}`;
  };
  for (const id of ['year', 'day', 'real']) if ($(id)) $(id).onchange = () => { $(id).blur(); to(typed()); };
  $('datein').onchange = (e) => { when.own = e.target.value === 'local'; when.why = ''; again(); relink(); };
  for (const b of $('date').querySelectorAll('[data-step]')) b.onclick = () => to(stepped(told, Number(b.dataset.step)));
  $('present').onclick = () => to(PRESENT);
}
