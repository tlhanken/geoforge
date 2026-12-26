// The geoforge viewer's page: it asks the server for the scene at an address and draws it
// (core.js; each level in levels.js, body.js, sky.js and weather.js), with search and keys to move about.
import { $, api, fromHash, go, run, state, tip } from '/core.js';
import '/levels.js';
import '/body.js';
import '/sky.js';
import '/weather.js';

// ---------------------------------------------------------------- search

let searchTimer = null, hits = [], chosen = -1;
$('search').addEventListener('input', () => {
  clearTimeout(searchTimer);
  searchTimer = setTimeout(async () => {
    const q = $('search').value.trim();
    if (!q) { $('hits').style.display = 'none'; return; }
    try { hits = await api(`/api/search?q=${encodeURIComponent(q)}`); } catch (e) { hits = []; tip(e.message); }
    chosen = hits.length ? 0 : -1;
    showHits();
  }, 220);
});
$('search').addEventListener('keydown', (e) => {
  if (e.key === 'ArrowDown') { chosen = Math.min(hits.length - 1, chosen + 1); showHits(); e.preventDefault(); }
  if (e.key === 'ArrowUp') { chosen = Math.max(0, chosen - 1); showHits(); e.preventDefault(); }
  if (e.key === 'Enter' && hits[chosen]) pick(hits[chosen]);
  if (e.key === 'Escape') $('hits').style.display = 'none';
});
function showHits() {
  const el = $('hits');
  const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]);
  el.innerHTML = hits.length ? hits.map((h, i) => `<div data-i="${i}" class="${i === chosen ? 'on' : ''}">${esc(h.name)}<small>${esc(h.kind)} · ${esc(h.note)}</small></div>`).join('') : '<div>No match among what is known nearby. Type an address to go anywhere.</div>';
  el.style.display = 'block';
  for (const d of el.querySelectorAll('[data-i]')) d.onclick = () => pick(hits[+d.dataset.i]);
}
function pick(h) {
  $('hits').style.display = 'none';
  $('search').value = '';
  go(h.address);
}

run();
api('/api/start').then((s) => { state.start = s; fromHash(); }).catch((e) => tip(e.message));
