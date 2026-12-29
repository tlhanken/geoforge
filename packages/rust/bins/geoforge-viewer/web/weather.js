// The weather of a generated body on a date: the day's map (isobars, rain, fronts and storms)
// round the globe or laid flat, its storms named, and a picked place's next ten days.
import { $, RING, api, drawn, esc, fresh, go, panel, q, relink, renderer, sprite, state, texture, views } from '/core.js';
import { findPlace, layGround, pin, placeBox, wirePlaceBox } from '/body.js';
import { degrees, onGlobe, onMap } from '/geo.js';
import { dateBox, goTo, stepped, typing, when, wireDates } from '/dates.js';

const weather = { told: null, address: null, asked: null };
const place = (s) => (s.place && Number.isFinite(s.place.lat) ? s.place : null);
const wanted = (s, on = when.on) => `${s.address} ${on} ${place(s) ? `${s.place.lat} ${s.place.lon}` : ''}`;

function mapOf(s, told) {
  const width = Math.min(2048, Math.max(512, Math.round(window.innerWidth * renderer.getPixelRatio())));
  return `/api/weathermap?at=${q(s.address)}&on=${told.when.day}&width=${width}&v=${s.stamp}`;
}

function drawWeather(s, reframe) {
  if (!weather.told || weather.address !== s.address) { fresh(10); load(s); return; }
  if (weather.asked !== wanted(s)) load(s);
  const map = texture(mapOf(s, weather.told));
  fresh(10);
  const ground = layGround(s, map, reframe);
  drawn.pickables.push({ object: ground.surface, pick: (i, found) => pick(s, ground.place(found)), label: (i, found) => { const p = ground.place(found); return `${degrees(p.lat, p.lon)} · click for its weather`; } });
  const parent = state.flat ? null : ground.surface;
  for (const w of weather.told.storms) {
    const at = state.flat ? onMap(w.lat, w.lon, 0.012) : onGlobe(w.lat, w.lon, 1.008);
    const ring = sprite(RING, [255, 255, 255], 0.03, at, { parent });
    ring.name = `storm ${w.name}`;
    drawn.pickables.push({ object: ring, pick: () => pick(s, w), label: () => `${w.name} · ${kind(w)}` });
    if (state.flat) drawn.labels.push({ position: at.clone(), text: w.name });
  }
  if (place(s)) pin(s.place, ground.surface);
}

const kind = (w) => `${w.kind.replace(/_/g, ' ')}, ${w.depth_hpa.toFixed(0)} hPa deep, ${w.age_days.toFixed(1)} days old`;

// Ask for the date `on`, and what the picked place has from it.
const load = (s, on = when.on) => goTo(on, async (d) => {
  weather.asked = wanted(s, d);
  const told = await api(`/api/weather?at=${q(s.address)}&on=${q(d)}${place(s) ? `&lat=${s.place.lat}&lon=${s.place.lon}` : ''}`);
  // The day shown stays until the next one's map is here.
  if (weather.address === s.address) { const i = new Image(); i.src = mapOf(s, told); await i.decode().catch(() => {}); }
  return told;
}, (told) => {
  if (state.scene !== s) return;
  const first = weather.framed !== s;
  weather.framed = s;
  if (told) { Object.assign(weather, { told, address: s.address }); drawWeather(s, first); } else weather.asked = wanted(s);
  panel(s);
});

function pick(s, at) {
  s.place = { lat: at.lat, lon: at.lon };
  relink();
  load(s);
  panel(s);
}

const rain = (d) => (d.precipitation_mm < 0.1 ? '' : `${d.precipitation_mm < 10 ? d.precipitation_mm.toFixed(1) : d.precipitation_mm.toFixed(0)} mm ${d.snow ? 'snow' : 'rain'}`);
const what = (d) => [d.sky, d.storm, ...(d.events || []).map((e) => e.kind.replace(/_/g, ' '))].filter(Boolean).join(', ');

// The picked place's days: each a row that makes its day the date.
function daysTable(f) {
  const label = (t) => (when.own ? `${t.local.day}` : t.real ? t.real.slice(5, 10) : `${t.earth.day}`);
  return `<table id="days"><thead><tr><th>${when.own ? 'Day' : 'Earth day'}</th><th>°C</th><th>Falls</th><th>Wind</th><th></th></tr></thead><tbody>${f.days.map((d, k) =>
    `<tr data-k="${k}" tabindex="0" title="Make this the date"><td>${label(f.dates[k])}</td><td>${d.low_c.toFixed(0)} to ${d.high_c.toFixed(0)}</td><td>${rain(d)}</td><td>${d.wind_m_s.toFixed(0)} m/s</td><td>${esc(what(d))}</td></tr>`).join('')}</tbody></table>`;
}

function weatherPanel(s) {
  const p = $('panel');
  const told = weather.address === s.address ? weather.told : null;
  const head = `<h2>The weather of ${esc(s.name)}</h2>`;
  const back = '<div class="row"><button id="globe">Back to its maps</button></div>';
  if (!told) {
    p.innerHTML = `${head}<div class="note">${when.why ? esc(when.why) : 'working out the weather…'}</div>${back}`;
    $('globe').onclick = () => go(s.address);
    return;
  }
  const at = place(s);
  const f = at && told.forecast && weather.asked === wanted(s) && Math.abs(told.forecast.lat - at.lat) < 0.01 && Math.abs(told.forecast.lon - at.lon) < 0.01 ? told.forecast : null;
  p.innerHTML = head + dateBox(told.when) +
    `<div class="row"><button id="sphere" class="${state.flat ? '' : 'on'}" title="Globe (G)">Globe</button><button id="flat" class="${state.flat ? 'on' : ''}" title="Map (M)">Map</button></div>` +
    placeBox(s, 'for its next ten days') +
    (at ? `<h3>Here: ${esc(degrees(at.lat, at.lon))}${f?.at_sea ? ', at sea' : ''}</h3>${f ? daysTable(f) : '<div class="note">working out its days…</div>'}<div class="row"><button id="skyhere">Night sky from here</button><button id="unpin">Clear the place</button></div>` : '') +
    `<h3>Storms this day</h3>${told.storms.length ? `<ul id="storms">${told.storms.map((w, k) => `<li><a href="#" data-storm="${k}">${esc(w.name)}</a> ${esc(kind(w))}, ${esc(degrees(w.lat, w.lon))}</li>`).join('')}</ul>` : '<div class="note">None.</div>'}` +
    back +
    '<div class="note">White lines are equal pressure, green is rain, red and blue lines are warm and cold fronts.</div><div class="hint">Keys: [ ] a day, G globe, M map, Esc back.</div>';
  wireDates(told.when, (on) => load(s, on), () => panel(s));
  wirePlaceBox(s, (found) => pick(s, found));
  $('sphere').onclick = () => lay(s, false);
  $('flat').onclick = () => lay(s, true);
  $('globe').onclick = () => go(s.address);
  if ($('skyhere')) $('skyhere').onclick = () => go(s.address, { sky: { lat: at.lat, lon: at.lon } });
  if ($('unpin')) $('unpin').onclick = () => { s.place = null; relink(); drawWeather(s, false); panel(s); };
  for (const a of p.querySelectorAll('[data-storm]')) a.onclick = (e) => { e.preventDefault(); pick(s, findPlace(told.storms[a.dataset.storm])); };
  for (const r of p.querySelectorAll('#days [data-k]')) {
    const t = f.dates[r.dataset.k];
    r.onclick = () => load(s, when.own ? `local:${t.local.year}:${t.local.day}` : String(t.day));
    r.onkeydown = (e) => { if (e.key === 'Enter') r.onclick(); };
  }
}

function lay(s, flat) {
  state.flat = flat;
  drawWeather(s, true);
  panel(s);
}

// The weather's keys: [ and ] step the days, G and M choose globe or map.
function key(e, s) {
  if ((e.key === '[' || e.key === ']') && weather.told) load(s, stepped(weather.told.when, e.key === ']' ? 1 : -1));
  else if (e.key === 'g' || e.key === 'm') lay(s, e.key === 'm');
  else return false;
  return true;
}

views.weather = { draw: drawWeather, panel: (s) => { if (!typing()) weatherPanel(s); }, key };
// For the page's tests and the browser's console.
window.geoforge.weather = weather;
