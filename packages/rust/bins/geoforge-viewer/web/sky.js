// The sky from a place on a made body: its stars by brightness and colour, the galaxy's glow,
// constellations, other galaxies, nebulae and clusters, the system's stars, planets and moons,
// standing over the place's horizon at an hour of a day; daylight washes the stars out.
//
// Everything is placed in the world's right ascension and declination and turned into the
// place's sky by one matrix (latitude and local sidereal angle), so moving the hour only
// turns the sky. The server gives the sky on a day (/api/sky) and the glow (/api/skyglow).
import { THREE, $, api, camera, canvas, controls, drawn, esc, fresh, go, panel, q, redraw, sprite, state, texture, views, DOT } from '/core.js';
import { degrees } from '/body.js';
import { dateBox, goTo, stepped, typing, when, wireDates } from '/dates.js';

const R = 100;                       // the sky's radius
const RAD = Math.PI / 180;
const COMPASS = ['N', 'NNE', 'NE', 'ENE', 'E', 'ESE', 'SE', 'SSE', 'S', 'SSW', 'SW', 'WSW', 'W', 'WNW', 'NW', 'NNW'];
// Stars in bands of magnitude: the brightest drawn largest.
const BANDS = [[-30, 0, 7], [0, 1, 5.5], [1, 2, 4.4], [2, 3, 3.4], [3, 4, 2.6], [4, 5, 2], [5, 9, 1.5]];
const DEEP_COLOUR = { galaxy: [210, 200, 255], emission: [255, 110, 140], reflection: [130, 170, 255], planetary: [110, 230, 210], supernova_remnant: [255, 160, 180], globular: [255, 225, 170], dark: [40, 30, 25] };

// A star's colour by its temperature: blackbody hues halfway to white, as the eye sees them.
function starColour(t) {
  const k = Math.min(400, Math.max(10, t / 100));
  const r = k <= 66 ? 255 : 329.7 * (k - 60) ** -0.1332;
  const g = k <= 66 ? 99.47 * Math.log(k) - 161.12 : 288.12 * (k - 60) ** -0.0755;
  const b = k >= 66 ? 255 : k <= 19 ? 0 : 138.52 * Math.log(k - 10) - 305.04;
  return [r, g, b].map((v) => (0.5 * Math.min(255, Math.max(0, v)) + 127.5) / 255);
}

// A direction in right ascension and declination, as a point on the sky (its own frame:
// x toward RA 0, z toward the north celestial pole).
const radec = (ra, dec, r = R) => new THREE.Vector3(r * Math.cos(dec * RAD) * Math.cos(ra * RAD), r * Math.cos(dec * RAD) * Math.sin(ra * RAD), r * Math.sin(dec * RAD));

// Set `m` to the turn from the sky's frame to the place's: the local sidereal angle about the
// pole, then the tilt of latitude. Up is +y, north −z, east +x.
function turn(m, lat, lst) {
  const [c, s] = [Math.cos(lst * RAD), Math.sin(lst * RAD)];
  const [cf, sf] = [Math.cos(lat * RAD), Math.sin(lat * RAD)];
  // Rz(−θ): x' = c x + s y, y' = −s x + c y, z' = z; then east y', up cf x' + sf z', south-ish sf x' − cf z'.
  m.set(-s, c, 0, 0, cf * c, cf * s, sf, 0, sf * c, sf * s, -cf, 0, 0, 0, 0, 1);
}

// Altitude and azimuth (degrees, azimuth from north through east) of a point in the place's sky.
function altaz(p) {
  const v = p.clone().normalize();
  return { alt: Math.asin(v.y) / RAD, az: ((Math.atan2(v.x, -v.z) / RAD) + 360) % 360 };
}

const sky = { chart: null, group: null, lst: 0, lat: 0, sunAlt: -90, hour: 22, on: null, lines: true, names: true, deep: true, playing: false, layers: [], fov: 70 };

function drawSky(s, reframe) {
  const scene = fresh(R * 2, 0x02040a);
  controls.enabled = true;
  controls.enableZoom = false;
  controls.enablePan = false;
  controls.rotateSpeed = -0.35;
  drawn.threshold = R * 0.008;
  if (reframe) {
    camera.position.set(0, 0, 0);
    controls.target.set(0, 0.2, -1).multiplyScalar(0.001);
    controls.update();
  }
  camera.fov = sky.fov;
  camera.updateProjectionMatrix();
  sky.group = new THREE.Group();
  sky.group.matrixAutoUpdate = false;
  scene.add(sky.group);
  // The ground below the horizon and the horizon's line.
  const ground = new THREE.Mesh(new THREE.SphereGeometry(R * 0.9, 64, 16, 0, Math.PI * 2, Math.PI / 2, Math.PI / 2), new THREE.MeshBasicMaterial({ color: 0x0b0f0c, side: THREE.BackSide }));
  ground.name = 'ground';
  scene.add(ground);
  const ring = new THREE.LineLoop(new THREE.BufferGeometry().setFromPoints([...Array(128)].map((_, k) => new THREE.Vector3(R * 0.89 * Math.sin(k / 64 * Math.PI), 0, -R * 0.89 * Math.cos(k / 64 * Math.PI)))), new THREE.LineBasicMaterial({ color: 0x3a4a40 }));
  scene.add(ring);
  if (!sky.chart || sky.chart.address !== s.address || sky.on !== when.on) load(s);
  else build(s);
  drawn.tick = (dt) => {
    if (!sky.playing) return false;
    sky.hour = (sky.hour + dt * 1.5) % 24;
    place(s);
    updateSkyPanel(s);
    return true;
  };
  canvas.onwheel = (e) => {
    if (state.scene !== s) { canvas.onwheel = null; return; }
    sky.fov = Math.min(100, Math.max(8, sky.fov * (e.deltaY > 0 ? 1.08 : 1 / 1.08)));
    camera.fov = sky.fov;
    camera.updateProjectionMatrix();
    redraw();
  };
}

// Ask for the sky on the date `on`, and draw it.
const load = (s, on = when.on) => goTo(on, (d) => api(`/api/sky?at=${q(s.address)}&on=${q(d)}`), (chart) => {
  if (chart) { chart.address = s.address; sky.chart = chart; }
  sky.on = when.on;
  if (state.scene === s) { if (chart) drawSky(s, false); panel(s); }
});

// Draw the chart in the sky's frame, then turn it to the place and hour.
function build(s) {
  const c = sky.chart, g = sky.group;
  const glow = new THREE.SphereGeometry(R * 1.02, 96, 48);
  const pos = glow.attributes.position, uv = glow.attributes.uv;
  for (let k = 0; k < pos.count; k++) {
    const p = radec(360 * (1 - uv.getX(k)), 180 * uv.getY(k) - 90, R * 1.02);
    pos.setXYZ(k, p.x, p.y, p.z);
  }
  const glowMat = new THREE.MeshBasicMaterial({ map: texture(`/api/skyglow?at=${q(s.address)}${s.stamp ? `&v=${s.stamp}` : ''}`), side: THREE.DoubleSide, transparent: true, blending: THREE.AdditiveBlending, depthWrite: false });
  const glowMesh = new THREE.Mesh(glow, glowMat);
  glowMesh.name = 'glow';
  g.add(glowMesh);
  sky.layers = [glowMat];
  // Stars, in bands of brightness.
  for (const [lo, hi, size] of BANDS) {
    const p = [], col = [], idx = [];
    for (let i = 0; i < c.stars.length; i += 4) {
      const v = c.stars[i + 2];
      if (v < lo || v >= hi) continue;
      const at = radec(c.stars[i], c.stars[i + 1]);
      p.push(at.x, at.y, at.z);
      const f = Math.min(1, Math.max(0.35, 1.1 - 0.12 * Math.max(0, v - 1)));
      col.push(...starColour(c.stars[i + 3]).map((x) => x * f));
      idx.push(i / 4);
    }
    if (!idx.length) continue;
    const geo = new THREE.BufferGeometry();
    geo.setAttribute('position', new THREE.Float32BufferAttribute(p, 3));
    geo.setAttribute('color', new THREE.Float32BufferAttribute(col, 3));
    const mat = new THREE.PointsMaterial({ size, sizeAttenuation: false, vertexColors: true, map: DOT, transparent: true, depthWrite: false, blending: THREE.AdditiveBlending });
    const pts = new THREE.Points(geo, mat);
    pts.name = `stars ${lo}`;
    g.add(pts);
    sky.layers.push(mat);
    const name = (k) => c.named.find(([i]) => i === idx[k])?.[1];
    drawn.pickables.push({ object: pts, pick: () => {}, label: (k) => `${name(k) || 'a star'} · magnitude ${c.stars[4 * idx[k] + 2].toFixed(1)}` });
  }
  // Constellations' lines.
  const segs = c.figures.flatMap((f) => f.lines.flatMap(([a, b]) => [radec(a[0], a[1], R * 0.99), radec(b[0], b[1], R * 0.99)]));
  const lines = new THREE.LineSegments(new THREE.BufferGeometry().setFromPoints(segs), new THREE.LineBasicMaterial({ color: 0x4a6aa8, transparent: true, opacity: 0.55, depthWrite: false }));
  lines.name = 'constellations';
  lines.visible = sky.lines;
  g.add(lines);
  sky.layers.push(lines.material);
  // Galaxies, nebulae and clusters: faint patches as wide as they are.
  for (const d of c.deep) {
    // As faint as it is: a fourth-magnitude patch plain, a ninth barely there.
    const faint = d.v === null ? 0.35 : Math.min(0.45, Math.max(0.05, 0.45 * 10 ** (-0.4 * (d.v - 4))));
    const m = sprite(DOT, DEEP_COLOUR[d.kind] || [200, 200, 200], Math.max(0.5, 2 * R * Math.tan(Math.max(d.radius_deg, 0.15) * RAD)), radec(d.ra_deg, d.dec_deg, R * 0.995), { attenuate: true, parent: g, opacity: faint, blending: d.kind === 'dark' ? THREE.NormalBlending : THREE.AdditiveBlending });
    m.name = 'deep';
    m.visible = sky.deep;
    m.material.userData.opacity = faint;
    sky.layers.push(m.material);
    drawn.pickables.push({ object: m, go: () => {}, label: `${d.name} · ${d.kind.replace('_', ' ')}${d.v === null ? '' : `, magnitude ${d.v.toFixed(1)}`}` });
  }
  // The system's stars, planets and moons on the day.
  for (const b of c.bodies) {
    const sun = b.kind === 'sun';
    const col = starColour(b.temperature_k).map((x) => Math.round(255 * x));
    const size = sun ? 0.09 : b.kind === 'moon' ? Math.min(0.06, Math.max(0.018, 0.01 * (2 - b.v))) : Math.min(0.03, Math.max(0.012, 0.006 * (4 - b.v)));
    const m = sprite(DOT, sun ? [255, 250, 230] : col, size, radec(b.ra_deg, b.dec_deg, R * 0.98), { parent: g, blending: THREE.AdditiveBlending });
    m.name = b.kind;
    drawn.pickables.push({ object: m, go: () => {}, label: `${b.name} · ${b.kind}${b.lit === null ? '' : `, ${Math.round(100 * b.lit)}% lit`} · magnitude ${b.v.toFixed(1)}` });
  }
  place(s);
}

// Turn the sky to the place and hour, wash it with daylight, and label what is up.
function place(s) {
  const c = sky.chart;
  if (!c || !sky.group) return;
  const sun = c.bodies.find((b) => b.kind === 'sun');
  // The Sun's hour angle: a half turn at local noon; for a world locked to its star, its
  // longitude from the point under the star.
  const hourAngle = c.solar_day_h ? (sky.hour / 24) * 360 - 180 : s.place.lon;
  sky.lst = ((sun ? sun.ra_deg : 0) + hourAngle + 360) % 360;
  sky.lat = s.place.lat;
  turn(sky.group.matrix, sky.lat, sky.lst);
  sky.group.matrixWorldNeedsUpdate = true;
  sky.group.updateMatrixWorld(true);
  const where = (ra, dec, r = R) => radec(ra, dec, r).applyMatrix4(sky.group.matrix);
  sky.sunAlt = sun ? altaz(where(sun.ra_deg, sun.dec_deg)).alt : -90;
  // Night when the Sun is 18° down; day once it is up.
  const night = Math.min(1, Math.max(0, (-sky.sunAlt - 0) / 18));
  const day = Math.min(1, Math.max(0, (sky.sunAlt + 6) / 12));
  drawn.scene.background = new THREE.Color().setRGB(0.01 + 0.3 * day + 0.06 * (1 - night), 0.015 + 0.5 * day + 0.09 * (1 - night), 0.03 + 0.8 * day + 0.16 * (1 - night), THREE.SRGBColorSpace);
  for (const m of sky.layers) m.opacity = (m.userData.opacity ?? (m.type === 'LineBasicMaterial' ? 0.55 : 1)) * Math.max(0.03, night);
  // Labels: the compass round the horizon, bright named stars, the system's bodies, and
  // constellations' names, where they are above the horizon.
  drawn.labels = [];
  for (let k = 0; k < 8; k++) drawn.labels.push({ position: new THREE.Vector3(R * 0.85 * Math.sin(k * Math.PI / 4), 0.6, -R * 0.85 * Math.cos(k * Math.PI / 4)), text: COMPASS[k * 2], cls: 'compass' });
  const up = (p, text, cls) => { if (altaz(p).alt > 0) drawn.labels.push({ position: p, text, cls }); };
  if (sky.names) {
    for (const [i, name] of c.named) up(where(c.stars[4 * i], c.stars[4 * i + 1]), name, 'dim');
    if (sky.lines) for (const f of c.figures) {
      if (f.lines.length < 3) continue;
      const mid = f.lines.flat().reduce((acc, [ra, dec]) => acc.add(radec(ra, dec, 1)), new THREE.Vector3()).normalize().multiplyScalar(R);
      up(mid.applyMatrix4(sky.group.matrix), f.name, 'figure');
    }
  }
  for (const b of c.bodies) up(where(b.ra_deg, b.dec_deg), b.name, b.kind === 'sun' ? 'sun' : '');
  redraw();
}

const fmtHour = (h) => `${String(Math.floor(h)).padStart(2, '0')}:${String(Math.floor((h % 1) * 60)).padStart(2, '0')}`;

function skyDynamic(s, c) {
  const where = (b) => altaz(radec(b.ra_deg, b.dec_deg).applyMatrix4(sky.group.matrix));
  const above = c.bodies.filter((b) => b.kind !== 'sun').map((b) => ({ b, at: where(b) })).filter((x) => x.at.alt > 0);
  const light = sky.sunAlt > 0 ? 'day' : sky.sunAlt > -6 ? 'civil twilight' : sky.sunAlt > -12 ? 'nautical twilight' : sky.sunAlt > -18 ? 'astronomical twilight' : 'night';
  const compass = (az) => COMPASS[Math.round(az / 22.5) % 16];
  const timeText = c.solar_day_h ? `${fmtHour(sky.hour)} of a ${c.solar_day_h.toFixed(1)} h day` : 'none: it keeps one face to its star';
  const sunText = `${Math.abs(sky.sunAlt).toFixed(0)}° ${sky.sunAlt >= 0 ? 'up' : 'down'}: ${light}`;
  const aboveHtml = above.length ? `<h3>Up now</h3><dl>${above.map(({ b, at }) => `<dt>${esc(b.name)}</dt><dd>${esc(b.kind)}, ${at.alt.toFixed(0)}° up in the ${compass(at.az)}${b.lit === null ? '' : `, ${Math.round(100 * b.lit)}% lit`}</dd>`).join('')}</dl>` : '';
  return { timeText, sunText, aboveHtml };
}

function updateSkyPanel(s) {
  const c = sky.chart && sky.chart.address === s.address ? sky.chart : null;
  if (!c || !$('sky-time')) return;
  const { timeText, sunText, aboveHtml } = skyDynamic(s, c);
  $('sky-time').textContent = timeText;
  $('sky-sun').textContent = sunText;
  if ($('hour')) $('hour').value = String(sky.hour);
  if ($('sky-above')) $('sky-above').innerHTML = aboveHtml;
}

function skyPanel(s) {
  const c = sky.chart && sky.chart.address === s.address ? sky.chart : null;
  const p = $('panel');
  const head = `<h2>The sky of ${esc(s.name)}</h2><div class="sub">from ${esc(degrees(s.place.lat, s.place.lon))}</div>`;
  if (!c) { p.innerHTML = head + `<div class="note">${when.why ? esc(when.why) : 'working out the sky…'}</div>`; return; }
  const { timeText, sunText, aboveHtml } = skyDynamic(s, c);
  p.innerHTML = head + dateBox(c.when) +
    `<dl><dt>Local time</dt><dd id="sky-time">${esc(timeText)}</dd>` +
    `<dt>Sun</dt><dd id="sky-sun">${esc(sunText)}</dd>` +
    `<dt>Stars</dt><dd>${(c.stars.length / 4).toLocaleString()} to the naked eye</dd></dl>` +
    (c.solar_day_h ? `<div class="row"><input id="hour" type="range" min="0" max="24" step="0.05" value="${sky.hour}" aria-label="Local time"><button id="play" class="${sky.playing ? 'on' : ''}">${sky.playing ? 'Pause' : 'Play'}</button></div>` : '') +
    `<div class="row"><button data-show="lines" class="${sky.lines ? 'on' : ''}">Constellations</button><button data-show="names" class="${sky.names ? 'on' : ''}">Names</button><button data-show="deep" class="${sky.deep ? 'on' : ''}">Deep sky</button></div>` +
    `<div id="sky-above">${aboveHtml}</div>` +
    `<div class="row"><button id="globe">Back to the globe</button>${s.layers.includes('precipitation') ? '<button id="weatherhere">Weather here</button>' : ''}</div><div class="note">Drag to look around, scroll to zoom. The stars are its galaxy's around its system, at their places in its own sky.</div><div class="hint">Keys: space plays the hours, ← → half an hour, [ ] a day, Esc back.</div>`;
  if ($('hour')) $('hour').oninput = (e) => { sky.hour = Number(e.target.value); place(s); updateSkyPanel(s); };
  if ($('play')) $('play').onclick = () => { sky.playing = !sky.playing; panel(s); redraw(); };
  wireDates(c.when, (on) => load(s, on), () => panel(s));
  if ($('weatherhere')) $('weatherhere').onclick = () => go(s.address, { weather: { lat: s.place.lat, lon: s.place.lon } });
  for (const b of p.querySelectorAll('[data-show]')) {
    b.onclick = () => {
      const k = b.dataset.show;
      sky[k] = !sky[k];
      drawn.scene.traverse((o) => { if ((k === 'lines' && o.name === 'constellations') || (k === 'deep' && o.name === 'deep')) o.visible = sky[k]; });
      place(s);
      panel(s);
    };
  }
  $('globe').onclick = () => go(s.address);
}

// The sky's keys: space plays the hours, ← and → step them by half an hour, [ and ] the days.
function key(e, s) {
  if (e.key === ' ' && sky.chart?.solar_day_h) sky.playing = !sky.playing;
  else if ((e.key === 'ArrowRight' || e.key === 'ArrowLeft') && sky.chart?.solar_day_h) { sky.hour = (sky.hour + (e.key === 'ArrowRight' ? 0.5 : 23.5)) % 24; place(s); }
  else if (e.key === '[' || e.key === ']') { if (sky.chart) load(s, stepped(sky.chart.when, e.key === ']' ? 1 : -1)); }
  else return false;
  panel(s);
  redraw();
  return true;
}

views.sky = {
  draw: drawSky,
  panel: (s) => { if (!typing()) skyPanel(s); },
  key,
  leave: () => { sky.playing = false; controls.enableZoom = true; canvas.onwheel = null; camera.fov = 55; camera.updateProjectionMatrix(); },
};
// For the page's tests and the browser's console.
window.geoforge.sky = sky;
