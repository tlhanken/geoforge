// The levels above a body: the universe's galaxies, a galaxy's stars, the stars around a
// system and a system's bodies, each with its side panel.
import { THREE, $, api, aim, circle, drawn, esc, fresh, go, marker, panel, points, q, redraw, rgb, sprite, state, texture, tip, views, DIAMOND, DOT, RING } from '/core.js';

const HABITABLE = { temperate: [110, 230, 140], habitable: [90, 170, 220] };
const KIND_NAME = { star: 'star', white_dwarf: 'white dwarf', brown_dwarf: 'brown dwarf', neutron_star: 'neutron star', black_hole: 'black hole' };
const NEBULA_COLOUR = { emission: [255, 80, 120], reflection: [100, 150, 255], dark: [120, 95, 70], planetary: [80, 230, 200], supernova_remnant: [255, 150, 170] };
const NEBULA_KIND = { emission: 'emission nebula', reflection: 'reflection nebula', dark: 'dark cloud', planetary: 'planetary nebula', supernova_remnant: 'supernova remnant', globular: 'globular cluster' };

const facts = (rows) => `<dl>${rows.map(([k, v]) => `<dt>${esc(k)}</dt><dd>${esc(v)}</dd>`).join('')}</dl>`;
const head = (title, sub) => `<h2>${esc(title)}</h2><div class="sub">${esc(sub)}</div>`;
export { facts, head };

// ---------------------------------------------------------------- the universe

function drawUniverse(s, reframe) {
  fresh(s.radius_mpc);
  const pos = [], col = [];
  for (const g of s.galaxies) {
    pos.push(...g.position_mpc);
    const c = rgb(g.colour);
    col.push(c.r, c.g, c.b);
  }
  const p = points(pos, col, s.radius_mpc * 0.012, { opacity: 0.9 });
  for (const g of s.galaxies) {
    if (g.home || g.stellar_msun > 2e10) marker(new THREE.Vector3(...g.position_mpc), g.colour, s.radius_mpc * (g.home ? 0.05 : 0.03), g.home ? `${g.name} (home)` : g.name, g.address ? () => go(g.address) : null, { dim: !g.home });
  }
  drawn.pickables.push({ object: p, pick: (i) => s.galaxies[i].address && go(s.galaxies[i].address), label: (i) => `${s.galaxies[i].name} · ${s.galaxies[i].kind} · ${s.galaxies[i].stellar_msun.toExponential(1)} M☉${s.galaxies[i].active ? ' · ' + s.galaxies[i].active : ''}` });
  // Active nuclei ringed: violet for Seyferts and quasars, dim for LINERs.
  for (const g of s.galaxies.filter((x) => x.active && !/LINER/.test(x.active))) sprite(RING, [200, 140, 255], /quasar/.test(g.active) ? 0.04 : 0.025, new THREE.Vector3(...g.position_mpc));
  if (reframe) aim(s.radius_mpc * 0.6);
}

function universePanel(s) {
  const active = (re) => s.galaxies.filter((g) => g.active && re.test(g.active)).length;
  $('panel').innerHTML = head(s.name, s.address) + facts([['Galaxies shown', `${s.galaxies.length} within ${s.radius_mpc} Mpc`], ['Active nuclei', `${active(/quasar/)} quasars, ${active(/Seyfert/)} Seyferts, ${active(/LINER/)} LINERs`], ['Pick', 'a galaxy to go in']]) +
    `<div class="note">Ringed in <span style="color:#c88cff">violet</span>: galaxies with a Seyfert nucleus or a quasar.</div>`;
}

// ---------------------------------------------------------------- a galaxy

function drawGalaxy(s, reframe) {
  fresh(s.radius_kpc);
  const cloud = (flat, bright, size) => {
    const pos = new Float32Array(flat.length / 2), col = new Float32Array(flat.length / 2);
    for (let i = 0, k = 0; i < flat.length; i += 6, k += 3) {
      pos[k] = flat[i]; pos[k + 1] = flat[i + 2]; pos[k + 2] = -flat[i + 1];
      col[k] = flat[i + 3] * bright; col[k + 1] = flat[i + 4] * bright; col[k + 2] = flat[i + 5] * bright;
    }
    points(pos, col, s.radius_kpc * size, { opacity: 0.85 });
  };
  cloud(s.cloud, 0.45, 0.006);
  cloud(s.young, 0.9, 0.009);
  // Systems made close together share one mark: within a tenth of a kiloparsec.
  const groups = [];
  for (const sys of s.systems) {
    const p = new THREE.Vector3(sys.position_kpc[0], sys.position_kpc[2], -sys.position_kpc[1]);
    const g = groups.find((x) => x.p.distanceTo(p) < 0.1);
    if (g) g.names.push(sys.name); else groups.push({ p, names: [sys.name], address: sys.address });
  }
  for (const g of groups) marker(g.p, [255, 230, 120], s.radius_kpc * 0.04, g.names.join(', '), () => go(g.address, { stars: true }));
  // Globular clusters: warm points, each telling about itself.
  for (const c of s.globulars) {
    const m = sprite(DOT, [255, 215, 150], s.radius_kpc * 0.012, new THREE.Vector3(c.position_kpc[0], c.position_kpc[2], -c.position_kpc[1]), { attenuate: true, blending: THREE.AdditiveBlending });
    drawn.pickables.push({ object: m, go: () => showNebula(s, c), label: `${c.name} · globular cluster` });
  }
  // The centre's black hole.
  const hole = sprite(RING, [255, 170, 90], 0.03, new THREE.Vector3());
  drawn.pickables.push({ object: hole, go: () => {}, label: `Centre: ${s.centre}` });
  if (reframe) aim(s.radius_kpc * 0.6, [0.15, 1.0, 0.35]);
  markNebulae(s);
}

function galaxyPanel(s) {
  $('panel').innerHTML = head(s.name, s.address) + facts([['Type', s.kind], ['Stars', `${s.stellar_msun.toExponential(2)} M☉`], ['Disk to', `${s.radius_kpc.toFixed(1)} kpc`], ['Centre', s.centre], ['Globular clusters', String(s.globulars.length)]]) +
    (s.nebulae ? facts([['Nebulae', `${s.nebulae.length} within ${Math.round(3000 * 3.2616).toLocaleString()} ly of the home star`]]) : '') +
    `<div class="note">Gold marks: systems made here (or the default star). Pick one to see the stars around it. Round the home star, nebulae glow by kind: <span style="color:#ff5078">emission</span>, <span style="color:#6496ff">reflection</span>, <span style="color:#50e6c8">planetary</span>, <span style="color:#ff96aa">supernova remnants</span>, <span style="color:#a08060">dark clouds</span>.</div>`;
}

// ---------------------------------------------------------------- nebulae

// Fetch the nebulae round the scene (a galaxy's home star, or a system) and draw them: in a
// galaxy as glows by kind; round a system as thin spheres where they reach into the view, and as
// glows behind the stars where they do not.
async function markNebulae(s) {
  let found;
  try { found = await api(`/api/nebulae?at=${q(s.address)}`); } catch (e) { return; }
  if (state.scene !== s) return;
  s.nebulae = found;
  for (const n of found) {
    const c = NEBULA_COLOUR[n.kind];
    const label = `${n.name} · ${NEBULA_KIND[n.kind]}${n.materials.length ? ' · ' + n.materials.join(', ') + ' (fictional)' : ''}`;
    if (s.level === 'galaxy') {
      const dark = n.kind === 'dark';
      const m = sprite(DOT, c, s.radius_kpc * 0.008 + 4 * n.radius_pc / 1000, new THREE.Vector3(n.position_kpc[0], n.position_kpc[2], -n.position_kpc[1]), { attenuate: true, opacity: dark ? 0.5 : 0.9, blending: dark ? THREE.NormalBlending : THREE.AdditiveBlending });
      drawn.pickables.push({ object: m, go: () => showNebula(s, n), label });
    } else if (n.distance_pc - n.radius_pc <= s.radius_pc) {
      const p = new THREE.Vector3(n.offset_pc[0], n.offset_pc[2], -n.offset_pc[1]);
      const m = new THREE.Mesh(new THREE.SphereGeometry(n.radius_pc, 32, 16), new THREE.MeshBasicMaterial({ color: rgb(c), transparent: true, opacity: 0.07, depthWrite: false, side: THREE.DoubleSide }));
      m.position.copy(p);
      drawn.scene.add(m);
      drawn.labels.push({ position: p, text: n.name, dim: true });
    } else {
      // Farther off it stands behind the stars, as wide as it looks from the middle of them.
      const far = 8 * s.radius_pc, dark = n.kind === 'dark';
      const at = new THREE.Vector3(n.offset_pc[0], n.offset_pc[2], -n.offset_pc[1]).setLength(far);
      const m = sprite(DOT, c, far * Math.max(0.03, 3 * n.radius_pc / n.distance_pc), at, { attenuate: true, opacity: dark ? 0.3 : 0.4, blending: dark ? THREE.NormalBlending : THREE.AdditiveBlending });
      m.renderOrder = -1;
      drawn.pickables.push({ object: m, go: () => showNebula(s, n), label });
    }
  }
  redraw();
  panel(s);
}

// Tell about nebula `n` in the side panel, until the scene changes or Back is pressed.
function showNebula(s, n) {
  s.picked = n;
  panel(s);
}

function nebulaPanel(s) {
  const n = s.picked;
  const note = n.kind === 'globular' ? 'Its light and place are drawn; its stars are not yet generated one by one.' : 'Nebulae are not places of their own: each is named by the stars or cloud that make it.';
  $('panel').innerHTML = head(n.name, NEBULA_KIND[n.kind]) + facts([...n.facts, ['Distance', `${Math.round(n.distance_pc * 3.2616).toLocaleString()} ly from ${s.level === 'galaxy' ? 'the home star' : 'here'}`]]) +
    `<div class="row">${n.star ? '<button id="nebstar">Its star</button>' : ''}<button id="back">Back</button></div><div class="note">${note}</div>`;
  if ($('nebstar')) $('nebstar').onclick = () => go(n.star, { stars: true });
  $('back').onclick = () => { s.picked = null; panel(s); };
}

// The nebulae listed round a stars scene: the nearest few, each a link that tells about it.
const listed = (s) => (s.nebulae || []).filter((n) => n.kind !== 'dark' || n.distance_pc < 200).slice(0, 6);
function nebulaList(s) {
  const near = listed(s);
  if (!near.length) return '';
  return `<h3>Nebulae within ${Math.round(500 * 3.2616)} ly</h3><ul class="finds">${near.map((n, i) => `<li><a href="#" data-neb="${i}">${esc(n.name)}</a>: ${esc(NEBULA_KIND[n.kind])}, ${Math.round(n.distance_pc * 3.2616)} ly</li>`).join('')}</ul>`;
}

// ---------------------------------------------------------------- the stars around a system

const flip = (p) => new THREE.Vector3(p[0], p[2], -p[1]);

function drawStars(s, reframe) {
  fresh(s.radius_pc);
  const label = (st) => `${st.name} · ${st.kind === 'star' ? st.spectral : KIND_NAME[st.kind]} · ${(Math.hypot(...st.position_pc) * 3.2616).toFixed(1)} ly`;
  const layer = (keep, size) => {
    const idx = s.stars.map((st, i) => i).filter((i) => keep(s.stars[i]));
    if (!idx.length) return;
    const pos = [], col = [];
    for (const i of idx) {
      const st = s.stars[i];
      pos.push(st.position_pc[0], st.position_pc[2], -st.position_pc[1]);
      const f = st.absolute_v === null ? 1 : Math.max(0.25, Math.min(1, 1.2 - (st.absolute_v - 2) / 14));
      const c = rgb(st.colour);
      col.push(c.r * f, c.g * f, c.b * f);
    }
    const p = points(pos, col, s.radius_pc * size);
    drawn.pickables.push({ object: p, pick: (k) => go(s.stars[idx[k]].address), label: (k) => label(s.stars[idx[k]]) });
  };
  // Shining stars in three sizes by brightness: the bright few, the Sun-like, the dim many.
  const lit = (st) => st.kind === 'star' || st.kind === 'white_dwarf';
  layer((st) => lit(st) && st.absolute_v < 2, 0.05);
  layer((st) => lit(st) && st.absolute_v >= 2 && st.absolute_v < 8, 0.025);
  layer((st) => lit(st) && st.absolute_v >= 8, 0.012);
  // Brown dwarfs and neutron stars small, in their own colours; black holes as a violet ring.
  layer((st) => st.kind === 'brown_dwarf', 0.01);
  layer((st) => st.kind === 'neutron_star', 0.014);
  for (const st of s.stars.filter((x) => x.kind === 'black_hole')) {
    const m = sprite(RING, st.colour, 0.018, flip(st.position_pc));
    drawn.pickables.push({ object: m, go: () => go(st.address), label: label(st) });
  }
  for (const st of s.stars) {
    if (st.centre || st.made || (st.absolute_v !== null && st.absolute_v < 3)) marker(flip(st.position_pc), st.centre ? [255, 240, 160] : st.colour, s.radius_pc * (st.centre ? 0.08 : 0.04), st.name, () => go(st.address), { dim: !st.centre && !st.made });
  }
  // A ring at the centre's plane, for scale: 10 light-years.
  drawn.scene.add(new THREE.LineLoop(circle(10 / 3.2616, 96), new THREE.LineBasicMaterial({ color: 0x26304a })));
  if (reframe) aim(s.radius_pc * 0.35);
  markHabitable(s);
  markExotics(s);
  markNebulae(s);
}

// Diamond the systems holding a fictional material (in its colour), once the server has
// worked them out; nothing if the universe lists none.
async function markExotics(s) {
  let found;
  try { found = await api(`/api/exotics?at=${q(s.address)}`); } catch (e) { return; }
  if (state.scene !== s) return;
  s.exotics = found;
  const colour = new Map((found.materials || []).map((m) => [m.name, m.colour]));
  for (const h of found.systems || []) {
    const st = s.stars.find((x) => x.address === h.address);
    if (!st) continue;
    const m = sprite(DIAMOND, colour.get(h.materials[0]) || [190, 110, 255], 0.036, flip(st.position_pc));
    drawn.pickables.push({ object: m, go: () => go(st.address), label: `${st.name} · ${h.materials.join(', ')} (fictional)` });
  }
  redraw();
  panel(s);
}

// The systems with open water round a stars scene, each with how far it is: any temperate ones, which
// are few, before the rest, and the nearest first.
function habitable(s, found) {
  const stars = new Map(s.stars.map((st) => [st.address, st]));
  return found
    .map((h) => ({ ...stars.get(h.address), temperate: h.habitability === 'temperate' }))
    .filter((st) => st.position_pc && !st.centre)
    .map((st) => ({ ...st, ly: Math.hypot(...st.position_pc) * 3.2616 }))
    .sort((a, b) => b.temperate - a.temperate || a.ly - b.ly);
}

// Go to the first such system not yet been to, so that asking again leads on.
const been = new Set();
async function nextHabitable(address) {
  tip('Looking for the next habitable world…');
  try {
    const [s, found] = await Promise.all([api(`/api/scene?at=${q(address)}&stars=1`), api(`/api/habitable?at=${q(address)}`)]);
    if (state.address !== address) return;
    been.add(s.stars.find((st) => st.centre)?.address);
    const next = habitable(s, found).find((st) => !been.has(st.address));
    if (!next) { tip(`No other habitable world within ${(s.radius_pc * 3.2616).toFixed(0)} ly that you have not been to`); return; }
    await go(next.address);
    tip(`${next.name}, ${next.ly.toFixed(1)} ly on: ${next.temperate ? 'temperate, like Earth' : 'open water, but colder or hotter than Earth'}`);
  } catch (e) { tip(e.message); }
}
const NEXT = '<button id="next" title="A temperate world near here, or else the nearest with open water, that you have not been to">Next habitable world</button>';

// Circle the systems with a world of open water (green: temperate, like Earth; blue: water
// open somewhere), once the server has worked them out.
async function markHabitable(s) {
  let found;
  try { found = await api(`/api/habitable?at=${q(s.address)}`); } catch (e) { return; }
  if (state.scene !== s) return;
  s.habitable = found;
  for (const h of found) {
    const st = s.stars.find((x) => x.address === h.address);
    if (!st) continue;
    const p = flip(st.position_pc);
    const m = sprite(RING, HABITABLE[h.habitability], h.habitability === 'temperate' ? 0.045 : 0.028, p);
    drawn.pickables.push({ object: m, go: () => go(st.address), label: `${st.name} · ${h.habitability} world` });
    if (h.habitability === 'temperate' && !st.centre) drawn.labels.push({ position: p, text: `${st.name} ✓` });
  }
  redraw();
  panel(s);
}

// The stars panel's rows for fictional materials: how many systems hold each, or the fault
// in exotics.toml.
function exoticRows(s) {
  const x = s.exotics;
  if (!x) return [];
  if (x.error) return [['Fictional', x.error]];
  return (x.materials || []).map((m) => [m.name, x.systems.filter((h) => h.materials.includes(m.name)).length]).filter(([, n]) => n > 0).map(([name, n]) => [`${name} (fictional)`, `${n} systems ◇`]);
}

function starsPanel(s) {
  const n = (k) => (s.habitable ? String(s.habitable.filter((h) => h.habitability === k).length) : '…');
  const count = (k) => s.stars.filter((st) => st.kind === k).length;
  const near = habitable(s, s.habitable || []).slice(0, 5);
  const p = $('panel');
  p.innerHTML = head('Neighbourhood', s.address) + facts([['Systems', `${s.stars.length} within ${(s.radius_pc * 3.2616).toFixed(0)} ly`], ['Of them', `${count('brown_dwarf')} brown dwarfs, ${count('white_dwarf')} white dwarfs, ${count('neutron_star')} neutron stars, ${count('black_hole')} black holes`], ['Temperate', n('temperate')], ['Open water', n('habitable')], ...exoticRows(s), ['Ring', '10 light-years']]) +
    (near.length ? `<h3>Habitable worlds near</h3><ul class="finds">${near.map((st, i) => `<li><a href="#" data-near="${i}">${esc(st.name)}</a>: ${st.temperate ? 'temperate' : 'open water'}, ${st.ly.toFixed(1)} ly</li>`).join('')}</ul>` : '') +
    nebulaList(s) +
    `<div class="row"><button id="tosys">Open this system</button>${NEXT}</div><div class="note">Pick any star to open its system: it is generated as you look. Circled: systems with a world of open water, <span style="color:#6ee68c">green</span> temperate like Earth, <span style="color:#5aaadc">blue</span> colder or hotter.</div>`;
  $('tosys').onclick = () => go(s.address);
  $('next').onclick = () => nextHabitable(s.address);
  for (const a of p.querySelectorAll('[data-near]')) a.onclick = (e) => { e.preventDefault(); go(near[Number(a.dataset.near)].address); };
  for (const a of p.querySelectorAll('[data-neb]')) a.onclick = (e) => { e.preventDefault(); showNebula(s, listed(s)[Number(a.dataset.neb)]); };
}

// ---------------------------------------------------------------- a system

// Distances in a system are squeezed so inner and outer worlds both show: a planet at a AU
// is drawn at 12·√a; moons on rings just outside their planet.
const squeeze = (v) => { const d = Math.hypot(...v); return d > 0 ? v.map((x) => (x / d) * 12 * Math.sqrt(d)) : [0, 0, 0]; };
const toScene = (v) => new THREE.Vector3(v[0], v[2], -v[1]);

function drawSystem(s, reframe) {
  // Bodies are drawn far larger than they are, in proportion to the system's size.
  let extent = 4;
  for (const b of s.bodies) if (!s.bodies.some((x) => x.key === b.parent)) extent = Math.max(extent, Math.hypot(...squeeze(b.position_au)));
  const scale = Math.max(1, extent / 40);
  const bodySize = (km) => scale * Math.max(0.25, 0.6 * Math.cbrt(km / 6371));
  const scene = fresh(60);
  scene.add(new THREE.AmbientLight(0xffffff, 0.08));
  const where = new Map();
  for (const st of s.stars) {
    const p = toScene(squeeze(st.position_au));
    where.set(st.key, p);
    const r = scale * Math.max(0.6, 0.6 * Math.cbrt(st.radius_solar));
    // A black hole is a dark disc in a ring of bent light; it lights nothing.
    const dark = st.kind === 'black_hole';
    const m = new THREE.Mesh(new THREE.SphereGeometry(r, 32, 16), new THREE.MeshBasicMaterial({ color: dark ? 0x000000 : rgb(st.colour) }));
    m.position.copy(p);
    scene.add(m);
    marker(p, st.colour, r * 7, st.name, null);
    if (dark) sprite(RING, st.colour, r * 3.2, p, { attenuate: true });
    else {
      const sun = new THREE.PointLight(rgb(st.colour), st.kind === 'neutron_star' || st.kind === 'brown_dwarf' ? 0.6 : 2.5, 0, 0);
      sun.position.copy(p);
      scene.add(sun);
    }
    // A pulsar's two beams sweep out from its magnetic poles.
    if (st.kind === 'neutron_star' && st.notes.some((n) => /pulsar|magnetar/.test(n))) {
      for (const sgn of [1, -1]) {
        const beam = new THREE.Mesh(new THREE.ConeGeometry(r * 1.2, r * 14, 16, 1, true), new THREE.MeshBasicMaterial({ color: 0x9fc4ff, transparent: true, opacity: 0.25, side: THREE.DoubleSide, depthWrite: false }));
        beam.position.copy(p).add(new THREE.Vector3(0, sgn * r * 7, 0).applyAxisAngle(new THREE.Vector3(0, 0, 1), 0.4));
        beam.rotation.z = 0.4 + (sgn > 0 ? Math.PI : 0);
        scene.add(beam);
      }
    }
  }
  // Bodies around stars first (their places), then moons around them.
  const around = (b) => s.bodies.find((x) => x.key === b.parent);
  for (const b of s.bodies) {
    if (around(b)) continue;
    const pk = where.get(b.parent) || new THREE.Vector3();
    const p = toScene(squeeze(b.position_au.map((v, k) => v - (s.stars.find((x) => x.key === b.parent)?.position_au[k] ?? 0)))).add(pk);
    where.set(b.key, p);
    extent = Math.max(extent, p.length());
    if (b.orbit_au.length) scene.add(new THREE.LineLoop(new THREE.BufferGeometry().setFromPoints(b.orbit_au.map((v) => toScene(squeeze(v)).add(pk))), new THREE.LineBasicMaterial({ color: b.focus ? 0x5a7ad0 : 0x26304a })));
  }
  const moonIndex = new Map();
  for (const b of s.bodies) {
    const parent = around(b);
    if (!parent) continue;
    const pp = where.get(parent.key) || new THREE.Vector3();
    const k = (moonIndex.get(parent.key) || 0) + 1;
    moonIndex.set(parent.key, k);
    const r = bodySize(parent.radius_km) * (1.8 + 0.7 * k);
    const a = Math.atan2(b.position_au[1] - parent.position_au[1], b.position_au[0] - parent.position_au[0]);
    where.set(b.key, pp.clone().add(new THREE.Vector3(r * Math.cos(a), 0, -r * Math.sin(a))));
    const ring = new THREE.LineLoop(circle(r, 64), new THREE.LineBasicMaterial({ color: 0x1c2438 }));
    ring.position.copy(pp);
    scene.add(ring);
  }
  for (const b of s.bodies) {
    const p = where.get(b.key);
    const size = bodySize(b.radius_km) * (around(b) ? 0.7 : 1);
    const m = new THREE.Mesh(new THREE.SphereGeometry(size, 32, 16), new THREE.MeshStandardMaterial({ map: texture(`/api/texture?at=${q(b.address)}&layer=appearance&width=256`), roughness: 1, metalness: 0 }));
    m.position.copy(p);
    scene.add(m);
    drawn.pickables.push({ object: m, go: () => go(b.address), label: `${b.name} · ${b.class}${b.made ? ' · made' : ''}` });
    const r = (s.rings || []).find((x) => x.parent === b.key);
    if (r) addRing(r, size, p);
    if (!around(b) || b.made || b.focus || b.habitable) drawn.labels.push({ position: p.clone().add(new THREE.Vector3(0, size, 0)), text: b.name + (b.focus ? ' ★' : '') + (b.habitable === 'temperate' ? ' ✓' : b.habitable ? ' ~' : ''), dim: !b.made && !b.focus && !b.habitable });
  }
  for (const belt of s.belts) {
    if (where.has(belt.parent) && s.bodies.some((b) => b.key === belt.parent)) continue;
    const inner = 12 * Math.sqrt(belt.inner_au), outer = 12 * Math.sqrt(belt.outer_au);
    const m = new THREE.Mesh(new THREE.RingGeometry(inner, Math.max(outer, inner + 0.05), 128), new THREE.MeshBasicMaterial({ color: 0x8a7f6a, transparent: true, opacity: 0.06, side: THREE.DoubleSide, depthWrite: false }));
    m.rotation.x = -Math.PI / 2;
    m.position.copy(where.get(belt.parent) || new THREE.Vector3());
    scene.add(m);
  }
  if (reframe) aim(Math.min(extent, 60) * 0.75, [0.2, 0.7, 0.9]);
}

// A planet's rings around a body drawn `size` across at `at`: in its equator, tilted with it;
// bright ice as opaque as its optical depth makes it, in bands with a gap two thirds out (as
// moons' resonances clear Saturn's Cassini division); faint dust as a whisper.
export function addRing(r, size, at) {
  const group = new THREE.Group();
  const bands = r.icy ? 28 : 1;
  const base = r.icy ? Math.min(0.8, 1 - Math.exp(-2 * r.depth)) : 0.07;
  for (let k = 0; k < bands; k++) {
    const t0 = k / bands, t1 = (k + 1) / bands;
    const wave = r.icy ? 0.55 + 0.45 * Math.sin(k * 2.7 + r.depth * 10) ** 2 : 1;
    const gap = r.icy && Math.abs((t0 + t1) / 2 - 0.66) < 0.025 ? 0.12 : 1;
    const ri = (r.inner_r + (r.outer_r - r.inner_r) * t0) * size, ro = (r.inner_r + (r.outer_r - r.inner_r) * t1) * size;
    group.add(new THREE.Mesh(new THREE.RingGeometry(ri, ro, 160), new THREE.MeshBasicMaterial({ color: r.icy ? 0xd2c3a5 : 0x96785f, transparent: true, opacity: base * wave * gap, side: THREE.DoubleSide, depthWrite: false })));
  }
  group.rotation.x = -Math.PI / 2 + (r.tilt_deg * Math.PI) / 180;
  group.position.copy(at);
  drawn.scene.add(group);
  return group;
}

function systemPanel(s) {
  const star = s.stars[0];
  const what = (st) => (st.kind === 'black_hole' ? 'black hole' : `${st.spectral}, ${Math.round(st.temperature_k)} K`);
  const notes = s.stars.flatMap((st) => st.notes.map((n) => [st.name, n]));
  const p = $('panel');
  p.innerHTML = head(s.name, s.address) + facts([['Star', star ? what(star) : '—'], ...s.stars.slice(1).map((st) => [st.name, what(st)]), ...notes, ...s.belts.filter((b) => b.mix).map((b) => [b.name, `${b.inner_au.toFixed(1)}–${b.outer_au.toFixed(1)} AU: ${b.mix}`]), ['Age', `${s.age_gyr.toFixed(2)} Gyr`], ['Bodies', String(s.bodies.length)]]) +
    (s.exotics.length ? `<h3>Fictional materials</h3><ul class="finds">${s.exotics.map((f, i) => `<li>${f.address ? `<a href="#" data-find="${i}">` : ''}${esc(f.material)}: ${esc(f.place)}${f.address ? '</a>' : ''}</li>`).join('')}</ul>` : '') +
    `<div class="row"><button id="near">Stars around</button>${NEXT}</div><div class="note">Distances are squeezed (√ of AU); moons on rings by their planet. ★ is the system's most Earth-like body; ✓ a temperate world, ~ one with open water but colder or hotter.</div>`;
  $('near').onclick = () => go(s.address, { stars: true });
  $('next').onclick = () => nextHabitable(s.address);
  for (const a of p.querySelectorAll('[data-find]')) a.onclick = (e) => { e.preventDefault(); go(s.exotics[Number(a.dataset.find)].address); };
}

// A picked nebula or cluster takes the panel until Back.
const withPicked = (f) => (s) => (s.picked ? nebulaPanel(s) : f(s));

views.universe = { draw: drawUniverse, panel: universePanel };
views.galaxy = { draw: drawGalaxy, panel: withPicked(galaxyPanel) };
views.stars = { draw: drawStars, panel: withPicked(starsPanel) };
views.system = { draw: drawSystem, panel: systemPanel };
