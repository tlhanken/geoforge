// A body: a turning globe or a flat map of any of its layers, its fictional deposits pinned,
// and making and generating it.
import { THREE, $, api, aim, camera, controls, drawn, esc, fresh, go, panel, q, renderer, sprite, state, texture, tip, views, DIAMOND } from '/core.js';
import { addRing, facts, head } from '/levels.js';

// Where latitude and longitude lie on the globe (radius `r`) and on the map (4 by 2).
export const onGlobe = (lat, lon, r = 1) => {
  const a = lat * Math.PI / 180, b = lon * Math.PI / 180;
  return new THREE.Vector3(r * Math.cos(a) * Math.cos(b), r * Math.sin(a), -r * Math.cos(a) * Math.sin(b));
};
export const onMap = (lat, lon, z = 0.01) => new THREE.Vector3(lon / 90, lat / 90, z);

// A map's link: no wider than the screen needs, named by the body's stamp so the browser may
// keep it.
export function mapUrl(s, layer, kind = 'texture') {
  const width = Math.min(4096, Math.max(512, Math.round(window.innerWidth * renderer.getPixelRatio())));
  return `/api/${kind}?at=${q(s.address)}&layer=${q(layer)}&width=${s.made ? width : 1024}${s.stamp ? `&v=${s.stamp}` : ''}`;
}

function drawBody(s, reframe) {
  const scene = fresh(10);
  const plain = state.layer === 'appearance';
  scene.add(new THREE.AmbientLight(0xffffff, plain ? 0.25 : 1.6));
  const sun = new THREE.DirectionalLight(0xffffff, plain ? 2.4 : 0.6);
  sun.position.set(5, 2, 4);
  scene.add(sun);
  const map = texture(mapUrl(s, state.layer));
  if (state.flat) {
    scene.add(new THREE.Mesh(new THREE.PlaneGeometry(4, 2), new THREE.MeshBasicMaterial({ map })));
    for (const d of s.deposits) sprite(DIAMOND, d.colour, 0.03, onMap(d.lat, d.lon));
    controls.enableRotate = false;
    if (reframe) { camera.position.set(0, 0, 3.2); controls.target.set(0, 0, 0); controls.update(); }
  } else {
    const m = new THREE.Mesh(new THREE.SphereGeometry(1, 128, 64), new THREE.MeshStandardMaterial({ map, roughness: 1, metalness: 0 }));
    scene.add(m);
    drawn.spinning = m;
    // Fictional deposits, pinned where they are (they turn with the globe).
    for (const d of s.deposits) sprite(DIAMOND, d.colour, 0.03, onGlobe(d.lat, d.lon, 1.01), { parent: m });
    if (s.ring) addRing(s.ring, 1, new THREE.Vector3());
    if (reframe) aim(s.ring && s.ring.icy ? 2.2 : 1.1, [0.0, 0.25, 1.0]);
  }
}

function bodyPanel(s) {
  const p = $('panel');
  const layerOpts = s.layers.map((l) => `<option ${l === state.layer ? 'selected' : ''}>${esc(l)}</option>`).join('');
  const make = s.made
    ? (s.layers.length > 1 ? '' : `<button id="gen">Generate its layers</button>`)
    : `<button id="make">Make this world</button><button id="gen">Make and generate</button>`;
  p.innerHTML = head(s.name, s.address) + facts(s.facts) +
    `<div class="row"><select id="layer">${layerOpts}</select><button id="sphere" class="${state.flat ? '' : 'on'}">Globe</button><button id="flat" class="${state.flat ? 'on' : ''}">Map</button></div>` +
    `<div class="row">${make}</div>` +
    `<div class="note">${s.job && s.job !== 'done' ? `Generating: ${esc(s.job)}` : s.made ? (s.layers.length > 1 ? 'Generated here: every layer can be shown.' : 'Made, not generated yet: true colour is drawn from what it is.') : 'Not made: true colour is drawn from what it is.'}</div>`;
  $('layer').onchange = (e) => { state.layer = e.target.value; views.body.draw(s, false); panel(s); };
  $('sphere').onclick = () => { state.flat = false; views.body.draw(s, true); panel(s); };
  $('flat').onclick = () => { state.flat = true; views.body.draw(s, true); panel(s); };
  if ($('make')) $('make').onclick = () => act('make', s.address);
  if ($('gen')) $('gen').onclick = async () => { await act('generate', s.address); poll(s.address); };
}

async function act(what, address) {
  try { await api(`/api/${what}?at=${q(address)}`, 'POST'); } catch (e) { tip(e.message); }
  go(address, { keepLayer: true, keepView: true });
}

function poll(address) {
  const t = setInterval(async () => {
    if (state.address !== address || state.sky) { clearInterval(t); return; }
    const s = await api(`/api/scene?at=${q(address)}`);
    s.place = state.scene.place;
    state.scene = s;
    panel(s);
    if (!s.job || s.job === 'done' || s.job.startsWith('failed')) clearInterval(t);
  }, 3000);
}

views.body = { draw: drawBody, panel: bodyPanel };
