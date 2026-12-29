// Pure coordinate, globe/map projection, and texture-URL helpers shared across viewer views.
import { THREE, q, renderer } from '/core.js';

export const RAD = Math.PI / 180;

// Where latitude and longitude lie on the globe (radius `r`) and on the map (4 by 2), and back.
export const onGlobe = (lat, lon, r = 1) => {
  const a = lat * RAD, b = lon * RAD;
  return new THREE.Vector3(r * Math.cos(a) * Math.cos(b), r * Math.sin(a), -r * Math.cos(a) * Math.sin(b));
};
export const onMap = (lat, lon, z = 0.01) => new THREE.Vector3(lon / 90, lat / 90, z);
export const fromGlobe = (p) => ({ lat: Math.asin(Math.max(-1, Math.min(1, p.y / p.length()))) / RAD, lon: Math.atan2(-p.z, p.x) / RAD });
export const fromMap = (p) => ({ lat: Math.max(-90, Math.min(90, p.y * 90)), lon: Math.max(-180, Math.min(180, p.x * 90)) });
export const degrees = (lat, lon) => `${Math.abs(lat).toFixed(1)}°${lat >= 0 ? 'N' : 'S'} ${Math.abs(lon).toFixed(1)}°${lon >= 0 ? 'E' : 'W'}`;

// A map's link: no wider than the screen needs, named by the body's stamp so the browser may
// keep it.
export function mapUrl(s, layer, kind = 'texture') {
  const width = Math.min(4096, Math.max(512, Math.round(window.innerWidth * renderer.getPixelRatio())));
  return `/api/${kind}?at=${q(s.address)}&layer=${q(layer)}&width=${s.made ? width : 1024}${s.stamp ? `&v=${s.stamp}` : ''}`;
}
