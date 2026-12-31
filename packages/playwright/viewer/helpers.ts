// Shared steps for the viewer page's tests: the server's answers, links, and what the page
// has drawn. The suite runs against `geoforge-viewer` serving universe 42, its default world
// generated at 256 cells and `exotics.toml` listing one fictional material.
import { expect as base, type Page } from '@playwright/test';

/** Scenes and textures are worked out as they are asked for: give them time. */
export const expect = base.configure({ timeout: 30000 });

export type Start = { universe: string; home: string; focus: string };

export async function start(page: Page): Promise<Start> {
  return (await page.request.get('/api/start')).json();
}

export async function api(page: Page, path: string) {
  const r = await page.request.get(path);
  expect(r.ok(), `${path}: ${r.status()}`).toBe(true);
  return r.json();
}

export const q = (a: string) => encodeURIComponent(a);
export const link = (at: string, stars = false) => `/#at=${q(at)}${stars ? '&stars=1' : ''}`;
export const scene = (page: Page, at: string, stars = false) => api(page, `/api/scene?at=${q(at)}${stars ? '&stars=1' : ''}`);
export const systemOf = (body: string) => body.slice(0, body.lastIndexOf('/'));

/** The made body with a climate: the default world (another test makes a small body the
 * focus). */
export async function climateBody(page: Page) {
  const s = await start(page);
  const sys = await scene(page, systemOf(s.focus));
  for (const b of sys.bodies.filter((x: any) => x.made)) {
    const body = await scene(page, b.address);
    if (body.layers.includes('koppen')) return body;
  }
  throw new Error('no made body with a climate');
}

/** The side panel's fact for `name` (its `dt`), as shown. */
export function fact(page: Page, name: string) {
  return page.locator('#panel dt', { hasText: new RegExp(`^${name.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}$`) }).locator('xpath=following-sibling::dd[1]');
}

/** Open `path` and wait until the panel names `title`. */
export async function open(page: Page, path: string, title: string) {
  await page.goto(path);
  await expect(page.locator('#panel h2')).toHaveText(title);
}

export type Drawn = {
  points: number[];
  pins: number[];
  sprites: { rgb: number[]; fixed: boolean }[];
  loops: number;
  ringGroups: number;
  globes: string[];
  plainGlobes: number;
  maps: string[];
};

/** What the page has drawn: point clouds and lists of pins (their sizes), sprites (colour; fixed size on screen
 * or not), line loops, ring groups, textured globes and flat maps (their textures' links). */
export function drawn(page: Page): Promise<Drawn> {
  return page.evaluate(() => {
    const out = { points: [] as number[], pins: [] as number[], sprites: [] as { rgb: number[]; fixed: boolean }[], loops: 0, ringGroups: 0, globes: [] as string[], plainGlobes: 0, maps: [] as string[] };
    const image = (m: any) => decodeURIComponent(m.map?.image?.src ?? '');
    (window as any).geoforge.scene.traverse((o: any) => {
      if (o.isPoints && o.name === 'pins') out.pins.push(o.geometry.attributes.position.count);
      else if (o.isPoints) out.points.push(o.geometry.attributes.position.count);
      else if (o.isSprite) out.sprites.push({ rgb: [o.material.color.r, o.material.color.g, o.material.color.b].map((c: number) => Math.round(c * 255)), fixed: o.material.sizeAttenuation === false });
      else if (o.isLineLoop) out.loops += 1;
      else if (o.isGroup && o.children.length && o.children.every((c: any) => c.geometry?.type === 'RingGeometry')) out.ringGroups += 1;
      else if (o.isMesh && o.geometry.type === 'SphereGeometry') {
        if (o.material.map) out.globes.push(image(o.material));
        else out.plainGlobes += 1;
      } else if (o.isMesh && o.geometry.type === 'PlaneGeometry') out.maps.push(image(o.material));
    });
    return out;
  });
}

export const same = (a: number[], b: number[]) => a.length === b.length && a.every((x, i) => x === b[i]);
export const coloured = (d: Drawn, rgb: number[]) => d.sprites.filter((s) => same(s.rgb, rgb)).length;

/** Where on the screen the label `text` points (labels sit 8 px right of their point, centred
 * on it). The page redraws its labels every frame, so this reads one in a single step. */
export async function anchor(page: Page, text: string) {
  let at: { x: number; y: number } | null = null;
  await expect
    .poll(async () => {
      at = await page.evaluate((t) => {
        const el = [...document.querySelectorAll('#labels div')].find((d) => d.textContent?.includes(t));
        if (!el) return null;
        const r = el.getBoundingClientRect();
        return { x: r.left - 8, y: r.top + r.height / 2 };
      }, text);
      return at !== null;
    }, { message: `label ${text}` })
    .toBe(true);
  return at!;
}

/** Where a latitude and longitude lie on the screen, the map laid flat. */
export const onScreen = (page: Page, lat: number, lon: number) =>
  page.evaluate(([lat, lon]) => {
    const g = (window as any).geoforge;
    const v = g.camera.position.clone().set(lon / 90, lat / 90, 0).project(g.camera);
    return { x: ((v.x + 1) / 2) * window.innerWidth, y: ((1 - v.y) / 2) * window.innerHeight };
  }, [lat, lon]);
