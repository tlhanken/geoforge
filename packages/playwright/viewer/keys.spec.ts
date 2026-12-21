import { test } from '@playwright/test';
import { climateBody, expect, drawn, link, open, systemOf } from './helpers';

/** The page's state: the map shown, laid flat or not, turning or not. */
const state = (page: any) => page.evaluate(() => {
  const s = (window as any).geoforge.state;
  return { layer: s.layer, flat: s.flat, spin: s.spin };
});

/** How far the body's globe is turned about its axis, in radians. */
const turned = (page: any) => page.evaluate(() => {
  let y = null;
  (window as any).geoforge.scene.traverse((o: any) => { if (o.isMesh && o.geometry.type === 'SphereGeometry' && o.material.map) y = o.rotation.y; });
  return y;
});

test('a generated body first faces its land', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-012'],
}, async ({ page }) => {
  const body = await climateBody(page);
  expect(typeof body.facing).toBe('number');
  await open(page, link(body.address), body.name);
  await expect.poll(() => turned(page)).not.toBeNull();
  // Longitude L faces the camera when the globe is turned by −90° − L (less what it has
  // turned since, slowly).
  const off = (((await turned(page)) - (-90 - body.facing) * Math.PI / 180) % (2 * Math.PI) + 3 * Math.PI) % (2 * Math.PI) - Math.PI;
  expect(Math.abs(off)).toBeLessThan(0.5);
});

test('the arrow keys step through the maps', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-013'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  const names = body.maps.map((m: any) => m.name);
  await page.keyboard.press('ArrowRight');
  await expect(page.locator('#layer')).toHaveValue(names[1]);
  await page.keyboard.press('ArrowLeft');
  await page.keyboard.press('ArrowLeft');
  await expect(page.locator('#layer')).toHaveValue(names[names.length - 1]);
  await expect.poll(async () => (await drawn(page)).globes[0] ?? '').toContain(`layer=${names[names.length - 1]}`);
});

test('G and M choose globe or map', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-014'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  await page.keyboard.press('m');
  await expect.poll(async () => (await drawn(page)).maps.length).toBe(1);
  expect((await state(page)).flat).toBe(true);
  await page.keyboard.press('g');
  await expect.poll(async () => (await drawn(page)).globes.length).toBe(1);
  expect((await drawn(page)).maps.length).toBe(0);
});

test('the globe turns again', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-015'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  expect((await state(page)).spin).toBe(true);
  await page.locator('#spin').click();
  expect((await state(page)).spin).toBe(false);
  await expect(page.locator('#spin')).not.toHaveClass(/on/);
  const still = await turned(page);
  await page.waitForTimeout(500);
  expect(await turned(page)).toBe(still);
  await page.keyboard.press(' ');
  await expect(page.locator('#spin')).toHaveClass(/on/);
  await expect.poll(() => turned(page)).not.toBe(still);
});

test('links carry the map', {
  tag: ['@bloomery:VIEWER-PAGE-NAVIGATION-007'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, `${link(body.address)}&map=koppen&flat=1`, body.name);
  await expect(page.locator('#layer')).toHaveValue('koppen');
  await expect.poll(async () => (await drawn(page)).maps[0] ?? '').toContain('layer=koppen');
  await page.locator('#layer').selectOption('elevation');
  await expect.poll(() => page.evaluate(() => location.hash)).toContain('map=elevation&flat=1');
  await page.keyboard.press('g');
  await expect.poll(() => page.evaluate(() => location.hash)).not.toContain('flat=1');
});

test('Escape goes up a level', {
  tag: ['@bloomery:VIEWER-PAGE-NAVIGATION-008'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  // Not while typing.
  await page.locator('#search').focus();
  await page.keyboard.press('Escape');
  await expect(page.locator('#panel h2')).toHaveText(body.name);
  await page.locator('#search').blur();
  await page.keyboard.press('Escape');
  await expect.poll(() => page.evaluate(() => (window as any).geoforge.state.address)).toBe(systemOf(body.address));
});

test('the page says when a map is on its way', {
  tag: ['@bloomery:VIEWER-PAGE-NAVIGATION-009'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  await expect(page.locator('#busy')).toBeHidden();
  let release = () => {};
  const held = new Promise<void>((r) => { release = r; });
  await page.route('**/api/texture**', async (route: any) => { await held; await route.continue(); });
  await page.locator('#layer').selectOption('elevation');
  await expect(page.locator('#busy')).toHaveText('loading map…');
  await expect(page.locator('#busy')).toBeVisible();
  release();
  await expect(page.locator('#busy')).toBeHidden();
});
