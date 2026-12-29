import { test } from '@playwright/test';
import { expect, link, open, scene, start } from './helpers';

const frames = (page: any) => page.evaluate(() => (window as any).geoforge.frames);
const rafs = (page: any, n: number) =>
  page.evaluate((count: number) => new Promise<void>((resolve) => {
    let left = count;
    const step = () => {
      if (--left <= 0) resolve();
      else requestAnimationFrame(step);
    };
    requestAnimationFrame(step);
  }), n);
const memory = (page: any) => page.evaluate(() => ({ ...(window as any).geoforge.renderer.info.memory }));

test('a frame is drawn only when something changes', {
  tag: ['@bloomery:VIEWER-PAGE-DRAWING-001'],
}, async ({ page }) => {
  const s = await start(page);
  const g = await scene(page, s.home);
  await open(page, link(s.home), g.name);
  // Once the nebulae are in and the camera has settled, nothing is drawn.
  await expect(page.locator('#panel dt', { hasText: 'Nebulae' })).toBeVisible();
  let still = await frames(page);
  await expect.poll(async () => {
    const before = await frames(page);
    await rafs(page, 10);
    const after = await frames(page);
    if (after === before) still = after;
    return after === before;
  }).toBe(true);
  await rafs(page, 20);
  expect(await frames(page)).toBe(still);
  // Turning the view draws.
  await page.mouse.move(400, 400);
  await page.mouse.down();
  await page.mouse.move(520, 430, { steps: 5 });
  await page.mouse.up();
  await expect.poll(() => frames(page)).toBeGreaterThan(still);
});

test('a scene left frees its memory', {
  tag: ['@bloomery:VIEWER-PAGE-DRAWING-002'],
}, async ({ page }) => {
  const s = await start(page);
  const g = await scene(page, s.home);
  const u = await scene(page, s.universe);
  // Moving about within the page, not loading it afresh.
  const to = async (at: string, title: string) => {
    await page.evaluate((h) => { location.hash = h; }, link(at).slice(1));
    await expect(page.locator('#panel h2')).toHaveText(title);
  };
  await open(page, link(s.home), g.name);
  await to(s.universe, u.name);
  const once = await memory(page);
  for (let k = 0; k < 3; k++) {
    await to(s.home, g.name);
    await to(s.universe, u.name);
  }
  const after = await memory(page);
  expect(after.geometries).toBeLessThanOrEqual(once.geometries + 2);
  expect(after.textures).toBeLessThanOrEqual(once.textures + 2);
});
