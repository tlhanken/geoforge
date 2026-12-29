import { test } from '@playwright/test';
import { climateBody, expect, link, open } from './helpers';

/** The sky's state on the page. */
const sky = (page: any) => page.evaluate(() => {
  const k = (window as any).geoforge.sky;
  return { lst: k.lst, sunAlt: k.sunAlt, when: k.chart?.when, chartDay: k.chart?.day, solarDay: k.chart?.solar_day_h, stars: k.chart ? k.chart.stars.length / 4 : 0, opacity: k.layers[1]?.opacity ?? null };
});

/** What the sky has drawn: its stars, lines, glow and ground. */
const drawnSky = (page: any) => page.evaluate(() => {
  const out = { stars: 0, lines: 0, glow: '', ground: false };
  (window as any).geoforge.scene.traverse((o: any) => {
    if (o.isPoints && o.name.startsWith('stars')) out.stars += o.geometry.attributes.position.count;
    else if (o.name === 'constellations') out.lines = o.geometry.attributes.position.count / 2;
    else if (o.name === 'glow') out.glow = decodeURIComponent(o.material.map?.image?.src ?? '');
    else if (o.name === 'ground') out.ground = true;
  });
  return out;
});

/** Open the sky from the middle of the body's globe. */
async function openSky(page: any) {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  await expect.poll(() => page.evaluate(() => { let n = 0; (window as any).geoforge.scene.traverse((o: any) => { if (o.isMesh && o.geometry.type === 'SphereGeometry') n++; }); return n; })).toBeGreaterThan(0);
  const box = page.viewportSize();
  await page.mouse.click(box.width * 0.4, box.height * 0.5);
  await page.locator('#skyhere').click();
  await expect(page.locator('#panel h2')).toHaveText(`The sky of ${body.name}`);
  await expect(page.locator('#hour')).toBeVisible();
  return body;
}

test('the sky stands over a place', {
  tag: ['@bloomery:VIEWER-PAGE-NIGHT-001'],
}, async ({ page }) => {
  test.setTimeout(120000);
  const body = await openSky(page);
  const k = await sky(page);
  await expect.poll(async () => (await drawnSky(page)).stars).toBe(k.stars);
  await expect.poll(async () => (await drawnSky(page)).glow).toContain('/api/skyglow');
  const d = await drawnSky(page);
  expect(d.lines).toBeGreaterThan(10);
  expect(d.ground).toBe(true);
  await expect(page.locator('#labels div.compass', { hasText: /^N$/ })).toHaveCount(1);
  await expect(page.locator('#crumbs a.here')).toHaveText('Sky');
  await page.locator('#globe').click();
  await expect(page.locator('#panel h2')).toHaveText(body.name);
  await expect(page.locator('#layer')).toBeVisible();
});

test('the hour turns the sky', {
  tag: ['@bloomery:VIEWER-PAGE-NIGHT-002'],
}, async ({ page }) => {
  test.setTimeout(120000);
  await openSky(page);
  await page.locator('#hour').fill('20');
  const a = await sky(page);
  await page.locator('#hour').fill('21');
  const b = await sky(page);
  // An hour of the solar day is a 24th of a turn.
  expect(((b.lst - a.lst + 360) % 360)).toBeCloseTo(15, 3);
});

test('daylight washes the stars out', {
  tag: ['@bloomery:VIEWER-PAGE-NIGHT-003'],
}, async ({ page }) => {
  test.setTimeout(120000);
  await openSky(page);
  await page.locator('#hour').fill('12');
  const noon = await sky(page);
  await page.locator('#hour').fill('0');
  const midnight = await sky(page);
  expect(noon.sunAlt).toBeGreaterThan(0);
  expect(midnight.sunAlt).toBeLessThan(0);
  expect(noon.opacity).toBeLessThan(0.1);
  expect(midnight.opacity).toBeGreaterThan(noon.opacity);
  await expect(page.locator('#panel dd', { hasText: /up: day/ })).toHaveCount(0);
});

test('the day steps', {
  tag: ['@bloomery:VIEWER-PAGE-NIGHT-004'],
}, async ({ page }) => {
  test.setTimeout(120000);
  await openSky(page);
  const before = await page.evaluate(() => (window as any).geoforge.sky.chart.bodies.map((b: any) => b.ra_deg));
  await page.locator('#date [data-step="30"]').click();
  // Thirty of its own days on, not thirty of Earth's.
  await expect.poll(async () => (await sky(page)).when.local.day).toBe(31);
  const k = await sky(page);
  expect(k.chartDay).toBeCloseTo((30 * k.solarDay) / 24, 0);
  const after = await page.evaluate(() => (window as any).geoforge.sky.chart.bodies.map((b: any) => b.ra_deg));
  expect(after).not.toEqual(before);
  await expect(page.locator('#told')).toContainText('Local year 0, day 31');
});

test('keys set the hour and the day', {
  tag: ['@bloomery:VIEWER-PAGE-NIGHT-005'],
}, async ({ page }) => {
  test.setTimeout(120000);
  await openSky(page);
  await page.locator('#hour').fill('20');
  await page.locator('#hour').blur();
  await page.keyboard.press('ArrowRight');
  await expect.poll(() => page.evaluate(() => (window as any).geoforge.sky.hour)).toBe(20.5);
  await page.keyboard.press('ArrowLeft');
  await page.keyboard.press('ArrowLeft');
  await expect.poll(() => page.evaluate(() => (window as any).geoforge.sky.hour)).toBe(19.5);
  await page.keyboard.press(']');
  await expect.poll(async () => (await sky(page)).when.local.day).toBe(2);
  await page.keyboard.press('Escape');
  await expect(page.locator('#layer')).toBeVisible();
});
