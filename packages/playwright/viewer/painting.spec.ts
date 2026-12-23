import { test, type Page } from '@playwright/test';
import { api, climateBody, expect, open, q, scene } from './helpers';

/** The map of the world with a climate, laid flat, in paint mode. */
async function studio(page: Page) {
  const body = await climateBody(page);
  await open(page, `/#at=${q(body.address)}&map=rough_elevation&flat=1`, body.name);
  await page.locator('#painting').click();
  await expect(page.locator('#paint h3')).toHaveText('Paint');
  return body;
}

/** Where a latitude and longitude lie on the screen, the map laid flat. */
const onScreen = (page: Page, lat: number, lon: number) =>
  page.evaluate(([lat, lon]) => {
    const g = (window as any).geoforge;
    const v = g.camera.position.clone().set(lon / 90, lat / 90, 0).project(g.camera);
    return { x: ((v.x + 1) / 2) * window.innerWidth, y: ((1 - v.y) / 2) * window.innerHeight };
  }, [lat, lon]);

/** Brush from one place to another. */
async function brush(page: Page, from: [number, number], to: [number, number]) {
  const [a, b] = [await onScreen(page, ...from), await onScreen(page, ...to)];
  await page.mouse.move(a.x, a.y);
  await page.mouse.down();
  await page.mouse.move(b.x, b.y, { steps: 8 });
  await page.mouse.up();
}

/** How much of the tint laid over the world is painted, of its 2048 by 1024 pixels. */
const tinted = (page: Page) =>
  page.evaluate(() => {
    let mesh: any = null;
    (window as any).geoforge.scene.traverse((o: any) => { if (o.name === 'paint') mesh = o; });
    if (!mesh) return -1;
    const c = mesh.material.map.image;
    const d = c.getContext('2d').getImageData(0, 0, c.width, c.height).data;
    let n = 0;
    for (let i = 3; i < d.length; i += 4) if (d[i]) n++;
    return n;
  });

test('a world offers its ground and heights to paint', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-001'],
}, async ({ page }) => {
  const body = await studio(page);
  const offered = await api(page, `/api/brushes?at=${q(body.address)}`);
  await expect(page.locator('#kind option')).toHaveText(offered.grounds.map((g: any) => g.name));
  await page.locator('#kind').selectOption('orogenic_plateau');
  await expect(page.locator('#paint .note').first()).toContainText('level on top');
  await expect(page.locator('#rate')).toBeVisible();
  await page.locator('#kind').selectOption('platform');
  await expect(page.locator('#rate')).toHaveCount(0);
  await page.locator('[data-tool="raise"]').click();
  await expect(page.locator('#metres')).toBeVisible();
  await page.keyboard.press('Escape');
  await expect(page.locator('#paint')).toHaveCount(0);
  await expect(page.locator('#panel h2')).toHaveText(body.name);
});

test('strokes show, and are undone and redone', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-002'],
}, async ({ page }) => {
  await studio(page);
  expect(await tinted(page)).toBe(0);
  await expect(page.locator('#apply')).toBeDisabled();
  await brush(page, [10, -60], [10, -20]);
  await expect(page.locator('#paint')).toContainText('1 stroke not applied yet');
  const one = await tinted(page);
  expect(one).toBeGreaterThan(1000);
  // Over the date line, and at the pole, where a round brush covers every longitude.
  await brush(page, [0, 170], [89, 170]);
  expect(await tinted(page)).toBeGreaterThan(one + 2048 * 10);
  await page.keyboard.press('Control+z');
  await expect(page.locator('#paint')).toContainText('1 stroke not applied yet');
  expect(await tinted(page)).toBe(one);
  await page.keyboard.press('Control+Shift+Z');
  expect(await tinted(page)).toBeGreaterThan(one);
  // Another map of the world, or its globe, keeps the strokes.
  await page.locator('#sphere').click();
  await expect.poll(() => tinted(page)).toBeGreaterThan(one);
  await page.locator('#discard').click();
  expect(await tinted(page)).toBe(0);
});

test('the globe turns with Shift, and paints without', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-003'],
}, async ({ page }) => {
  await studio(page);
  await page.locator('#sphere').click();
  const eye = () => page.evaluate(() => (window as any).geoforge.camera.position.toArray().map((v: number) => v.toFixed(3)).join());
  const drag = async () => {
    await page.mouse.move(450, 400);
    await page.mouse.down();
    await page.mouse.move(560, 440, { steps: 6 });
    await page.mouse.up();
  };
  const before = await eye();
  await drag();
  await expect(page.locator('#paint')).toContainText('1 stroke not applied yet');
  expect(await eye()).toBe(before);
  await page.keyboard.down('Shift');
  await drag();
  await page.keyboard.up('Shift');
  await expect(page.locator('#paint')).toContainText('1 stroke not applied yet');
  await expect.poll(eye).not.toBe(before);
});

test('paint applied raises the ground, and comes off again', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-004', '@bloomery:VIEWER-PAGE-PAINTING-005'],
}, async ({ page }) => {
  // The world is generated twice, its climate with it.
  test.setTimeout(400_000);
  const body = await studio(page);
  const heightAt = async () => {
    const h = await api(page, `/api/here?at=${q(body.address)}&lat=10&lon=-40&layer=rough_elevation`);
    const read = h.readings.find((r: any) => r.map === 'rough_elevation').value as string;
    return Number(read.replace('−', '-').replace(/[^\d.-]/g, ''));
  };
  const before = await heightAt();
  await page.locator('#kind').selectOption('collision_orogen');
  await brush(page, [10, -55], [10, -25]);
  await page.locator('#apply').click();
  await expect(page.locator('#apply')).toBeDisabled();
  // The heights are up while the rest is still being made.
  await expect.poll(heightAt, { timeout: 120_000 }).toBeGreaterThan(before + 1500);
  const done = async () => (await scene(page, body.address)).job;
  await expect.poll(done, { timeout: 180_000 }).toBe('done');
  await expect(page.locator('#unpaint')).toBeEnabled();
  await page.locator('#unpaint').click();
  await expect(page.locator('#unpaint')).toContainText('Press again');
  await page.locator('#unpaint').click();
  await expect.poll(heightAt, { timeout: 120_000 }).toBe(before);
  await expect.poll(done, { timeout: 180_000 }).toBe('done');
});

/** What the server says of the world's plates under the strokes the page has. */
const told = (page: Page) => page.waitForResponse((r) => r.url().includes('/api/plates')).then((r) => r.json());

/** The arrow longest on the flat map, away from the poles and the date line. */
const longest = (plates: any[]) =>
  plates.filter((a) => Math.abs(a.from[0]) < 50 && Math.abs(a.from[1]) < 130 && Math.abs(a.to[1]) < 170).sort((a, b) => b.cm_yr - a.cm_yr)[0];

test('a plate is driven by its arrow', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-006'],
}, async ({ page }) => {
  await studio(page);
  const [first] = await Promise.all([told(page), page.locator('[data-tool="plate"]').click()]);
  await expect(page.locator('#layer')).toHaveValue('plates');
  const arrows = () => page.evaluate(() => { let n = 0; (window as any).geoforge.scene.traverse((o: any) => { if (o.name === 'arrows') n = o.children.length / 2; }); return n; });
  await expect.poll(arrows).toBe(first.plates.length);
  const arrow = longest(first.plates);
  const to: [number, number] = [arrow.from[0], arrow.from[1] + 30];
  const [then] = await Promise.all([told(page), brush(page, arrow.from, to)]);
  const now = then.plates.find((a: any) => a.plate === arrow.plate);
  expect(Math.abs(now.to[0] - to[0]) + Math.abs(now.to[1] - to[1])).toBeLessThan(2);
  await expect(page.locator('#paint')).toContainText('1 stroke not applied yet');
  expect(await tinted(page)).toBe(0);
  // Undone, it goes its own way again; the map before comes back with another tool.
  const [undone] = await Promise.all([told(page), page.locator('#undo').click()]);
  expect(undone.plates).toEqual(first.plates);
  await page.locator('[data-tool="ground"]').click();
  await expect(page.locator('#layer')).toHaveValue('rough_elevation');
  await expect.poll(arrows).toBe(0);
});

test('ground goes to a new plate, and to the one brushed from', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-007'],
}, async ({ page }) => {
  await studio(page);
  const [first] = await Promise.all([told(page), page.locator('[data-tool="plate"]').click()]);
  await page.locator('#radius').fill('1000');
  await page.locator('#making').click();
  await expect(page.locator('#paint')).toContainText('where the new plate lies');
  const { from } = longest(first.plates);
  const [cut] = await Promise.all([told(page), brush(page, from, [from[0], from[1] + 10])]);
  expect(cut.plates.map((a: any) => a.plate)).toContain(first.new.plate);
  const one = await tinted(page);
  expect(one).toBeGreaterThan(1000);
  // Brushed from the new plate, more ground is its own: its middle moves to the wider band.
  const own = (plates: any[]) => plates.find((a) => a.plate === first.new.plate);
  const { from: at, to } = own(cut.plates);
  // On the side its arrow, which would be dragged instead, does not go.
  const side = to[0] > at[0] ? -1 : 1;
  await page.locator('#radius').fill('2000');
  const [grown] = await Promise.all([told(page), brush(page, [at[0] + 6 * side, at[1]], [at[0] + 6 * side, at[1] + 40])]);
  expect(grown.plates.length).toBe(cut.plates.length);
  expect(side * (own(grown.plates).from[0] - at[0])).toBeGreaterThan(2);
  expect(await tinted(page)).toBeGreaterThan(one);
});
