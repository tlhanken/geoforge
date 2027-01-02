import { test, type Page } from '@playwright/test';
import { api, climateBody, expect, onScreen, open, q, scene } from './helpers';

/** The map of the world with a climate, laid flat, in paint mode. */
async function studio(page: Page) {
  const body = await climateBody(page);
  await open(page, `/#at=${q(body.address)}&map=rough_elevation&flat=1`, body.name);
  await page.locator('#painting').click();
  await expect(page.locator('#paint h3')).toHaveText('Paint');
  return body;
}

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
  await expect(page.locator('#by')).toBeVisible();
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
  const height = async (lat: number, lon: number) => {
    const h = await api(page, `/api/here?at=${q(body.address)}&lat=${lat}&lon=${lon}&layer=rough_elevation`);
    const read = h.readings.find((r: any) => r.map === 'rough_elevation').value as string;
    return Number(read.replace('−', '-').replace(/[^\d.-]/g, ''));
  };
  // Low land for a range to rise on.
  const places = [10, -10, 25, -25, 40].flatMap((lat) => [-100, -40, 20, 80].map((lon) => [lat, lon] as [number, number]));
  let [lat, lon] = places[0];
  for ([lat, lon] of places) {
    const z = await height(lat, lon);
    if (z > 0 && z < 1500) break;
  }
  const heightAt = () => height(lat, lon);
  const before = await heightAt();
  expect(before).toBeLessThan(1500);
  await page.locator('#kind').selectOption('collision_orogen');
  await brush(page, [lat, lon - 15], [lat, lon + 15]);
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
  // Brushed from the new plate, more ground is its own: its middle, the place furthest from
  // any other plate, moves.
  const own = (plates: any[]) => plates.find((a) => a.plate === first.new.plate);
  const { from: at } = own(cut.plates);
  // On the side further from any arrow, which would be dragged instead.
  const along = (a: any) => [0, 1, 2, 3, 4, 5, 6, 7, 8].map((k) => [0, 1].map((i) => a.from[i] + ((a.to[i] - a.from[i]) * k) / 8));
  const off = (side: number) => Math.min(...cut.plates.flatMap(along).map((p: number[]) => Math.hypot(p[0] - at[0] - 8 * side, p[1] - at[1])));
  const side = off(1) > off(-1) ? 1 : -1;
  await page.locator('#radius').fill('2000');
  const [grown] = await Promise.all([told(page), brush(page, [at[0] + 8 * side, at[1]], [at[0] + 8 * side, at[1] + 40])]);
  expect(grown.plates.length).toBe(cut.plates.length);
  const { from: then } = own(grown.plates);
  expect(Math.hypot(then[0] - at[0], then[1] - at[1])).toBeGreaterThan(2);
  expect(await tinted(page)).toBeGreaterThan(one);
});

/** The pins drawn, by where they lie on the flat map: latitude and longitude. */
const pins = (page: Page) =>
  page.evaluate(() => {
    const out: [number, number][] = [];
    (window as any).geoforge.scene.traverse((o: any) => { if (o.name === 'pins') for (let i = 0, p = o.geometry.attributes.position; i < p.count; i++) out.push([p.getY(i) * 90, p.getX(i) * 90]); });
    return out;
  });

test('any map of numbers is painted over itself', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-008'],
}, async ({ page }) => {
  const body = await studio(page);
  const { maps } = await api(page, `/api/brushes?at=${q(body.address)}`);
  await page.locator('[data-tool="raise"]').click();
  await expect(page.locator('#shade option')).toHaveText(maps.map((m: any) => m.name));
  await page.locator('#shade').selectOption('precipitation');
  await expect(page.locator('#layer')).toHaveValue('precipitation');
  await expect(page.locator('#paint .slider output').first()).toContainText('mm');
  await brush(page, [10, -60], [10, -20]);
  expect(await tinted(page)).toBeGreaterThan(1000);
  await page.locator('[data-tool="set"]').click();
  await page.locator('#to').fill('300');
  await brush(page, [-20, -60], [-20, -20]);
  const [sent] = await Promise.all([page.waitForRequest((r) => r.url().includes('/api/paint')), page.route('**/api/paint*', (r) => r.fulfill({ json: {} })), page.locator('#apply').click()]);
  const { strokes } = sent.postDataJSON();
  expect(strokes.map((s: any) => [s.tool, s.map, s.by ?? s.to])).toEqual([['raise', 'precipitation', 500], ['set', 'precipitation', 300]]);
  // With a tool that has no map of its own, the one before comes back.
  await page.locator('[data-tool="ground"]').click();
  await expect(page.locator('#layer')).toHaveValue('rough_elevation');
});

test('peoples and towns are set down, and stand when applied', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-009', '@bloomery:VIEWER-PAGE-PAINTING-010'],
}, async ({ page }) => {
  test.setTimeout(300_000);
  const body = await studio(page);
  await page.locator('[data-tool="people"]').click();
  await expect(page.locator('#layer')).toHaveValue('cultures');
  await page.locator('#making').click();
  await page.locator('#folkname').fill('Moonfolk');
  await page.locator('#folknamer').selectOption('hawaiian');
  await expect(page.locator('#folkways option[value="Hill clans"]')).toBeAttached();
  await page.locator('#folkway').fill('Deep holds');
  const city = body.cities.filter((c: any) => Math.abs(c.lat_deg) < 60 && Math.abs(c.lon_deg) < 150)[0];
  const at: [number, number] = [city.lat_deg, city.lon_deg];
  await brush(page, at, [at[0], at[1] + 3]);
  await expect(page.locator('#paint')).toContainText('1 stroke not applied yet');
  expect(await tinted(page)).toBeGreaterThan(500);
  // The city's people are changed with no ground painted.
  await page.locator('#changing').click();
  await expect(page.locator('#folkfamily')).toBeVisible();

  await page.locator('[data-tool="town"]').click();
  await expect(page.locator('#layer')).toHaveValue('settlements');
  await expect.poll(async () => (await pins(page)).length).toBe(body.cities.length);
  // Picked, the city is given another name.
  const a = await onScreen(page, ...at);
  await page.mouse.click(a.x, a.y);
  await expect(page.locator('#pinname')).toHaveValue(city.name);
  await page.locator('#pinname').fill('Alltown');
  await page.locator('#pinsave').click();
  await expect(page.locator('#paint')).toContainText('2 strokes not applied yet');
  // Another is dragged east of it, and back again by undo.
  const other = body.cities.filter((c: any) => c !== city && Math.abs(c.lat_deg) < 60 && Math.abs(c.lon_deg) < 120).at(-1);
  await brush(page, [other.lat_deg, other.lon_deg], [other.lat_deg, other.lon_deg + 12]);
  const near = async (lon: number) => (await pins(page)).filter((p) => Math.abs(p[0] - other.lat_deg) < 1 && Math.abs(p[1] - lon) < 1.5).length;
  await expect.poll(() => near(other.lon_deg + 12)).toBeGreaterThan(0);
  await page.locator('#undo').click();
  await expect(page.locator('#paint')).toContainText('2 strokes not applied yet');

  await page.locator('#apply').click();
  const read = async () => (await api(page, `/api/here?at=${q(body.address)}&lat=${at[0]}&lon=${at[1]}`)).readings;
  const told = async (name: string) => (await read()).find((r: any) => r.name === name)?.value ?? '';
  await expect.poll(async () => (await scene(page, body.address)).job, { timeout: 120_000 }).toBe('done');
  expect(await told('Culture')).toContain('Moonfolk');
  expect(await told('Culture')).toContain('hawaiian names');
  expect(await told('Way of life')).toBe('Deep holds');
  expect(await told('Town')).toContain('Alltown');
  await expect(page.locator('#unpaint')).toBeEnabled();
  await page.locator('#unpaint').click();
  await page.locator('#unpaint').click();
  await expect.poll(async () => (await scene(page, body.address)).job, { timeout: 120_000 }).toBe('done');
  expect(await told('Town')).toContain(city.name);
});

test('homelands are pins to drag, set down and take away', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-011'],
}, async ({ page }) => {
  const body = await studio(page);
  const { homelands } = await api(page, `/api/brushes?at=${q(body.address)}`);
  await page.locator('[data-tool="homeland"]').click();
  await expect.poll(async () => (await pins(page)).length).toBe(homelands.length);
  const i = homelands.findIndex((h: any) => Math.abs(h.lat) < 60 && Math.abs(h.lon) < 120);
  const h = homelands[i];
  await brush(page, [h.lat, h.lon], [h.lat + 10, h.lon + 10]);
  await page.locator('#adding').click();
  await page.locator('#pinname').fill('Firstfolk');
  await page.locator('#pinnamer').selectOption('silvan');
  const at = await onScreen(page, -75, 0);
  await page.mouse.click(at.x, at.y);
  await expect(page.locator('#paint')).toContainText('2 strokes not applied yet');
  await expect.poll(async () => (await pins(page)).length).toBe(homelands.length + 1);
  const [sent] = await Promise.all([page.waitForRequest((r) => r.url().includes('/api/paint')), page.route('**/api/paint*', (r) => r.fulfill({ json: {} })), page.locator('#apply').click()]);
  const list = sent.postDataJSON().homelands;
  expect(list.length).toBe(homelands.length + 1);
  expect(Math.abs(list[i].lat - h.lat - 10) + Math.abs(list[i].lon - h.lon - 10)).toBeLessThan(1);
  expect(list[i].namer).toBe(h.namer);
  expect(list.at(-1)).toMatchObject({ name: 'Firstfolk', namer: 'silvan', living: 'farming' });
});

/** Apply what is painted, the server left out, and return what it is sent. */
async function applied(page: Page) {
  const [sent] = await Promise.all([page.waitForRequest((r) => r.url().includes('/api/paint')), page.route('**/api/paint*', (r) => r.fulfill({ json: {} })), page.locator('#apply').click()]);
  return sent.postDataJSON().strokes;
}

test('kinds, winds, rivers and roads are drawn', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-012', '@bloomery:VIEWER-PAGE-PAINTING-013'],
}, async ({ page }) => {
  const body = await studio(page);
  const offered = await api(page, `/api/brushes?at=${q(body.address)}`);
  await page.locator('[data-tool="kind"]').click();
  await expect(page.locator('#markmap option')).toHaveCount(offered.kinds.length);
  await page.locator('#markmap').selectOption('biome');
  await expect(page.locator('#layer')).toHaveValue('biome');
  const biomes = offered.kinds.find((k: any) => k.map === 'biome').kinds;
  await page.locator('#markkind').selectOption(String(biomes.at(-1).kind));
  await brush(page, [10, -60], [10, -20]);
  expect(await tinted(page)).toBeGreaterThan(1000);
  await page.locator('[data-tool="comb"]').click();
  await page.locator('#speed').fill('8');
  await brush(page, [-20, -60], [-20, -20]);
  await page.locator('[data-tool="river"]').click();
  await expect(page.locator('#layer')).toHaveValue('rivers');
  await expect(page.locator('#radius')).toHaveCount(0);
  await page.locator('#flow').fill('500');
  await brush(page, [30, 10], [20, 30]);
  await page.locator('[data-mode="dry"]').click();
  await expect(page.locator('#radius')).toBeVisible();
  await brush(page, [30, 10], [30, 20]);
  await page.locator('[data-tool="road"]').click();
  await brush(page, [0, 10], [0, 30]);
  await page.locator('[data-mode="remove"]').click();
  const at = await onScreen(page, 5, 5);
  await page.mouse.click(at.x, at.y);
  await expect(page.locator('#paint')).toContainText('6 strokes not applied yet');
  const strokes = await applied(page);
  expect(strokes.map((x: any) => x.tool)).toEqual(['kind', 'comb', 'river', 'dry', 'road', 'remove']);
  expect(strokes[0]).toMatchObject({ map: 'biome', kind: biomes.at(-1).kind });
  expect(strokes[1].speed).toBe(8);
  expect(strokes[2].flow).toBe(500);
  expect(strokes[2].path.length).toBeGreaterThan(1);
  expect(strokes[5].map).toBe('roads');
});

test('a region is made, given ground and changed', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-014'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, `/#at=${q(body.address)}&map=states&flat=1`, body.name);
  await page.locator('#painting').click();
  // Opened over a map, Paint takes up the tool for it.
  await expect(page.locator('[data-tool="region"]')).toHaveClass(/on/);
  await expect(page.locator('#markmap')).toHaveValue('states');
  const { regions } = await api(page, `/api/brushes?at=${q(body.address)}`);
  const first = regions.find((r: any) => r.map === 'states').new;
  await page.locator('[data-mode="new"]').click();
  await page.locator('#said-name').fill('Moonrealm');
  await page.locator('#said-rule').selectOption('republic');
  await brush(page, [-60, -100], [-60, -80]);
  await expect(page.locator('#said-name')).toHaveCount(0);
  await page.locator('[data-mode="new"]').click();
  await brush(page, [60, -100], [60, -80]);
  // A city's state, as the server tells it, is changed in one thing alone.
  const city = body.cities.filter((c: any) => Math.abs(c.lat_deg) < 60 && Math.abs(c.lon_deg) < 150)[0];
  const said = await api(page, `/api/told?at=${q(body.address)}&map=states&lat=${city.lat_deg}&lon=${city.lon_deg}`);
  await page.locator('[data-mode="change"]').click();
  const at = await onScreen(page, city.lat_deg, city.lon_deg);
  await page.mouse.click(at.x, at.y);
  await expect(page.locator('#said-name')).toHaveValue(said.name);
  await page.locator('#said-name').fill('Alland');
  await page.locator('#marksave').click();
  await expect(page.locator('#paint')).toContainText('3 strokes not applied yet');
  const strokes = await applied(page);
  expect(strokes[0]).toMatchObject({ tool: 'region', map: 'states', region: first, said: { name: 'Moonrealm', rule: 'republic' } });
  expect(strokes[1]).toMatchObject({ region: first + 1, said: {} });
  expect(strokes[2]).toMatchObject({ tool: 'change', map: 'states', said: { name: 'Alland' } });
});

test('a holy place is set down, moved, changed and taken away', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-015'],
}, async ({ page }) => {
  const body = await studio(page);
  const { places } = await api(page, `/api/brushes?at=${q(body.address)}`);
  const { list } = places.find((p: any) => p.map === 'landmarks');
  await page.locator('[data-tool="place"]').click();
  await page.locator('#markmap').selectOption('landmarks');
  await expect(page.locator('#layer')).toHaveValue('landmarks');
  await expect.poll(async () => (await pins(page)).length).toBe(list.length);
  await page.locator('#adding').click();
  await page.locator('#said-name').fill('Farstone');
  await page.locator('#said-kind').selectOption('holy place');
  const at = await onScreen(page, -70, -120);
  await page.mouse.click(at.x, at.y);
  await expect.poll(async () => (await pins(page)).length).toBe(list.length + 1);
  await brush(page, [-70, -120], [-60, -100]);
  const to = await onScreen(page, -60, -100);
  await page.mouse.click(to.x, to.y);
  await expect(page.locator('#said-name')).toHaveValue('Farstone');
  await page.locator('#said-kind').selectOption('fort');
  await page.locator('#pinsave').click();
  await expect(page.locator('#paint')).toContainText('3 strokes not applied yet');
  await page.locator('#pinraze').click();
  await expect.poll(async () => (await pins(page)).length).toBe(list.length);
  const strokes = await applied(page);
  expect(strokes.map((x: any) => x.tool)).toEqual(['put', 'move', 'change', 'remove']);
  expect(strokes[0]).toMatchObject({ map: 'landmarks', said: { name: 'Farstone', kind: 'holy place' } });
  expect(strokes[2].said).toEqual({ kind: 'fort' });
});
