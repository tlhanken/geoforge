import { test } from '@playwright/test';
import { api, climateBody, expect, drawn, link, onScreen, open, q, scene, systemOf } from './helpers';

test('maps are offered by what is looked for', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-007'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  const koppen = body.maps.find((m: any) => m.name === 'koppen');
  const group = page.locator(`#layer optgroup[label="${koppen.group}"]`);
  await expect(group.locator('option[value="koppen"]')).toHaveText(koppen.label);
  const groups = await page.locator('#layer optgroup').evaluateAll((gs) => gs.map((g) => g.getAttribute('label')));
  expect(groups).toEqual([...new Set(body.maps.map((m: any) => m.group))]);
});

test('a map shows its key', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-008'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  await expect(page.locator('#key')).toBeHidden();
  await page.locator('#layer').selectOption('elevation');
  await expect(page.locator('#key .bar')).toBeVisible();
  await expect(page.locator('#key .units')).toHaveText(/^m\b/);
  await page.locator('#layer').selectOption('koppen');
  await expect(page.locator('#key b')).toHaveText('Köppen–Geiger climates');
  await expect.poll(() => page.locator('#key ul.swatches li').count()).toBeGreaterThan(2);
});

/** Pick the middle of the globe, once it is drawn and still. */
async function pickMiddle(page: any) {
  await expect.poll(async () => (await drawn(page)).globes.length).toBe(1);
  const box = page.viewportSize();
  await page.mouse.click(box.width * 0.4, box.height * 0.5);
}

test('a place picked tells every layer there', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-009'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  await page.locator('#layer').selectOption('temperature');
  await pickMiddle(page);
  await expect(page.locator('#panel h3')).toContainText('Here:');
  await expect(page.locator('#here dt', { hasText: /^Plate$/ })).toBeVisible();
  await expect(page.locator('#here h4', { hasText: 'Climate' })).toBeVisible();
  await expect(page.locator('#here dd.shown')).toHaveText(/°C$/);
  // A pin marks the place: a white dot round a coral one.
  expect((await drawn(page)).sprites.filter((p) => p.rgb.join() === '255,90,60').length).toBe(1);
});

test('a place stays pinned as maps change, until cleared', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-010'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  await pickMiddle(page);
  const where = await page.locator('#panel h3').textContent();
  await expect(page.locator('#here dt', { hasText: /^Plate$/ })).toBeVisible();
  await page.locator('#layer').selectOption('precipitation');
  await expect(page.locator('#panel h3')).toHaveText(where!);
  await expect(page.locator('#here dd.shown')).toHaveText(/mm a year$/);
  await page.locator('#unpin').click();
  await expect(page.locator('#here')).toHaveCount(0);
  expect((await drawn(page)).sprites.filter((p) => p.rgb.join() === '255,90,60').length).toBe(0);
});

test('the country about a place opens as a map of its own', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-017'],
}, async ({ page, context }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  await pickMiddle(page);
  await expect(page.locator('#localmap')).toBeVisible();
  const opened = context.waitForEvent('page');
  await page.locator('#localmap').click();
  const map = await opened;
  await expect(map.locator('canvas')).toBeVisible({ timeout: 90_000 });
  await expect(map.locator('#lead')).toContainText('80 km across');
  const named = map.locator('#found button');
  if (await named.count()) {
    await named.first().click();
    await expect(map.locator('#told h2')).toHaveText(await named.first().locator('span').first().textContent() as string);
    await expect(map.locator('#told table')).toBeVisible();
  }
});

test('the country is changed on its map, undone, saved and taken back', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-025'],
}, async ({ page }) => {
  test.setTimeout(240_000);
  const body = await climateBody(page);
  const city = body.cities[0];
  await page.goto(`/api/local?at=${q(body.address)}&lat=${city.lat_deg}&lon=${city.lon_deg}`);
  await page.locator('#begin').click();
  // The middle of the map, near enough to pick a village.
  const kept = page.locator('#save');
  await page.evaluate(() => { const v = (0, eval)('view'); v.k = 20; (0, eval)('redraw')(); });
  const box = (await page.locator('canvas').boundingBox())!;
  const at = (dx: number, dy: number) => [box.x + box.width / 2 + dx, box.y + box.height / 2 + dy] as const;
  await page.locator('[data-tool=ground]').click();
  await page.locator('#ground-as').selectOption('woods');
  await page.mouse.move(...at(-100, 60));
  await page.mouse.down();
  await page.mouse.move(...at(100, 90), { steps: 6 });
  await page.mouse.up();
  await expect(kept).toHaveText('Save 1 change');
  await page.locator('#undo').click();
  await expect(kept).toBeDisabled();
  await page.locator('[data-tool=site]').click();
  await page.mouse.click(...at(60, -60));
  await page.locator('#form input').fill('High Keep');
  await page.locator('#form input').press('Tab');
  await expect(kept).toHaveText('Save 2 changes');
  await kept.click();
  await expect(page.locator('#back')).toBeVisible({ timeout: 90_000 });
  await expect(kept).toBeDisabled();
  const said = await page.locator('#said').textContent();
  if (!said) {
    await page.locator('input[type=search]').fill('High Keep');
    await expect(page.locator('#found button')).toHaveCount(1);
  } else expect(said).toContain('High Keep');
  await page.locator('#back').click();
  await page.locator('#back').click();
  await expect(page.locator('#back')).toBeHidden({ timeout: 90_000 });
});

test('a place is picked by name, and by a click that slips', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-018', '@bloomery:VIEWER-PAGE-BODIES-009'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  await page.locator('#place').fill('12.5S, 30 E');
  await page.locator('#place').press('Enter');
  await expect(page.locator('#panel h3')).toHaveText('Here: 12.0°S 30.2°E');
  await expect(page.locator('#here dt', { hasText: /^Plate$/ })).toBeVisible();
  await page.locator('#place').fill(body.cities[0].name.toLowerCase());
  await page.locator('#place').press('Enter');
  await expect(page.locator('#here dt', { hasText: /^Cit|^Town|^Settle/ }).first()).toBeVisible();
  const at = await page.locator('#panel h3').textContent();
  await page.locator('#place').fill('nowhere at all');
  await page.locator('#place').press('Enter');
  await expect(page.locator('#panel h3')).toHaveText(at!);
  expect(await page.locator('#place').evaluate((e: HTMLInputElement) => e.validationMessage)).toContain('12.5N 30E');
  await page.locator('#unpin').click();
  await expect(page.locator('#panel h3')).toHaveCount(0);
  const box = page.viewportSize()!;
  await page.evaluate(({ x, y }) => {
    const canvas = document.querySelector('canvas')!;
    const send = (type: string, clientX: number, clientY: number) =>
      canvas.dispatchEvent(new PointerEvent(type, { clientX, clientY, bubbles: true, pointerId: 1, button: 0 }));
    send('pointerdown', x, y);
    send('pointermove', x + 9, y + 4);
    send('pointerup', x + 9, y + 4);
  }, { x: box.width * 0.4, y: box.height * 0.5 });
  await expect(page.locator('#panel h3')).toContainText('Here:');
});

test('a place on a world not generated says what to do', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-019'],
}, async ({ page }) => {
  const made = await climateBody(page);
  const sys = await scene(page, systemOf(made.address));
  const bare = sys.bodies.find((b: any) => !b.made);
  await open(page, link(bare.address), bare.name);
  await pickMiddle(page);
  await expect(page.locator('#panel h3').first()).toContainText('Here:');
  await expect(page.locator('#panel .why')).toContainText('generate this world first');
});

/** The overlays drawn: their meshes' names. */
const overlays = (page: any) => page.evaluate(() => {
  const out: string[] = [];
  (window as any).geoforge.scene.traverse((o: any) => { if (o.name?.startsWith('overlay ')) out.push(o.name.slice(8)); });
  return out.sort();
});

test('overlays lie over any map, on globe and map', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-011'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  await page.locator('[data-overlay=coast]').click();
  await page.locator('[data-overlay=plates]').click();
  await page.locator('[data-overlay=grid]').click();
  await expect.poll(() => overlays(page)).toEqual(['coast', 'grid', 'plates']);
  await expect(page.locator('[data-overlay=coast]')).toHaveClass(/on/);
  await page.locator('#layer').selectOption('biome');
  await expect.poll(() => overlays(page)).toEqual(['coast', 'grid', 'plates']);
  await page.locator('#flat').click();
  await expect.poll(() => overlays(page)).toEqual(['coast', 'grid', 'plates']);
  await page.locator('[data-overlay=plates]').click();
  await expect.poll(() => overlays(page)).toEqual(['coast', 'grid']);
});

test('cities are pinned on globe and map', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-016'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  expect(body.cities.length).toBeGreaterThan(0);
  await expect.poll(() => pinned(page)).toEqual([]);
  await page.locator('[data-overlay=cities]').click();
  await expect.poll(() => pinned(page)).toEqual([body.cities.length]);
  await page.locator('#flat').click();
  await expect.poll(() => pinned(page)).toEqual([body.cities.length]);
});

/** How many pins each list of them drawn has. */
const pinned = async (page: any) => (await drawn(page)).pins;

test('forts, holy places, passes and deposits are pinned and named', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-020'],
}, async ({ page }) => {
  const body = await climateBody(page);
  expect(body.overlays).toEqual(expect.arrayContaining(['borders', 'roads', 'landmarks', 'passes', 'deposits']));
  await open(page, `${link(body.address)}&map=states&flat=1`, body.name);
  const [landmarks, passes, deposits] = await Promise.all(['landmarks', 'passes', 'deposits'].map((map) => api(page, `/api/places?at=${q(body.address)}&map=${map}`)));
  await page.locator('[data-overlay=landmarks]').click();
  await expect.poll(() => pinned(page)).toEqual([landmarks.length]);
  const lone = landmarks.find((l: any) => Math.abs(l.lat) < 60 && Math.abs(l.lon) < 150 && landmarks.every((o: any) => o === l || Math.hypot(o.lat - l.lat, o.lon - l.lon) > 5));
  const at = await onScreen(page, lone.lat, lone.lon);
  await page.mouse.move(at.x, at.y);
  await expect(page.locator('#tip')).toHaveText(lone.told);
  await page.locator('[data-overlay=landmarks]').click();
  await page.locator('[data-overlay=passes]').click();
  await expect.poll(() => pinned(page)).toEqual(passes.length ? [passes.length] : []);
  await page.locator('[data-overlay=passes]').click();
  await page.locator('[data-overlay=deposits]').click();
  await expect.poll(() => pinned(page)).toEqual([deposits.length]);
  await page.locator('[data-overlay=borders]').click();
  await page.locator('[data-overlay=roads]').click();
  await expect.poll(() => overlays(page)).toEqual(['borders', 'roads']);
});

test('clouds lie over the ground and turn with it', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-027'],
}, async ({ page }) => {
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  await page.locator('[data-overlay=clouds]').click();
  await expect.poll(() => overlays(page)).toEqual(['clouds']);
  const of = () => page.evaluate(() => { const m = (window as any).geoforge.scene.getObjectByName('overlay clouds'); return [m.parent.type, m.material.type]; });
  expect(await of()).toEqual(['Mesh', 'MeshStandardMaterial']);
  await page.locator('#flat').click();
  await expect.poll(of).toEqual(['Scene', 'MeshBasicMaterial']);
});

test('names are written over the map, more of them from near by', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-023'],
}, async ({ page }) => {
  const body = await climateBody(page);
  const named = await api(page, `/api/places?at=${q(body.address)}&map=features`);
  expect(named.map((f: any) => f.across_km)).toEqual(named.map((f: any) => f.across_km).sort((a: number, b: number) => b - a));
  await open(page, `${link(body.address)}&map=elevation&flat=1`, body.name);
  await expect(page.locator('#labels div:visible')).toHaveCount(0);
  await page.locator('[data-overlay=names]').click();
  const written = () => page.locator('#labels div:visible').allTextContents();
  await expect.poll(written).toContain(named[0].told);
  const far = await written();
  expect(far.every((t) => named.some((f: any) => f.told === t))).toBe(true);
  const boxes = await page.locator('#labels div:visible').evaluateAll((els) => els.map((e) => e.getBoundingClientRect()).map((r) => [r.left, r.top, r.right, r.bottom]));
  expect(boxes.every((a, i) => boxes.every((b, j) => i === j || a[2] <= b[0] || b[2] <= a[0] || a[3] <= b[1] || b[3] <= a[1]))).toBe(true);
  // From near by, one too small to be named from afar is.
  const small = named.find((f: any) => f.across_km < 1500 && !far.includes(f.told) && Math.abs(f.lat) < 60);
  await page.mouse.move((await onScreen(page, small.lat, small.lon)).x, (await onScreen(page, small.lat, small.lon)).y);
  for (let i = 0; i < 8; i++) await page.mouse.wheel(0, -240);
  await expect.poll(async () => (await written()).some((t) => !far.includes(t))).toBe(true);
  await page.locator('[data-overlay=names]').click();
  await expect(page.locator('#labels div:visible')).toHaveCount(0);
});

test('over a map of whose land is where the names are the owners', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-026'],
}, async ({ page }) => {
  const body = await climateBody(page);
  const [peoples, states] = await Promise.all(['cultures', 'states'].map((map) => api(page, `/api/places?at=${q(body.address)}&map=${map}`)));
  await open(page, `${link(body.address)}&map=cultures&flat=1`, body.name);
  await page.locator('[data-overlay=names]').click();
  const written = () => page.locator('#labels div:visible').allTextContents();
  await expect.poll(written).toContain(peoples[0].told);
  expect((await written()).every((t) => peoples.some((p: any) => p.told === t))).toBe(true);
  await page.locator('#layer').selectOption('states');
  await expect.poll(written).toContain(states[0].told);
});

test('a sea is found by its name', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-024'],
}, async ({ page }) => {
  const body = await climateBody(page);
  const named = await api(page, `/api/places?at=${q(body.address)}&map=features`);
  const sea = named.find((f: any) => f.kind === 'sea' || f.kind === 'ocean');
  await open(page, link(body.address), body.name);
  await page.locator('#place').focus();
  await expect(page.locator(`#towns option[value="${sea.told}"]`)).toHaveCount(1);
  await page.locator('#place').fill(sea.told);
  await page.locator('#find button').click();
  await expect(page.locator('#here')).toContainText(sea.told);
});

test('only what a world has is laid over it', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-021'],
}, async ({ page }) => {
  const body = await climateBody(page);
  const sys = await scene(page, systemOf(body.address));
  const bare = sys.bodies.find((b: any) => !b.made);
  await open(page, link(bare.address), bare.name);
  await expect(page.locator('[data-overlay]')).toHaveCount(0);
  await open(page, link(body.address), body.name);
  await expect(page.locator('[data-overlay]')).toHaveCount(body.overlays.length + 1);
});

test('the past is listed, and leads to where it was', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-022'],
}, async ({ page }) => {
  const body = await climateBody(page);
  const past = await api(page, `/api/past?at=${q(body.address)}`);
  expect(past.length).toBeGreaterThan(1);
  await open(page, link(body.address), body.name);
  await page.locator('#pastbutton').click();
  await expect(page.locator('#telling option')).toHaveText(past.map((t: any) => t.title));
  await page.locator('#telling').selectOption('1');
  await expect(page.locator('#past li')).toHaveCount(past[1].events.length);
  const first = page.locator('#past li button').first();
  await expect(first).toContainText(past[1].events[0].what);
  await expect(first).toContainText('years ago');
  await first.click();
  await expect(page.locator('#here')).toBeVisible();
});
