import { test } from '@playwright/test';
import { expect, anchor, api, coloured, drawn, fact, link, open, q, scene, start, systemOf } from './helpers';

const SEYFERT_RING = [200, 140, 255];
const TEMPERATE = [110, 230, 140];
const OPEN_WATER = [90, 170, 220];
const AURORITE = [255, 64, 160];

test('the universe shows its galaxies', {
  tag: ['@bloomery:VIEWER-PAGE-SKY-001', '@bloomery:VIEWER-PAGE-SKY-002'],
}, async ({ page }) => {
  const s = await start(page);
  const u = await scene(page, s.universe);
  const home = u.galaxies.find((g: any) => g.home);
  await open(page, link(s.universe), u.name);
  await expect(fact(page, 'Galaxies shown')).toHaveText(`${u.galaxies.length} within ${u.radius_mpc} Mpc`);
  await expect(page.locator('#labels div', { hasText: `${home.name} (home)` })).toHaveCount(1);
  const d = await drawn(page);
  expect(d.points).toEqual([u.galaxies.length]);
  const ringed = u.galaxies.filter((g: any) => g.active && !/LINER/.test(g.active)).length;
  expect(ringed).toBeGreaterThan(0);
  expect(coloured(d, SEYFERT_RING)).toBe(ringed);
});

test('picking a galaxy opens it', {
  tag: ['@bloomery:VIEWER-PAGE-PICKING-001', '@bloomery:VIEWER-PAGE-PICKING-002'],
}, async ({ page }) => {
  const s = await start(page);
  const u = await scene(page, s.universe);
  const home = u.galaxies.find((g: any) => g.home);
  await open(page, link(s.universe), u.name);
  const at = await anchor(page, `${home.name} (home)`);
  await page.mouse.move(at.x, at.y);
  await expect(page.locator('#tip')).toContainText(home.name);
  await page.mouse.down();
  await page.mouse.up();
  await expect(page.locator('#panel h2')).toHaveText(home.name);
});

test('a galaxy shows its stars and facts', {
  tag: ['@bloomery:VIEWER-PAGE-SKY-003'],
}, async ({ page }) => {
  const s = await start(page);
  const g = await scene(page, s.home);
  await open(page, link(s.home), g.name);
  await expect(fact(page, 'Type')).toHaveText(g.kind);
  await expect(fact(page, 'Centre')).toHaveText(g.centre);
  await expect(fact(page, 'Globular clusters')).toHaveText(String(g.globulars.length));
  const d = await drawn(page);
  expect(d.points).toEqual([g.cloud.length / 6, g.young.length / 6]);
});

test('picking a made system opens the stars around it', {
  tag: ['@bloomery:VIEWER-PAGE-PICKING-001', '@bloomery:VIEWER-PAGE-PICKING-002'],
}, async ({ page }) => {
  const s = await start(page);
  const g = await scene(page, s.home);
  const made = g.systems[0];
  await open(page, link(s.home), g.name);
  const at = await anchor(page, made.name);
  await page.mouse.move(at.x, at.y);
  await expect(page.locator('#tip')).toContainText(made.name);
  await page.mouse.down();
  await page.mouse.up();
  await expect(page.locator('#panel h2')).toHaveText('Neighbourhood');
  await expect(page).toHaveURL(/&stars=1$/);
});

test('the stars around a system are counted', {
  tag: ['@bloomery:VIEWER-PAGE-SKY-004'],
}, async ({ page }) => {
  const s = await start(page);
  const system = systemOf(s.focus);
  const st = await scene(page, system, true);
  const count = (k: string) => st.stars.filter((x: any) => x.kind === k).length;
  await open(page, link(system, true), 'Neighbourhood');
  await expect(fact(page, 'Systems')).toHaveText(`${st.stars.length} within ${(st.radius_pc * 3.2616).toFixed(0)} ly`);
  await expect(fact(page, 'Of them')).toHaveText(`${count('brown_dwarf')} brown dwarfs, ${count('white_dwarf')} white dwarfs, ${count('neutron_star')} neutron stars, ${count('black_hole')} black holes`);
  const d = await drawn(page);
  expect(d.points.reduce((a, b) => a + b, 0)).toBe(st.stars.length - count('black_hole'));
});

test('habitable systems are circled', {
  tag: ['@bloomery:VIEWER-PAGE-SKY-005'],
}, async ({ page }) => {
  const s = await start(page);
  const system = systemOf(s.focus);
  const found = await api(page, `/api/habitable?at=${q(system)}`);
  const n = (k: string) => found.filter((h: any) => h.habitability === k).length;
  await open(page, link(system, true), 'Neighbourhood');
  await expect(fact(page, 'Temperate')).toHaveText(String(n('temperate')));
  await expect(fact(page, 'Open water')).toHaveText(String(n('habitable')));
  const d = await drawn(page);
  expect(coloured(d, TEMPERATE)).toBe(n('temperate'));
  expect(coloured(d, OPEN_WATER)).toBe(n('habitable'));
});

test('habitable worlds are listed and gone to one after another', {
  tag: ['@bloomery:VIEWER-PAGE-SKY-008', '@bloomery:VIEWER-PAGE-SKY-009'],
}, async ({ page }) => {
  const s = await start(page);
  const near = async (at: string) => {
    const [st, found] = await Promise.all([scene(page, at, true), api(page, `/api/habitable?at=${q(at)}`)]);
    const kind = new Map(found.map((h: any) => [h.address, h.habitability]));
    const rank = (x: any) => (kind.get(x.address) === 'temperate' ? 0 : 1000) + Math.hypot(...x.position_pc);
    return st.stars.filter((x: any) => kind.has(x.address) && !x.centre).sort((a: any, b: any) => rank(a) - rank(b));
  };
  const home = systemOf(s.focus);
  const first = await near(home);
  await open(page, link(home, true), 'Neighbourhood');
  await expect(page.locator('#panel [data-near]')).toHaveText(first.slice(0, 5).map((x: any) => x.name));
  await page.locator('#next').click();
  await expect(page.locator('#panel h2')).toHaveText(first[0].name);
  // From there on, but not back.
  const been = [home, first[0].address];
  const second = (await near(first[0].address)).find((x: any) => !been.includes(x.address));
  await page.locator('#next').click();
  await expect(page.locator('#panel h2')).toHaveText(second.name);
});

test('a nebula tells about itself', {
  tag: ['@bloomery:VIEWER-PAGE-SKY-006'],
}, async ({ page }) => {
  const s = await start(page);
  const system = systemOf(s.focus);
  await open(page, link(system, true), 'Neighbourhood');
  const first = page.locator('#panel [data-neb]').first();
  await expect(first).toBeVisible();
  const name = await first.innerText();
  await first.click();
  await expect(page.locator('#panel h2')).toHaveText(name);
  await expect(fact(page, 'Distance')).toContainText('ly from here');
  await page.locator('#back').click();
  await expect(page.locator('#panel h2')).toHaveText('Neighbourhood');
});

test('nebulae stand behind the stars', {
  tag: ['@bloomery:VIEWER-PAGE-SKY-010'],
}, async ({ page }) => {
  const s = await start(page);
  const system = systemOf(s.focus);
  const [st, nebulae] = [await scene(page, system, true), await api(page, `/api/nebulae?at=${q(system)}`)];
  const far = nebulae.filter((n: any) => n.distance_pc - n.radius_pc > st.radius_pc);
  expect(far.length).toBeGreaterThan(0);
  await open(page, link(system, true), 'Neighbourhood');
  await expect(page.locator('#panel [data-neb]').first()).toBeVisible();
  // Each in its kind's colour; the glows of bright stars are drawn the same way in their own.
  const d = await drawn(page);
  const colours: Record<string, number[]> = { emission: [255, 80, 120], reflection: [100, 150, 255], dark: [120, 95, 70], planetary: [80, 230, 200], supernova_remnant: [255, 150, 170] };
  for (const [kind, rgb] of Object.entries(colours)) expect(coloured(d, rgb), kind).toBe(far.filter((n: any) => n.kind === kind).length);
});

test('fictional materials are marked around a system', {
  tag: ['@bloomery:VIEWER-PAGE-SKY-007'],
}, async ({ page }) => {
  const s = await start(page);
  const system = systemOf(s.focus);
  const found = await api(page, `/api/exotics?at=${q(system)}`);
  expect(found.systems.length).toBeGreaterThan(0);
  await open(page, link(system, true), 'Neighbourhood');
  await expect(fact(page, 'Aurorite (fictional)')).toHaveText(`${found.systems.length} systems ◇`);
  expect(coloured(await drawn(page), AURORITE)).toBe(found.systems.length);
});
