import { test } from '@playwright/test';
import { expect, drawn, link, open, scene, start, systemOf } from './helpers';

const AURORITE = [255, 64, 160];

test('a system shows its orbits, bodies and rings', {
  tag: ['@bloomery:VIEWER-PAGE-SYSTEMS-001', '@bloomery:VIEWER-PAGE-SYSTEMS-002', '@bloomery:VIEWER-PAGE-SYSTEMS-003'],
}, async ({ page }) => {
  const s = await start(page);
  const sys = await scene(page, systemOf(s.focus));
  const focus = sys.bodies.find((b: any) => b.focus);
  await open(page, link(sys.address), sys.name);
  await expect.poll(async () => (await drawn(page)).globes.filter((src) => src.includes('layer=appearance')).length).toBe(sys.bodies.length);
  const d = await drawn(page);
  const planets = sys.bodies.filter((b: any) => !sys.bodies.some((p: any) => p.key === b.parent)).length;
  const moons = sys.bodies.length - planets;
  expect(d.loops).toBe(planets + moons);
  expect(sys.rings.length).toBeGreaterThan(0);
  expect(d.ringGroups).toBe(sys.rings.length);
  await expect(page.locator('#labels div', { hasText: `${focus.name} ★` })).toHaveCount(1);
});

test('a ringed planet keeps its rings up close', {
  tag: ['@bloomery:VIEWER-PAGE-SYSTEMS-002'],
}, async ({ page }) => {
  const s = await start(page);
  const sys = await scene(page, systemOf(s.focus));
  const ringed = sys.bodies.find((b: any) => b.key === sys.rings[0].parent);
  await open(page, link(ringed.address), ringed.name);
  expect((await drawn(page)).ringGroups).toBe(1);
});

test('fictional finds lead to their bodies', {
  tag: ['@bloomery:VIEWER-PAGE-SYSTEMS-004'],
}, async ({ page }) => {
  const s = await start(page);
  const sys = await scene(page, systemOf(s.focus));
  const find = sys.exotics.find((f: any) => f.address);
  await open(page, link(sys.address), sys.name);
  await page.locator('#panel [data-find]', { hasText: `${find.material}: ${find.place}` }).click();
  const body = await scene(page, find.address);
  await expect(page.locator('#panel h2')).toHaveText(body.name);
});

test('a body is a globe in true colour', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-001'],
}, async ({ page }) => {
  const s = await start(page);
  const sys = await scene(page, systemOf(s.focus));
  const unmade = sys.bodies.find((b: any) => !b.made);
  await open(page, link(unmade.address), unmade.name);
  await expect(page.locator('#panel .note')).toHaveText('Not made: true colour is drawn from what it is.');
  await expect.poll(async () => (await drawn(page)).globes).toEqual([expect.stringContaining('layer=appearance')]);
});

test('a generated body shows each layer', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-002'],
}, async ({ page }) => {
  const s = await start(page);
  const body = await scene(page, s.focus);
  await open(page, link(s.focus), body.name);
  const offered = await page.locator('#layer option').evaluateAll((os) => os.map((o) => (o as HTMLOptionElement).value));
  expect(offered.sort()).toEqual([...body.layers].sort());
  await page.locator('#layer').selectOption('elevation');
  await expect.poll(async () => (await drawn(page)).globes).toEqual([expect.stringContaining('layer=elevation')]);
});

test('a layer can be laid flat as a map', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-003'],
}, async ({ page }) => {
  const s = await start(page);
  const body = await scene(page, s.focus);
  await open(page, link(s.focus), body.name);
  await page.locator('#flat').click();
  await expect.poll(async () => (await drawn(page)).maps).toEqual([expect.stringContaining('layer=appearance')]);
  expect((await drawn(page)).globes).toEqual([]);
  await page.locator('#sphere').click();
  await expect.poll(async () => (await drawn(page)).globes).toEqual([expect.stringContaining('layer=appearance')]);
  expect((await drawn(page)).maps).toEqual([]);
});

test('a body pins its fictional deposits', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-004'],
}, async ({ page }) => {
  const s = await start(page);
  const body = await scene(page, s.focus);
  expect(body.deposits.length).toBeGreaterThan(0);
  await open(page, link(s.focus), body.name);
  await expect(page.locator('#panel dt', { hasText: 'Aurorite (fictional)' })).toBeVisible();
  const pins = async () => (await drawn(page)).sprites.filter((p) => p.rgb.join() === AURORITE.join()).length;
  expect(await pins()).toBe(body.deposits.length);
  await page.locator('#flat').click();
  await expect.poll(pins).toBe(body.deposits.length);
});

test('a body can be made and generated', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-005', '@bloomery:VIEWER-PAGE-BODIES-006'],
}, async ({ page }) => {
  test.setTimeout(240000);
  const s = await start(page);
  const sys = await scene(page, systemOf(s.focus));
  const small = sys.bodies.find((b: any) => !b.made && b.class === 'small body');
  await open(page, link(small.address), small.name);
  await page.locator('#make').click();
  await expect(page.locator('#panel .note')).toHaveText('Made, not generated yet: true colour is drawn from what it is.');
  await page.locator('#gen').click();
  await expect(page.locator('#panel .note')).toContainText('Generating');
  await expect(page.locator('#panel .note')).toHaveText('Generated here: every layer can be shown.', { timeout: 220000 });
  await expect.poll(async () => page.locator('#layer option').count()).toBeGreaterThan(1);
});
