import { test } from '@playwright/test';
import { expect, link, open, q, scene, start, systemOf } from './helpers';

test('opens at the home galaxy', {
  tag: ['@bloomery:VIEWER-PAGE-NAVIGATION-001', '@bloomery:VIEWER-PAGE-NAVIGATION-003'],
}, async ({ page }) => {
  const s = await start(page);
  const home = await scene(page, s.home);
  await open(page, '/', home.name);
  await expect(page).toHaveURL(new RegExp(`#at=${q(s.home).replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}$`));
  await expect(page.locator('#crumbs a')).toHaveText([`Universe ${s.universe}`, home.name]);
});

test('opens at the address in its link', {
  tag: ['@bloomery:VIEWER-PAGE-NAVIGATION-002'],
}, async ({ page }) => {
  const s = await start(page);
  const body = await scene(page, s.focus);
  await open(page, link(s.focus), body.name);
  await expect(page.locator('#layer')).toBeVisible();
});

test('breadcrumbs lead back up', {
  tag: ['@bloomery:VIEWER-PAGE-NAVIGATION-003', '@bloomery:VIEWER-PAGE-NAVIGATION-004'],
}, async ({ page }) => {
  const s = await start(page);
  const body = await scene(page, s.focus);
  const system = await scene(page, systemOf(s.focus));
  await open(page, link(s.focus), body.name);
  await page.locator('#crumbs a', { hasText: new RegExp(`^${system.name}$`) }).click();
  await expect(page.locator('#panel h2')).toHaveText(system.name);
  await expect(page.locator('#near')).toBeVisible();
  await expect(page.locator('#crumbs a.here')).toHaveText(system.name);
  await expect(page).toHaveURL(new RegExp(`#at=${q(system.address).replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}$`));
});

test('back returns to the previous scene', {
  tag: ['@bloomery:VIEWER-PAGE-NAVIGATION-005'],
}, async ({ page }) => {
  const s = await start(page);
  const home = await scene(page, s.home);
  await open(page, '/', home.name);
  await page.locator('#crumbs a', { hasText: `Universe ${s.universe}` }).click();
  await expect(page.locator('#panel h2')).toHaveText(`Universe ${s.universe}`);
  await page.goBack();
  await expect(page.locator('#panel h2')).toHaveText(home.name);
});

test('a bad address says why and keeps the scene', {
  tag: ['@bloomery:VIEWER-PAGE-NAVIGATION-006'],
}, async ({ page }) => {
  const s = await start(page);
  const home = await scene(page, s.home);
  await open(page, '/', home.name);
  await page.evaluate(() => { location.hash = '#at=nowhere'; });
  await expect(page.locator('#tip')).not.toBeEmpty();
  await expect(page.locator('#panel h2')).toHaveText(home.name);
});

test('search finds a body and opens it', {
  tag: ['@bloomery:VIEWER-PAGE-SEARCH-001', '@bloomery:VIEWER-PAGE-SEARCH-002'],
}, async ({ page }) => {
  const s = await start(page);
  const home = await scene(page, s.home);
  const body = await scene(page, s.focus);
  await open(page, '/', home.name);
  await page.locator('#search').fill(body.name);
  const hit = page.locator('#hits div', { hasText: body.name }).first();
  await expect(hit).toBeVisible();
  await expect(hit.locator('small')).toContainText('body');
  await hit.click();
  await expect(page.locator('#panel h2')).toHaveText(body.name);
  await expect(page.locator('#hits')).toBeHidden();
});

test('search takes an address', {
  tag: ['@bloomery:VIEWER-PAGE-SEARCH-002', '@bloomery:VIEWER-PAGE-SEARCH-003'],
}, async ({ page }) => {
  const s = await start(page);
  const home = await scene(page, s.home);
  const system = await scene(page, systemOf(s.focus));
  await open(page, '/', home.name);
  await page.locator('#search').fill(system.address);
  await expect(page.locator('#hits div').first()).toBeVisible();
  await page.locator('#search').press('Enter');
  await expect(page.locator('#panel h2')).toHaveText(system.name);
});

test('search says when nothing matches', {
  tag: ['@bloomery:VIEWER-PAGE-SEARCH-004'],
}, async ({ page }) => {
  const s = await start(page);
  const home = await scene(page, s.home);
  await open(page, '/', home.name);
  await page.locator('#search').fill('zzqxqz');
  await expect(page.locator('#hits')).toContainText('No match among what is known nearby');
});
