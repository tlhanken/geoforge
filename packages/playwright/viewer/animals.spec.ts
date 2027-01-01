import { test } from '@playwright/test';
import { api, climateBody, expect, link, open, q } from './helpers';

test('an animal is found by name or by its sort, on one map', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-028'],
}, async ({ page }) => {
  const body = await climateBody(page);
  const animals = await api(page, `/api/animals?at=${q(body.address)}`);
  await open(page, link(body.address), body.name);
  await expect(page.locator('#layer option[value^="creatures"]')).toHaveCount(1);
  await page.locator('#animalsbutton').click();
  await expect(page.locator('#animals')).toContainText(`${animals.length} kinds of animal`);
  await expect(page.locator('#key .bar')).toBeVisible();

  const sort = page.locator('[data-sort]').first();
  const group = await sort.getAttribute('data-sort');
  await sort.click();
  const like = animals.filter((a: any) => a.group === group);
  await expect(page.locator('#choices [data-animal]')).toHaveCount(Math.min(40, like.length));

  const one = animals[10];
  await page.locator('#animal').fill(one.name);
  await page.locator(`#choices [data-animal="${one.id}"]`).click();
  await expect(page.locator('#animals .picked')).toContainText(one.name);
  await expect(page.locator('#animals .picked dt')).toContainText(['Weight', 'Travels', 'Range']);
  await expect(page.locator('#key b')).toHaveText(`Where the ${one.name.toLowerCase()} lives`);
  expect(page.url()).toContain(one.id);
  await page.locator('#allanimals').click();
  await expect(page.locator('#animals .picked')).toHaveCount(0);
  await page.locator('#animalsbutton').click();
  await expect(page.locator('#animals')).toHaveCount(0);
});

test('a place tells which animals live there', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-029'],
}, async ({ page }) => {
  const body = await climateBody(page);
  const here = (lat: number, lon: number) => api(page, `/api/here?at=${q(body.address)}&lat=${lat}&lon=${lon}`);
  let at = [0, 0];
  let animals: any[] = [];
  for (let lon = -180; lon < 180 && !animals.length; lon += 20) {
    at = [10, lon];
    animals = (await here(10, lon)).animals;
  }
  expect(animals.length).toBeGreaterThan(0);
  await open(page, link(body.address), body.name);
  await page.locator('#place').fill(at.join(', '));
  await page.locator('#find button').click();
  await expect(page.locator('#residents summary')).toHaveText(`${animals.length} animals live here`);
  await page.locator('#residents summary').click();
  await page.locator('#residents [data-animal]').first().click();
  await expect(page.locator('#animals .picked')).toContainText(animals[0].name);
});

test('where an animal lives is painted over its range', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-016'],
}, async ({ page }) => {
  const body = await climateBody(page);
  const [one] = await api(page, `/api/animals?at=${q(body.address)}`);
  await open(page, `${link(body.address)}&map=${q(`creatures/${one.id}`)}&flat=1`, body.name);
  await page.locator('#painting').click();
  await expect(page.locator('#beast')).toHaveValue(one.id);
  await page.locator('#paint [data-here=""]').click();
  await expect(page.locator('#paint')).toContainText('Brush where it does not live.');
  await page.mouse.move(450, 400);
  await page.mouse.down();
  await page.mouse.move(560, 440, { steps: 6 });
  await page.mouse.up();
  await expect(page.locator('#paint')).toContainText('1 stroke not applied yet');
});
