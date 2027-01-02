import { test } from '@playwright/test';
import { api, climateBody, expect, link, open, q } from './helpers';

test('an animal is chosen from a drop-down searched by name or sort, on one map', {
  tag: ['@bloomery:VIEWER-PAGE-BODIES-028'],
}, async ({ page }) => {
  const body = await climateBody(page);
  const animals = await api(page, `/api/animals?at=${q(body.address)}`);
  await open(page, link(body.address), body.name);
  await expect(page.locator('#layer option[value^="creatures"]')).toHaveCount(1);
  await page.locator('#animalsbutton').click();
  await expect(page.locator('#animal')).toHaveText(`All ${animals.length} kinds of animal`);
  await expect(page.locator('#key .bar')).toBeVisible();

  // In order of name, after the way back to them all.
  const rows = page.locator('#picks [data-pick]');
  const names = async () => (await rows.evaluateAll((all) => all.map((r) => r.firstChild!.textContent!))) as string[];
  await page.locator('#animal').click();
  await expect(rows).toHaveCount(animals.length + 1);
  const [first, ...rest] = await names();
  expect(first).toBe('All animals');
  expect(rest).toEqual([...rest].sort((a, b) => a.localeCompare(b)));

  // By its sort, then by its name.
  const search = page.locator('#picker input');
  await search.fill('birds');
  const birds = animals.filter((a: any) => a.group === 'bird').map((a: any) => a.name);
  expect(await names()).toEqual(expect.arrayContaining(birds));
  expect((await names()).length).toBeLessThan(animals.length);
  const one = animals[10];
  await search.fill(one.name);
  await search.press('Enter');
  await expect(page.locator('#picker')).toBeHidden();
  await expect(page.locator('#animal')).toHaveText(one.name);
  await expect(page.locator('#animals dt')).toContainText(['Weight', 'Travels', 'Range']);
  await expect(page.locator('#key b')).toHaveText(`Where the ${one.name.toLowerCase()} lives`);
  expect(page.url()).toContain(one.id);

  // Pressed again it closes, and its first line goes back to them all.
  await page.locator('#animal').click();
  await page.locator('#animal').click();
  await expect(page.locator('#picker')).toBeHidden();
  await page.locator('#animal').click();
  await rows.first().click();
  await expect(page.locator('#animals dt')).toHaveCount(0);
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
  await expect(page.locator('#residents')).toContainText(`${animals.length} animal`);
  await page.locator('#residents').click();
  await expect(page.locator('#picks [data-pick]')).toHaveCount(animals.length);
  const [one] = [...animals].sort((a, b) => a.name.localeCompare(b.name));
  await expect(page.locator('#picks [data-pick]').first()).toHaveText(one.name + one.told);
  await page.locator('#picks [data-pick]').first().click();
  await expect(page.locator('#animal')).toHaveText(one.name);
});

test('where an animal lives is painted over its range', {
  tag: ['@bloomery:VIEWER-PAGE-PAINTING-016'],
}, async ({ page }) => {
  const body = await climateBody(page);
  const [one] = await api(page, `/api/animals?at=${q(body.address)}`);
  await open(page, `${link(body.address)}&map=${q(`creatures/${one.id}`)}&flat=1`, body.name);
  await page.locator('#painting').click();
  await expect(page.locator('#beast')).toHaveText(one.name);
  await page.locator('#beast').click();
  await page.locator('#picker input').fill(one.name);
  await page.locator(`#picks [data-pick="${one.id}"]`).click();
  await expect(page.locator('#beast')).toHaveText(one.name);
  await page.locator('#paint [data-here=""]').click();
  await expect(page.locator('#paint')).toContainText('Brush where it does not live.');
  await page.mouse.move(450, 400);
  await page.mouse.down();
  await page.mouse.move(560, 440, { steps: 6 });
  await page.mouse.up();
  await expect(page.locator('#paint')).toContainText('1 stroke not applied yet');
});
