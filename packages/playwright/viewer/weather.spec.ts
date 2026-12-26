// The date the sky and the weather share, and the weather of a body on it.
import { test } from '@playwright/test';
import { api, climateBody, drawn, expect, link, open, q } from './helpers';

const told = (page: any) => page.evaluate(() => (window as any).geoforge.weather.told?.when);

/** Open the weather of the climate body, at `more` (the link's further parts). */
async function openWeather(page: any, more = '') {
  const body = await climateBody(page);
  await open(page, `${link(body.address)}&weather=1${more}`, `The weather of ${body.name}`);
  await expect(page.locator('#date')).toBeVisible();
  return body;
}

test('a date is typed, in local days or Earth days', {
  tag: ['@bloomery:VIEWER-PAGE-DATES-001', '@bloomery:VIEWER-PAGE-DATES-002'],
}, async ({ page }) => {
  test.setTimeout(120000);
  await openWeather(page);
  await page.locator('#day').fill('65');
  await page.locator('#day').press('Enter');
  await expect.poll(async () => (await told(page))?.local.day).toBe(65);
  const then = await told(page);
  await page.locator('#datein').selectOption('earth');
  await expect(page.locator('#day')).toHaveValue(String(then.earth.day));
  expect((await told(page)).day).toBe(then.day);
  await page.locator('#date [data-step="1"]').click();
  await expect.poll(async () => (await told(page)).earth.day).toBe(then.earth.day + 1);
  await page.locator('#year').fill('2');
  await page.locator('#year').press('Enter');
  await expect.poll(async () => (await told(page)).earth.year).toBe(2);
  await expect(page.locator('#told')).toContainText(`Earth year 2, day ${then.earth.day + 1}`);
  await page.locator('#present').click();
  await expect.poll(async () => (await told(page)).day).toBe(0);
});

test('a link carries its date, and a date that cannot be is refused', {
  tag: ['@bloomery:VIEWER-PAGE-DATES-003', '@bloomery:VIEWER-PAGE-DATES-004'],
}, async ({ page }) => {
  test.setTimeout(120000);
  await openWeather(page, '&on=local:1:12');
  await expect.poll(async () => (await told(page))?.local).toMatchObject({ year: 1, day: 12 });
  await page.locator('#date [data-step="-1"]').click();
  await expect.poll(async () => (await told(page)).local.day).toBe(11);
  await expect.poll(() => decodeURIComponent(page.url())).toContain('on=local:1:11');
  await page.locator('#day').fill('');
  await page.locator('#day').press('Enter');
  await expect(page.locator('#date .why')).toContainText('no date');
  await expect(page.locator('#day')).toHaveValue('11');
  await page.reload();
  await expect.poll(async () => (await told(page))?.local).toMatchObject({ year: 1, day: 11 });
});

test('the weather lies over the world, its storms listed', {
  tag: ['@bloomery:VIEWER-PAGE-WEATHER-001'],
}, async ({ page }) => {
  test.setTimeout(120000);
  const body = await climateBody(page);
  await open(page, link(body.address), body.name);
  await page.locator('#weather').click();
  await expect(page.locator('#panel h2')).toHaveText(`The weather of ${body.name}`);
  await expect.poll(async () => (await drawn(page)).globes.join()).toContain('/api/weathermap');
  const { storms } = await api(page, `/api/weather?at=${q(body.address)}&on=0`);
  await expect(page.locator('#storms li')).toHaveCount(storms.length);
  await page.locator('#flat').click();
  await expect.poll(async () => (await drawn(page)).maps.join()).toContain('/api/weathermap');
  for (const s of storms) await expect(page.locator('#storms')).toContainText(s.name);
  await page.keyboard.press('Escape');
  await expect(page.locator('#panel h2')).toHaveText(body.name);
});

test('a place tells its ten days, and its sky the same date', {
  tag: ['@bloomery:VIEWER-PAGE-WEATHER-002', '@bloomery:VIEWER-PAGE-WEATHER-003'],
}, async ({ page }) => {
  test.setTimeout(120000);
  const body = await openWeather(page, '&flat=1&on=local:0:40');
  await expect.poll(async () => (await drawn(page)).maps.length).toBe(1);
  const box = page.viewportSize()!;
  await page.mouse.click(box.width * 0.35, box.height * 0.45);
  await expect(page.locator('#days tbody tr')).toHaveCount(10);
  await expect(page.locator('#days tbody tr').first()).toContainText('40');
  await page.locator('#days tbody tr').nth(3).click();
  await expect.poll(async () => (await told(page)).local.day).toBe(43);
  await expect(page.locator('#days tbody tr').first()).toContainText('43');
  const here = (await page.locator('#panel h3').first().textContent())!.match(/[\d.]+°[NS] [\d.]+°[EW]/)![0];
  await page.locator('#skyhere').click();
  await expect(page.locator('#panel h2')).toHaveText(`The sky of ${body.name}`);
  await expect(page.locator('#told')).toContainText('Local year 0, day 43');
  await expect(page.locator('#panel .sub')).toContainText(here);
  await page.locator('#weatherhere').click();
  await expect(page.locator('#days tbody tr').first()).toContainText('43');
  await expect(page.locator('#panel h3').first()).toContainText(here);
});
