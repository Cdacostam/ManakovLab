// UI figure of the article (Fig. 3): the convergence table of the "Errors & convergence"
// panel after running classic-exact with Nx = 512 and 128. Only the table and its notes are captured, at a
// width of 640 CSS px, so that the text prints at about the caption size at the text width.
//   cd src/php && php -S 127.0.0.1:8099 &          # serve the laboratory locally
//   npm i puppeteer-core && CHROME=/path/to/chrome node reproduce/ui/make_figure3.js classic-exact panel_512.png
//   ... node reproduce/ui/make_figure3.js classic-exact panel_128.png 128
const puppeteer = require('puppeteer-core');
(async () => {
  const browser = await puppeteer.launch({ executablePath: process.env.CHROME || '/usr/bin/google-chrome', headless: true,
    args: ['--no-sandbox', '--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--force-color-profile=srgb'] });
  const page = await browser.newPage();
  page.on('dialog', (d) => { console.log('dialog', d.message()); d.dismiss(); });
  page.on('pageerror', (e) => console.log('pageerror', e.message));
  await page.setViewport({ width: 1400, height: 1000, deviceScaleFactor: 2 });
  await page.emulateMediaFeatures([{ name: 'prefers-color-scheme', value: 'light' }]);
  await page.goto('http://127.0.0.1:8099/lab.php', { waitUntil: 'load', timeout: 30000 });
  await page.select('#preset', process.argv[2] || 'classic-exact');
  await new Promise((r) => setTimeout(r, 800));
  if (process.argv[4]) { await page.$eval('#p-Nx', (e, v) => { e.value = v; e.dispatchEvent(new Event('input', { bubbles: true })); e.dispatchEvent(new Event('change', { bubbles: true })); }, process.argv[4]); }
  await page.addStyleTag({ content: '.modebar-container{display:none!important} #conv-table{max-width:640px} #conv-table, #conv-table *{color:#111!important;font-size:15px!important}' });
  console.log('loaded'); await page.click('#run'); console.log('clicked');
  await page.waitForFunction(() => !document.querySelector('#busy').hidden, { timeout: 10000 }).catch(() => console.log('busy never shown'));
  await page.waitForFunction(() => document.querySelector('#busy') && document.querySelector('#busy').hidden, { timeout: 120000 });
  await new Promise((r) => setTimeout(r, 1500));
  await page.click('[data-tab="err"]');
  await new Promise((r) => setTimeout(r, 2000));
  const el = await page.$('#conv-table');
  await el.screenshot({ path: process.argv[3] || 'convergence_panel.png' });
  await page.screenshot({ path: 'full.png', fullPage: false });
  await browser.close();
})();
