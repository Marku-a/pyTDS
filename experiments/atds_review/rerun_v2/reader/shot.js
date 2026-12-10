const { chromium } = require('/opt/node-tools/node_modules/playwright');
(async () => {
  const b = await chromium.launch();
  for (const [port, name] of [[8801, 'new'], [8802, 'old']]) {
    const pg = await b.newPage({ viewport: { width: 1200, height: 900 } }); const msgs = [];
    pg.on('console', m => { if (['error', 'warning'].includes(m.type())) msgs.push([m.type(), m.text()]); });
    pg.on('pageerror', e => msgs.push(['pageerror', String(e)]));
    pg.on('requestfailed', r => msgs.push(['reqfail', r.url()]));
    pg.on('response', r => { if (r.status() >= 400) msgs.push(['http' + r.status(), r.url()]); });
    await pg.goto(`http://localhost:${port}/`); await pg.waitForTimeout(2500);
    console.log(name, JSON.stringify(msgs), 'svgs', await pg.locator('svg').count(), 'h', await pg.evaluate('document.body.scrollHeight'));
    await pg.screenshot({ path: `/home/user/pyTDS/experiments/atds_review/rerun_v2/reader/shot_${name}.png`, fullPage: true });
  }
  await b.close();
})();
