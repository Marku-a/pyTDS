import sys
from playwright.sync_api import sync_playwright
with sync_playwright() as p:
    b=p.chromium.launch()
    for port,name in ((8801,'new'),(8802,'old')):
        pg=b.new_page(viewport={'width':1200,'height':900}); msgs=[]
        pg.on('console',lambda m,msgs=msgs: msgs.append((m.type,m.text)) if m.type in('error','warning') else None)
        pg.on('pageerror',lambda e,msgs=msgs: msgs.append(('pageerror',str(e))))
        pg.on('requestfailed',lambda r,msgs=msgs: msgs.append(('reqfail',r.url)))
        pg.goto(f'http://localhost:{port}/'); pg.wait_for_timeout(2500)
        print(name,msgs, 'svgs',pg.locator('svg').count(), 'h', pg.evaluate('document.body.scrollHeight'))
        pg.screenshot(path=f'/home/user/pyTDS/experiments/atds_review/rerun_v2/reader/shot_{name}.png',full_page=True)
    b.close()
