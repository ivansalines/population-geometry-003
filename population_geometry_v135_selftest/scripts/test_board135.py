"""Optional local UI regression checks. Requires Playwright for Python plus a Chromium browser."""
from pathlib import Path
import sys, os
from playwright.sync_api import sync_playwright
def test(p,html):
    page=p.new_page(viewport={'width':1180,'height':910})
    errors=[]
    page.on('pageerror',lambda e: errors.append(str(e)))
    page.goto(html.resolve().as_uri())
    page.wait_for_selector('#shift text',timeout=8000)
    if len(sys.argv)>2:page.screenshot(path=sys.argv[2],full_page=True)
    stats=page.evaluate("""() => {
      let count=0;
      const check=()=>{
        if(document.body.innerText.match(/NaN|undefined|Infinity/)||[...document.querySelectorAll('svg')].some(s=>s.outerHTML.match(/NaN|undefined|Infinity/)))throw Error('nonfinite')
        if(!document.getElementById('pin')||!$('shift').children.length)throw Error('missing plot')
      };
      for(let f of cases) {
       for(let k of ['bridge','model','panels','tol'])$(k).value=f[({bridge:'x',panels:'n'})[k]||k];
       for(let v of ['32','16']){
          $('order').value=v;refresh();check();
          for(let mode of ['top','window','dip','all']){
            $('range').value=mode;profile();
            if(mode==='all' && vis.length!==(pre?173:345))throw Error('mesh');
            check();count++;
          }
          $('range').value='top';
       }
      }
      $('direction').value='backward';$('range').value='all';refresh();
      $('profile').querySelector('circle').dispatchEvent(new MouseEvent('click'));if(+$('pos').value!==0)throw Error('click');
      $('next').click();if(+$('pos').value!==1)throw Error('step');
      move(999);if(+$('pos').value!==vis.length-1)throw Error('last');
      return [payload.mode,cases.length,count]
    }""")
    page.set_viewport_size({'width':386,'height':830})
    assert page.evaluate('document.documentElement.scrollWidth <= innerWidth'), 'mobile page overflow'
    assert not errors,errors
    print('PASS',stats,'case and order selections, ranges, point selection, mobile overflow')
    page.close()
if __name__=='__main__':
    with sync_playwright() as pw:
        browser=pw.chromium.launch(executable_path=os.getenv('CHROMIUM_PATH'),headless=True)
        test(browser,Path(sys.argv[1]))
        browser.close()
