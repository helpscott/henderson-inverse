/* Traverse the built reader offline. Only the local file: protocol is permitted. */
const {chromium}=require("playwright");
const {pathToFileURL}=require("node:url");
const path=require("node:path");
const fs=require("node:fs");
const {strict:assert}=require("node:assert");
(async()=>{
  const root=path.resolve(__dirname,'..');
  const target=pathToFileURL(path.resolve(root,"index.html")).href;
  const mac="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome";
  const opts={headless:true,args:['--disable-background-networking','--disable-sync','--no-first-run','--disable-extensions']};
  if(process.env.CHROME_PATH)opts.executablePath=process.env.CHROME_PATH;
  else if(fs.existsSync(mac))opts.executablePath=mac;
  const browser=await chromium.launch(opts);
  const errors=[],network=[],bad=[];
  try{
    const page=await browser.newPage({viewport:{width:1350,height:890}});
    page.setDefaultTimeout(16000);
    page.on('pageerror',e=>{errors.push(e.message);console.error(e.message.slice(0,240))});
    page.on('requestfailed',r=>{if(r.failure()?.errorText!=='net::ERR_ABORTED')errors.push(r.url())});
    await page.route('**/*',route=>{
      const url=route.request().url();
      if(/^(file:|data:)/.test(url))return route.continue();
      network.push(url);return route.abort();
    });
    await page.goto(target);
    const ready=async key=>{
      await page.waitForFunction(x=>document.querySelector('#article').dataset.ready===x,key);
    };
    await ready('Guide/L1');
    const go=async (k,n=1)=>{
      const dest=k+'/L'+n;
      await page.evaluate(d=>{location.hash=d},dest);
      await ready(dest);
    };
    const shots=async (name)=>{
      if(!process.env.CAPTURE_DIR)return;
      fs.mkdirSync(process.env.CAPTURE_DIR,{recursive:true});
      await page.screenshot({path:path.resolve(process.env.CAPTURE_DIR,name+'.png')});
    };
    await shots('desk');
    const cases=[['ME21','ME',0],['定理 I.1','Vol1',0],['式 IV.4','Vol4',0],
                 ['式 H3','H',38],['引理 H3','H',96],['定理 Z1','Vol3',25],['引理 H4','H',426],
                 ['定理 III.1','Vol3',25],['式 V.12','Vol5',172],['ME L313','ME',313],['H-R','HR',1],
                 ['AK9a','AK',0],['ME35','ME',0],['推论 I.5','Vol1',0],['定理 II.1','Vol2',0],['定理 VI.2','Vol6',0]];
    await page.click('#support');
    assert.equal(await page.locator('#shelf a').count(),12);
    await page.click('#main');
    assert.equal(await page.locator('#shelf a').count(),9);
    for(const [q,k,n] of cases){
      await page.fill('#search',q);
      const ref=await page.locator('#shelf .result').first().getAttribute('href');
      assert.equal(ref.split('/')[0],'#'+k,q);
      if(n)assert.equal(ref,'#'+k+'/L'+n,q);
      await page.press('#search','Enter');
      await ready(ref.slice(1));
      assert.equal(await page.locator('#jump').innerText(),ref.split('/')[1],q);
    }
    await page.fill('#search','');
    let info=await page.evaluate(()=>Object.values(HP.docs).map(d=>[d.id,[d.body[0][1]]]));
    assert.equal(info.length,21);
    let chunks=0,blocks=0,math=0,links=0;
    for(const width of [1350,880,390]){
      await page.setViewportSize({width,height:846});
      let rows=0;
      for(const [k,starts] of info)for(const ln of starts){
        await go(k,ln);
        const stats=await page.evaluate(({k,ln})=>{
          const doc=HP.docs[k],src=document.querySelector('#article');
          const list=[...src.children],err=[];
          if(!src.querySelector('.roles')?.textContent.includes('AI'))err.push('missing disclosure');
          if(!document.getElementById('L'+ln))err.push('missing start');
          if(document.querySelector('.katex-error'))err.push('formula error');
          if(document.documentElement.scrollWidth>innerWidth+1)err.push('viewport overflow');
          const dest=(PAGES[k]||[]).findLast(([n,p])=>n<=ln);
          if(dest){
            const expected=(doc.pdf||'Henderson-six.pdf')+'#page='+dest[1];
            const value=document.querySelector('#pdf').getAttribute('href');
            if(expected!==value)err.push('page mismatch '+expected+' '+value);
          }
          let hrefs=0;
          for(const a of document.querySelectorAll('a[href^="#"]')){
            if(a.hash==='#content')continue;
            const [peer,l]=a.hash.slice(1).split('/L');
            if(!HP.docs[peer]||l&& !HP.docs[peer].body.some(r=>r[1]===+l))err.push('missing '+a.hash);
            hrefs++;
          }
          for(const el of src.querySelectorAll('.eq .katex-display>.katex')){
            const tag=el.querySelector('.katex-html>.tag');
            if(!tag)continue;
            const end=Math.max(...[...el.querySelectorAll('.katex-html>.base')].map(b=>b.getBoundingClientRect().right));
            if(end>tag.getBoundingClientRect().left+.1)err.push('tag collision L'+el.closest('.eq').dataset.line);
          }
          return {issues:err.slice(0,4), n:list.length,m:src.querySelectorAll('.katex').length,hrefs};
        },{k,ln});
        if(stats.issues.length)bad.push([width,k,ln,...stats.issues]);
        rows+=stats.n;
        if(width===1350){blocks+=stats.n;math+=stats.m;links+=stats.hrefs;chunks++}
      }
      assert.equal(rows,await page.evaluate(()=>Object.values(HP.docs).reduce((a,d)=>a+d.body.length,0)));
      console.log('Traversed',info.length,'documents at width',width,'px. Blocks',rows);
    }
    await go('Vol1',1);await shots('mobile');
    await page.click('#menu');
    await page.fill('#search','AK17');
    await page.locator('#shelf .result').first().click();
    await page.waitForFunction(()=>document.querySelector('#article').dataset.ready.startsWith('AK/'));
    assert(!await page.locator('body').evaluate(el=>el.classList.contains('open')));
    await shots('mobile-eq');
    await page.setViewportSize({width:1400,height:900});
    await page.keyboard.press('Escape');
    await go('Vol1');
    const a=page.locator('.article a[href^="#ME/L"]').first();
    const key=(await a.getAttribute('href')).slice(1);
    await a.click();await ready(key);await shots('jump');
    await page.goBack();await ready('Vol1/L1');
    await page.keyboard.press('/');
    assert(await page.locator('#search').evaluate(el=>el===document.activeElement));
    await page.evaluate(()=>{location.hash='V.12'});
    await ready('Vol5/L172');
    assert.equal(await page.locator('#pdf').getAttribute('href'),'Henderson-six.pdf#page=41');
    await page.locator('.shelfFoot a[href="#Review"]').click();
    await ready('Review/L1');
    await page.locator('#article a[href="#Ref"]').first().click();
    await ready('Ref/L1');
    assert.deepEqual(errors,[]);assert.deepEqual(network,[]);
    console.log('Checks:',cases.length,'search targets,',chunks,'parts,',math,'formulas and',blocks,'source blocks.');
    assert.equal(math,5386);
    assert.equal(await page.evaluate(()=>Object.keys(HP.tags).length),441);
    if(bad.length)console.log('Layout mismatches',bad.length,JSON.stringify(bad.slice(0,18)));
    assert.equal(bad.length,0);
    console.log('PASS  No missing links, off-device requests, parse errors, tag overlap or viewport overflow.');
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});

