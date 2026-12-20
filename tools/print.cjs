/* Typeset the Markdown volumes with locally installed Playwright / Chromium.
   The browser may only read local assets. PDF page destinations are recorded
   before the final bookmark pass in bind.py. */
const {chromium} = require("playwright");
const fs = require("node:fs");
const path = require("node:path");
const {pathToFileURL} = require("node:url");
const source = path.resolve(__dirname, "..");
const dir = path.join(source, "build", "raw");
const target = pathToFileURL(path.resolve(__dirname, "print.html")).href;
const requested = process.argv.slice(2);
fs.mkdirSync(dir,{recursive:true});
async function typeset({id,start}) {
  const doc = window.HP.docs[id];
  const {inline,tidy,esc,show} = window.FMT;
  document.title = doc.title;
  const rect = el => el.getBoundingClientRect();
  const sheet = (j,chapter) => {
    const page = document.createElement("section");
    const status = doc.group===doc.code ? doc.code : doc.group+"　"+doc.code;
    page.className="sheet";
    page.innerHTML='<header><b><a href="https://proof.invalid/contents">HENDERSON</a> <span class="marker">/ &nbsp; '+esc(status)+'</span></b><span>'+
      esc(chapter)+'</span></header><main class="article '+id+'"></main>'+
      '<footer><span>v1.0.0　 / 　AI 推导与验证　·　候选证明待复核</span><b>'+
      String(j).padStart(2,"0")+' &nbsp; / &nbsp; <span class="np"></span> <span class="folio">'+(start+j-1)+'</span></b></footer>';
    document.body.append(page);
    return page;
  };
  const probe=sheet(0,""), boot=probe.querySelector("main");
  boot.innerHTML=show(doc,true);
  const items = Array.from(boot.children);
  if (items.length!==doc.body.length) throw Error(id+" block count");
  const initialMath=boot.querySelectorAll(".katex").length;
  // Load fonts used anywhere in the volume, including those first needed late.
  void boot.offsetHeight;
  await document.fonts.ready;
  const eqs=[...boot.querySelectorAll(".eq .katex-display>.katex")];
  // Measure the natural width, including the side reserved for a tag.
  for(const k of eqs) k.style.minWidth="0px";
  const widths=eqs.map(k=>[k,rect(k).width/parseFloat(getComputedStyle(k).fontSize)]);
  for(const [k,width] of widths){
    k.style.minWidth="";
    if(width>1) k.style.fontSize="min(1.1em,"+((rect(boot).width-3)/width).toFixed(3)+"px)";
  }
  for(const n of boot.querySelectorAll(".tbl")){
    let k=1;
    while(n.scrollWidth > n.clientWidth+1 && k>.72){k-=.025;n.style.fontSize=k+'em';}
  }
  const H=rect(boot).height;
  const h=items.map((e,i)=>{
    const r=rect(e), row=doc.body[i];
    return {k:row[0],ln:row[1],id:row[2],start:r.top,end:r.bottom,text:tidy(row[3]).slice(0,72),tail:row[3].slice(-15)};
  });
  const n=h.length;
  const cutCost=j=>{
    if (j===n) return 0;
    const prev=h[j-1], next=h[j];
    if(/^h/.test(prev.k)||prev.k==='title'||prev.ln===3||prev.ln===5)return 2000;
    if(next.k==='h1')return -2.6;
    if(/^h/.test(next.k))return -1.2;
    if(next.id.startsWith("th-"))return -.82;
    let v=0;
    if(next.k==="eq")v+=prev.k==='eq'?1:16;
    if(/(则有|满足|得到|可得|有下式|可以取|记作|取为|因此|可写为|给出|不超过|为|于是|即|令|设|所以|，|、)$/.test(prev.tail))v+=3.6;
    if(/^(其中|即|这里|这时|末项|前者|后者|它们|以上|这个|由此|右端|后两|第一项|第一行|第二行|最后一项|故有|两项|式中|左边|右边)/.test(next.text))v+=2.9;
    return v;
  };
  const solution=[{p:-1,c:0}];
  for(let j=1;j<=n;j++){
    let best={p:-1,c:Infinity};
    for(let i=j-1;i>=0;i--){
      const ratio=(h[j-1].end-h[i].start)/H;
      if(ratio>1.158 && j-i>1)break;
      const cost=solution[i].c+cutCost(j)+1.2+Math.pow(ratio-.919,2)*(j===n?58:107)+Math.max(0,ratio-1.015)*74+(j===n&&ratio<.27?10:0);
      if(cost<best.c)best={p:i,c:cost};
    }
    solution[j]=best;
  }
  let cuts=[];
  for(let j=n;j>0;){
    const i=solution[j].p;if(i<0)throw Error(id+' pagination failed');
    cuts.unshift([i,j]);j=i;
  }
  if(id==="Overview"){
    const points = [0,...h.map((b,i)=>b.k==='h1'?i:-1).filter(i=>i>0),n];
    cuts=points.slice(0,-1).map((x,i)=>[x,points[i+1]]);
  }
  probe.remove();
  let rows=[],chapter=doc.title;
  for(const [i,j] of cuts){
    if(h[i].k==='h2')chapter=h[i].text;
    const s=sheet(rows.length+1,chapter);
    const m=s.querySelector('main');
    m.append(...items.slice(i,j));
    const layout=(f,r)=>{
      m.style.fontSize=f.toFixed(3)+'px';m.style.lineHeight=r.toFixed(3);
      return rect(m).bottom-rect(m.lastElementChild).bottom;
    };
    let f=id==="Overview"?16:15.35, r=1.77;
    let gap=layout(f,r);
    if(gap>80){
      while(gap>76 && r<1.91){r+=.035;gap=layout(f,r);}
      while(gap>87 && f<(id==="Overview"?17.55:16.59)){f+=.12;gap=layout(f,r);}
    }
    while(gap<6 && r>1.59){r-=.025;gap=layout(f,r);}
    while(gap<6 && f>13.30){f-=.07;gap=layout(f,r);}
    const markers=[];
    for(let b=i;b<j;b++){
      if(h[b].k==='h2')chapter=h[b].text;
      if(/^h/.test(h[b].k)||h[b].k==='title'||h[b].id)
        markers.push([h[b].k,h[b].ln,h[b].id,h[b].text,Math.round(rect(items[b]).top-rect(s).top)]);
    }
    rows.push({page:rows.length+1,start:h[i].ln,end:h[j-1].ln,size:+f.toFixed(2),
      leading:+r.toFixed(3),gap:Math.round(gap),first:h[i].text,last:h[j-1].text,markers});
  }
  for(const el of document.querySelectorAll('.np'))el.textContent=String(rows.length).padStart(2,'0');
  window.scrollTo(0,0);await document.fonts.ready;
  const small=[],problems=[];
  for(const [j,node] of Array.from(document.querySelectorAll('main')).entries()){
    const cap=rect(node);
    for(const el of node.querySelectorAll('.eq .katex-display>.katex')){
      const px=parseFloat(getComputedStyle(el).fontSize);
      const tag=el.querySelector('.katex-html>.tag');
      if(tag) {
        const end=Math.max(...[...el.querySelectorAll('.katex-html>.base')].map(b=>rect(b).right));
        if(end>rect(tag).left-2)problems.push([j+1,el.closest('.eq').dataset.line,'tag overlap',Math.round(end-rect(tag).left)]);
      }
      if(px<12.9)small.push([j+1,el.closest('.eq').dataset.line,+px.toFixed(2)]);
    }
    for(const el of node.querySelectorAll('.base,.tag,.tbl,td,th,p,h1,h2,h3,h4,.item,code,.eq,a')){
      const b=rect(el),x=b.left-cap.left,y=b.top-cap.top,r=b.right-cap.right,t=b.bottom-cap.bottom;
      if(x< -1.5||y< -2||r>1.5||t>1.5) {
        const key=el.closest('[data-line]')?.dataset.line;
        problems.push([j+1,key,el.className,[x,y,r,t].map(Math.round)]);
      }
    }
  }
  const math=document.querySelectorAll('.katex').length;
  if(initialMath!==math)throw Error("A formula was lost in layout "+id);
  return {id,start,title:doc.title,blocks:n,math,small,problems,rows};
}
(async()=>{
  const options={headless:true,args:['--disable-background-networking','--no-first-run','--disable-sync','--disable-extensions']};
  const mac="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome";
  if(process.env.CHROME_PATH) options.executablePath=process.env.CHROME_PATH;
  else if(fs.existsSync(mac))options.executablePath=mac;
  const browser=await chromium.launch(options);
  try{
    let queue=requested.slice();
    if(!queue.length){
      const page=await browser.newPage();await page.goto(target);
      queue=await page.evaluate(()=>Object.values(HP.docs).map(d=>d.id));
      await page.close();
    }
    let start=4;
    for(const id of queue){
      if(!/^[A-Za-z0-9]+$/.test(id))throw Error('bad id');
      const page=await browser.newPage({viewport:{width:1040,height:1340}});
      const errors=[];
      page.on('pageerror',e=>errors.push(e.toString()));
      await page.route('**/*',route=>route.request().url().startsWith("file:")?route.continue():route.abort());
      await page.emulateMedia({media:'print'});
      await page.goto(target);
      if(requested.length) {
        const previous=JSON.parse(fs.readFileSync(path.join(dir,id+'.json')));
        if(!previous.start)throw Error("Run the full edition first");
        start=previous.start;
      }
      const info=await page.evaluate(typeset,{id,start});
      start+=info.rows.length;
      if(errors.length)throw Error(errors.join('\n'));
      fs.writeFileSync(path.join(dir,id+'.json'),JSON.stringify(info));
      console.log(id,info.rows.length,'pages',info.math,'formulas',info.problems.length,'outside',info.small.length,'small',info.problems.slice(0,3),info.small.slice(0,3));
      await page.pdf({path:path.join(dir,id+'.pdf'),preferCSSPageSize:true,printBackground:true,tagged:false,outline:false,margin:{top:0,left:0,right:0,bottom:0}});
      await page.close();
    }
  } finally {await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
