/* The complete data set is embedded in library.js. No server or network is used. */
(()=>{
  "use strict";
  const $=id=>document.getElementById(id);
  const {docs,tags}=window.HP, {esc,tidy}=FMT;
  const list=Object.values(docs);
  const byName=new Map(list.map(d=>[d.id.toUpperCase(),d.id]));
  const mobile=()=>matchMedia('(max-width:862px)').matches;
  const clean=s=>s.toLowerCase().replace(/[ \n　()（）\[\]$*]/g,"");
  const groupName={'总览':'导读','主稿':'六篇主稿','共用':'共用证明','技术':'长程构造与附录 K','附录':'第四篇技术附录','复核':'复核与文献'};
  const support=d=>['共用','技术','附录'].includes(d.group);
  const index=[], exact=new Map();
  byName.set('H-R','HR');
  const add=(q,hit,boost=0)=>{
    q=clean(q);
    if(!q)return;
    let current=exact.get(q);
    if(!current || current.boost<boost)exact.set(q,{...hit,boost});
  };
  const href=(d,l)=>'#'+d.id+(l?'/L'+l:'');
  const label=d=>d.code+'　'+d.title;
  const keyFor=(d,l)=>d.id+' L'+l;
  for(const d of list){
    const topic={d,line:1,t:d.title};add(d.id,topic,8);add(d.code,topic,7);
    d.head=[];
    const entries=d.body.map(([k,line,id,t])=>{
      const entry={d,line,t,plain:clean(t),id};
      if(k==='eq'&&id){
        const name=id.slice(3);
        add('式'+name,entry,8);add(name,entry,5);
      }
      if(id.startsWith('th-')){
        const prefix=(t.match(/定理|引理|推论|命题组?|结论|例/)||['定理'])[0];
        const name=id.slice(3);
        add(prefix+name,entry,9);add(name,entry,4);
        if(name==='III.1'){add('定理Z1',entry,9);add('Z1',entry,5)}
        d.head.push([line,prefix+' '+name,1]);
      }
      if(/^h[1-3]$/.test(k))d.head.push([line,tidy(t),k==='h3'?1:0]);
      return entry;
    });
    index.push(...entries);
  }
  let state={id:'',tab:'main',line:1}, nonce=0, marked=null, scrolling=false;
  let currentBlocks=[],curHeading='',toastTimer;
  function tab(t){
    state.tab=t;
    for(const id of ['main','support','found'])$(id).setAttribute('aria-pressed',String(id===t));
    if(t==='found')return search();
    let prev='',html='';
    for(const d of list){
      if(support(d)!==(t==='support'))continue;
      if(prev!==d.group){
        html+='<div class="label">'+groupName[d.group]+'</div>';
        prev=d.group;
      }
      html+='<a class="'+t+'" href="'+href(d)+'" data-id="'+d.id+'" title="'+esc(d.title)+'"'+
        (state.id===d.id?' aria-current="page"':'')+'><span class="code">'+esc(d.code)+'</span><span>'+
        esc(d.short)+'</span></a>';
    }
    $('shelf').innerHTML=html;
    const hit=$('shelf').querySelector('[aria-current]');
    if(hit){
      const a=hit.getBoundingClientRect(),b=$('shelf').getBoundingClientRect();
      if(a.bottom>b.bottom||a.top<b.top)$('shelf').scrollTop+=a.top-b.top-b.height*.36;
    }else $('shelf').scrollTop=0;
  }

  function search(){
    const raw=$('search').value.trim(),q=clean(raw),node=$('shelf');
    if(!q){node.innerHTML='<p class="help">输入关键词、定理或式号。“引理 H3”和“式 H3”分开检索。也可用“ME L313”查找源文。</p>';return}
    const hits=[], unique=new Set();
    const put=(d,line,t)=>{
      const k=d.id+'@'+line;
      if(unique.has(k)||hits.length>=60)return;
      hits.push({d,line,t});unique.add(k);
    };
    let m=raw.match(/^([a-z\d-]+)\s*(?:\/L| L|:|：|#L)\s*(\d+)$/i);
    if(m){
      const d=docs[byName.get(m[1].toUpperCase())];
      if(d){
        const ln=+m[2],rown=d.body.findLast(r=>r[1]<=ln);
        if(rown && ln<=d.body.at(-1)[1])put(d,rown[1],rown[3]);
      }
    }
    const direct=exact.get(q);
    if(direct)put(direct.d,direct.line,direct.t);
    const eq=exact.get('式'+q), th=exact.get('定理'+q)||exact.get('引理'+q)||exact.get('命题'+q);
    for(const hit of [eq,th])if(hit)put(hit.d,hit.line,hit.t);
    for(const d of list)if(clean(d.title).includes(q))put(d,1,d.title);
    for(const row of index){
      if(hits.length>=60)break;
      if(row.plain.includes(q))put(row.d,row.line,row.t);
    }
    let html='<div class="label">'+ (hits.length?'匹配位置　'+hits.length+(hits.length===60?'＋':''):'未找到匹配项')+'</div>';
    for(const {d,line,t} of hits){
      const text=tidy(t).replace(/\s+/g,' ');
      const pos=Math.max(0,text.toLowerCase().indexOf(raw.toLowerCase())-24);
      html+='<a class="result" href="'+href(d,line)+'"><b>'+esc(keyFor(d,line))+'　'+esc(d.group)+'</b><span>'+
        esc((pos?'…':'')+text.slice(pos,pos+115))+'</span></a>';
    }
    node.innerHTML=html;
    node.scrollTop=0;
  }
  function pane(open){
    const value=Boolean(open&&mobile());
    document.body.classList.toggle('open',value);
    $('menu').setAttribute('aria-expanded',String(value));
    $('shade').hidden=!value;
  }
  function setLine(d,line){
    state.line=line;
    $('jump').textContent='L'+line;
    const p=(PAGES[d.id]||[]).findLast(row=>row[0]<=line);
    $('pdf').hidden=!p;
    if(p){
      $('pdf').href='Henderson-six.pdf'+'#page='+p[1];
      $('pdf').textContent='PDF '+p[1];
      $('pdf').target='_blank';$('pdf').rel='noopener';
    }
    const h=d.head.findLast(r=>r[0]<=line);
    const id=h?String(h[0]):'';
    if(curHeading!==id){
      if(curHeading)$('toc').querySelector('[data-head="'+curHeading+'"]')?.classList.remove('active');
      if(id)$('toc').querySelector('[data-head="'+id+'"]')?.classList.add('active');
      curHeading=id;
    }
  }
  function pager(d){
    const here=list.indexOf(d);
    const other=(offset,dir)=>{
      const t=list[here+offset];
      return t?'<a href="'+href(t)+'"><small>'+dir+'</small>'+esc(t.short)+'</a>':'<span></span>';
    };
    $('pager').innerHTML=other(-1,'← 上一篇')+other(1,'下一篇 →');
  }
  async function render(){
    const serial=++nonce;
    let req=location.hash.slice(1);
    if(req==='content'&&state.id){$('content').focus();return}
    if(Object.hasOwn(tags,req))req=tags[req].join('/L');
    const [id,loc]=req.split('/');
    const d=Object.hasOwn(docs,id)?docs[id]:docs.Guide;
    const line=/^L\d+$/.test(loc||'')?Math.max(1,Number(loc.slice(1))):1;
    let idx=d.body.findLastIndex(r=>r[1]<=line);
    idx=Math.max(0,idx);
    const ln=d.body[idx][1];
    const changed=state.id!==d.id;
    state.id=d.id;
    document.title=d.title+' · Henderson 逆问题';
    pane(false);
    if(changed){
      curHeading='';
      $('crumb').textContent=d.code+'　/　'+d.short;
      $('crumb').href=href(d);
      $('family').textContent=d.id==='Guide'?'合订本　/　导读':groupName[d.group]+'　/　'+(d.code);
      $('flag').textContent='候选证明　·　待独立复核';
      $('src').href=d.src;
      $('src').target='_blank';$('src').rel='noopener';
      if(state.tab!=='found')tab(support(d)?'support':'main');
      $('toc').innerHTML=d.head.map(([i,t,sub])=>'<a class="'+(sub?'sub':'')+'" href="'+href(d,i)+'" data-head="'+i+'">'+esc(t)+'</a>').join('');
      $('related').innerHTML=d.see.map(k=>'<a href="'+href(docs[k])+'" title="'+esc(docs[k].title)+'">'+esc(docs[k].code)+'</a>').join('');
      $('outline').scrollTop=0;
      pager(d);
      $('article').innerHTML=FMT.show(d);
      for(const a of $('article').querySelectorAll('a[href^="https:"]'))a.target='_blank';
      for(const table of $('article').querySelectorAll('.eq,.tbl')){
        if(table.scrollWidth>table.clientWidth+1)table.tabIndex=0;
      }
      for(const a of $('article').querySelectorAll('a.cite')){
        const ref=a.hash.slice(1).split('/')[0], peer=docs[ref];
        if(peer)a.title=label(peer);
      }
      currentBlocks=Array.from($('article').children);
    }
    if(marked)marked.classList.remove('flash');
    marked=ln===1?null:$('L'+ln);
    if(marked)marked.classList.add('flash');
    if(changed) {
      void $('article').offsetHeight;
      await document.fonts.ready;
    }
    if(serial!==nonce)return;
    if(ln===1)window.scrollTo(0,0);
    else marked?.scrollIntoView({block:'start'});
    setLine(d,line);
    $('article').dataset.ready=d.id+'/L'+line;
    if(!mobile()&&state.tab==='found'&&document.activeElement===$('search'))$('search').blur();
  }
  function update(){
    scrolling=false;
    const total=document.documentElement.scrollHeight-innerHeight;
    $('meter').style.width=(total>0?Math.min(100,100*scrollY/total):100)+'%';
    if(!currentBlocks.length)return;
    const d=docs[state.id];
    if(marked){
      const box=marked.getBoundingClientRect();
      if(box.top>=42&&box.top<innerHeight-20)return;
    }
    if(scrollY<12){setLine(d,1);return;}
    let lo=0,hi=currentBlocks.length;
    while(lo+1<hi){
      const i=(lo+hi)>>1;
      if(currentBlocks[i].getBoundingClientRect().top<=114)lo=i;else hi=i;
    }
    const line=Number(currentBlocks[lo].dataset.line);
    if(line!==state.line)setLine(d,line);
  }
  function focusSearch(){
    pane(true);
    $('search').focus();$('search').select();
  }
  $('menu').onclick=()=>pane(!document.body.classList.contains('open'));
  $('shade').onclick=$('close').onclick=()=>pane(false);
  $('main').onclick=()=>tab('main');
  $('support').onclick=()=>tab('support');
  $('found').onclick=()=>{tab('found');$('search').focus()};
  $('search').oninput=()=>tab($('search').value.trim()?'found':(support(docs[state.id])?'support':'main'));
  $('search').onkeydown=e=>{
    if(e.key==='Enter'){
      e.preventDefault();
      const first=$('shelf').querySelector('a.result');
      if(first){first.click();$('search').blur()}
    }
  };
  $('jump').onclick=async()=>{
    const d=docs[state.id],line=state.line;
    const text=d.src+'#L'+line+'  ('+d.id+' L'+line+')';
    let msg='已复制　'+text;
    try{await navigator.clipboard.writeText(text)}catch(e){msg=text}
    const toast=$('toast');toast.textContent=msg;toast.hidden=false;
    clearTimeout(toastTimer);toastTimer=setTimeout(()=>{toast.hidden=true},3500);
  };
  document.addEventListener('keydown',e=>{
    if(e.key==='/'&&!e.metaKey&&!e.ctrlKey&&!e.altKey&&document.activeElement!==$('search')){
      e.preventDefault();focusSearch();
    }else if(e.key==='Escape'){
      if($('search').value){$('search').value='';$('search').oninput()}
      $('search').blur();pane(false);
    }
  });
  document.addEventListener('click',e=>{
    const a=e.target.closest('a[href^="#"]');
    if(!a ||e.metaKey||e.ctrlKey||e.shiftKey||e.altKey)return;
    if(a.hash===location.hash){e.preventDefault();render()}
    else if(a.hash==='#content'){e.preventDefault();$('content').focus()}
  });
  window.addEventListener('hashchange',render);
  window.addEventListener('scroll',()=>{if(!scrolling){scrolling=true;requestAnimationFrame(update)}},{passive:true});
  window.addEventListener('resize',()=>{if(!mobile())pane(false);update()});
  if('scrollRestoration' in history)history.scrollRestoration='manual';
  render();
})();
