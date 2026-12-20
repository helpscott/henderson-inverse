/* Shared, offline manuscript formatter for the reader and the PDF build. */
(function (global) {
  "use strict";
  const docs = global.HP.docs;
  const esc = s => String(s).replace(/[&<>"']/g, c => ({
    "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"
  })[c]);
  const formulas = new Map();
  const toMath = (value, display) => {
    const key = (display ? "b" : "s") + value;
    if (formulas.has(key)) return formulas.get(key);
    const result = katex.renderToString(value, {
      displayMode: display, trust: false, throwOnError: true,
      strict: "ignore", output: "htmlAndMathml"
    });
    if (!display && formulas.size < 2600 && value.length < 100) formulas.set(key, result);
    return result;
  };
  const tidy = s => s.replace(/\*\*/g, "").replace(/\$([^$]+)\$/g, "$1")
    .replace(/\[([^\]]+)\]\([^)]+\)/g, "$1").replace(/`/g, "");
  const excerpts={D:'AD',T:'HR',N:'AR',S:'AR',Z:'AZ'};
  const linkIds = new Map(Object.values(docs).map(d=>[d.src,d.id]));
  function cite(t, printable) {

    return esc(t).replace(/\(([A-Z]{1,4}\.?\d+[a-z]?)\)/g, (str,k)=>{
      const dest=global.HP.tags[k];
      if(!dest) return str;
      const href=printable ? 'https://proof.invalid/'+k : '#'+dest[0]+'/L'+dest[1];
      return '<a class="cite" href="'+href+'">'+str+'</a>';
    });
  }
  function inline(text, printable) {
    let out = "", i = 0;
    // Match the earliest start of a token. Strong text can itself contain math.
    while (i < text.length) {
      const p = /\$[^$\n]+\$|`[^`]+\x60|\[[^\]\n]+\]\([^) \n]+\)|\*\*.+?\*\*|\[(?:[A-Z]{1,3}\d?|Overview)\]/g;
      p.lastIndex = i;
      const m = p.exec(text);
      if (!m) {out += cite(text.slice(i),printable); break;}
      out += cite(text.slice(i,m.index),printable);
      const x = m[0];
      if (x[0] === "$") out += toMath(x.slice(1,-1), false);
      else if (x[0] === "`") out += "<code>" + esc(x.slice(1,-1)) + "</code>";
      else if (x.startsWith("**")) out += "<strong>" + inline(x.slice(2,-2), printable) + "</strong>";
      else if (x.includes("](")) {
        const p0 = x.indexOf("]("), label = inline(x.slice(1,p0),printable);
        const url = x.slice(p0+2,-1);
        const cleanUrl = url.replace(/^(?:\.\.\/|\.\/)/, "");
        const local = linkIds.get(cleanUrl) || linkIds.get("materials/"+cleanUrl) || url.replace(/\.md$/, "");
        if (/^https?:\/\//.test(url)) {
          out += '<a rel="noreferrer noopener" href="' + esc(url) + '">' + label + '</a>';
        } else if (printable && docs[local]) out += '<a href="https://proof.invalid/'+local+'">'+label+'</a>';
        else if (printable) out += label;
        else if (url === "../checks/README.md") out += '<a href="checks/README.md">'+label+'</a>';
        else if (docs[local]) out += '<a href="#' + esc(local) + '">' + label + '</a>';
        else if (/^(?:checks|verification|materials|tools)\/[a-zA-Z0-9.\-_/]+$/.test(cleanUrl)) out += '<a href="'+esc(cleanUrl)+'">'+label+'</a>';
        else out += label;
      } else {
        const ref = x.slice(1,-1);
        const selected=docs[ref]?ref:excerpts[ref];
        out += selected && docs[selected] && !printable ? '<a class="cite" href="#' + selected + '">' + esc(x) + '</a>' : esc(x);
      }
      i = p.lastIndex;
    }
    return out;
  }
  function block(row, printable=false) {
    const [k, line, id, s] = row;
    const el = (type, clas, content) => '<'+type+' class="'+clas+'" id="L'+line+'" data-ref="'+esc(id)+
      '" data-line="'+line+'">'+content+'</'+type+'>';
    if (k === "raw") return el("div","raw",'<span>'+line+'</span><code>'+esc(s || " ")+'</code>');
    if (k === "eq") return el("div","eq",toMath(s,true));
    if (k === "table") {
      const rows = s.split("\n").map((l,i) => {
        if (i === 1) return "";
        const td = i === 0 ? "th" : "td";
        return '<tr>' + l.slice(1,-1).split('|').map(data => '<'+td+'>'+inline(data.trim(),printable)+'</'+td+'>').join('')+'</tr>';
      });
      return el('div','tbl','<table><thead>'+rows[0]+'</thead><tbody>'+rows.slice(2).join('')+'</tbody></table>');
    }
    if (k === 'title') return el('h1','docTitle',inline(s,printable));
    if (/^h\d/.test(k)) {
      const level = Math.min(5,Number(k[1])+1);
      return el('h'+level,'head '+k,inline(s,printable));
    }
    if (k === "item" || k === "bullet") {
      const sep = s.indexOf(' ');
      const num = k === 'bullet' ? '•' : s.slice(0,sep);
      return el('div','item','<span class="marker">'+esc(num)+'</span><div>'+inline(s.slice(sep+1),printable)+'</div>');
    }
    const cls = id.startsWith('th-') ? 'statement' : (line === 3 ? 'byline' :
      s.startsWith('**研究分工**') ? 'roles' : s.startsWith('**阅读约定') ? 'notice' : 'para');
    return el('p',cls,inline(s,printable));
  }
  const show = (doc,printable=false) => {

    return doc.body.map(row => {
    try {return block(row,printable);}
    catch (e) {throw new Error(doc.id + " L" + row[1] + ": " + e.message);}
    }).join('');
  };
  global.FMT = {show,block,esc,inline,tidy};
})(typeof window === "undefined" ? globalThis : window);
