"""Produce individual manuscript PDFs, BibTeX records and static abstracts.
Work offline. Optional URLs describe an already public, verified edition.
"""
import argparse
import csv
import io
import json
import re
from datetime import date
from html import escape
from urllib.parse import urlsplit

from pypdf import PdfReader, PdfWriter
from pypdf.annotations import Link
from pypdf.generic import Fit, NameObject, TextStringObject
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from bind import (ROOT, AUTHOR, SCHOOL, NAVY, SLATE, TEAL, AMBER, RULE, MINT,
                  H, W, X, R, setup)
from index import collect

EX = ROOT / 'citations'
VOL = 'Henderson 逆问题 · 存在性、信息与定量反演'
BOOK = 'Henderson-six.pdf'
VERSION = '1.0.0'
ROMAN = ['I', 'II', 'III', 'IV', 'V', 'VI']
EN_AI = ('Yuchuan Shi set the research direction, formulated the questions and organized the research. '
         'AI performed the principal mathematical derivations, manuscript preparation and verification. '
         'The proposed proofs await independent review.')
REFS = re.findall(r'\*\*(.+?)。\*\* \[(.+?)\]\((https?://[^ )]+)\)',
                  (ROOT/'materials/References.md').read_text(encoding='utf-8'))
assert len(REFS)==10
records = json.loads((ROOT/'tools/parts.json').read_text(encoding='utf-8'))
docs, tags = collect()
page_map = json.loads((ROOT/'tools/pages.js').read_text(encoding='utf-8').strip().split('=',1)[1][:-1])
with (ROOT/'materials/pages.tsv').open(encoding='utf-8',newline='') as f:
    places = list(csv.DictReader(f,delimiter='\t'))


def limits(key):
    return page_map[key][0][1],page_map[key][-1][1]


def span(key, dash='–'):
    a,b=limits(key)
    return f'{a}{dash}{b}'


def bib(p, edition_url=''):
    if edition_url:
        link = f'{edition_url}/{p["num"]}.html'
    else:
        link = f'https://github.com/helpscott/henderson-inverse/blob/v{VERSION}/citations/{p["num"]}.pdf'
    ext = f'  url     = {{{link}}},\n'
    return ('@unpublished{ShiHenderson2026Part'+p['roman']+'v1,\n'
            '  author  = {Shi, Yuchuan},\n'
            '  title   = {{'+p['title']+'}},\n'
            '  year    = {2026},\n'
            '  version = {'+VERSION+'},\n'
            '  pages   = {'+span(p['id'],'--')+'},\n'
            '  langid  = {chinese},\n'+ext+
            '  note    = {《'+VOL+'》第 '+p['roman']+' 篇，v'+VERSION+
            '，合订本第 '+span(p['id'],'--')+' 页。研究手稿，主要数学推导、文稿整理和验证均由 AI 完成。候选证明，待独立复核。}\n}\n')


def companion(p):
    """An unnumbered map, with original page ranges for every cross-part reference."""
    stream = io.BytesIO()
    c=Canvas(stream,pagesize=(W,H),invariant=1)
    c.setTitle(p['title'])
    c.setAuthor(AUTHOR)
    width=pdfmetrics.stringWidth
    def draw(x,y,s,font='CN',size=11,color=NAVY,right=False):
        w=width(s,font,size)
        assert (x-w>=X-1 if right else x+w<=R+1) and y<830,(s,y,w)
        c.setFont(font,size)
        c.setFillColor(HexColor(color))
        (c.drawRightString if right else c.drawString)(x,H-y,s)
    def rule(y):
        c.setLineWidth(.55)
        c.setStrokeColor(HexColor(RULE))
        c.line(X,H-y,R,H-y)
    def para(y,s,font,size,leading,color=NAVY,cn=False):
        if cn and width(s,font,size)>R-X:
            cuts=[]
            for m in range(1,len(s)):
                if s[m] in '。，、）。；：》〉' or s[m-1] in '《〈（':
                    continue
                left,right=s[:m].strip(),s[m:].strip()
                u,v=width(left,font,size),width(right,font,size)
                if max(u,v)>R-X:continue
                cost=abs(u-v)+(0 if s[m-1] in '。，。' else 120)
                if left[-1].isascii() or right[0].isascii():cost+=230
                cuts.append((cost,left,right))
            if cuts:
                _,left,right=min(cuts)
                draw(X,y,left,font,size,color)
                draw(X,y+leading,right,font,size,color)
                return y+2*leading
        line=''
        for w in (list(s) if cn else s.split()):
            new = line+('' if cn or not line else ' ')+w
            if width(new,font,size)>R-X:
                draw(X,y,line,font,size,color)
                y+=leading
                line=w
            else:line=new
        if line:draw(X,y,line,font,size,color)
        return y+leading
    draw(X,39,'HENDERSON','Helvetica-Bold',10)
    draw(X+88,39,'PART  '+p['roman']+'    /    READING NOTES','Helvetica',9,TEAL)
    draw(R,39,'分印本     /     v'+VERSION,'CN',9,SLATE,True)
    rule(51)
    draw(X,88,'引用与配套证明','Bold',21)
    draw(R,86,'合订本第 '+p['pages']+' 页','CN',10,TEAL,True)
    draw(X,119,p['title'],'Bold',14)
    draw(X,143,AUTHOR+'    /    '+SCHOOL+'    /    2026 年研究手稿','CN',10.2,SLATE)
    y=para(178,p['en'],'Times-Bold',15.8,19.2,TEAL)
    y=para(y+5,p['summary'],'Times-Roman',12.2,15.6)
    y=para(y+12,p['note'],'CN',10.7,16.1,AMBER,True)
    y+=18
    draw(X,y,'核对证明时请连读','Bold',12.4,TEAL)
    draw(R,y,'以下为完整合订本页码','CN',9.4,SLATE,True)
    rule(y+9)
    dep=p['deps'].split()
    n=(len(dep)+1)//2
    for i,k in enumerate(dep):
        v=docs[k]
        x=X+(R-X)/2*(i//n)
        t=y+29+18.6*(i%n)
        draw(x,t,v['code'],'Bold',10,TEAL)
        draw(x+35,t,v['short'],'CN',9.6,NAVY)
        draw(x+223,t,span(k),'CN',9.5,SLATE,True)
    y+=33+18.6*n
    rule(y)
    draw(X,y+20,'正文沿用合订本页码。跨篇式号及页眉链接回到本页。此页不计入正文页码。','CN',9.6,SLATE)
    draw(X,y+35,'配套证明、复核说明和完整文献请查阅 Henderson-six.pdf。','CN',9.6,SLATE)
    y+=49
    draw(X,y+14,'引用示例','Bold',11.4,TEAL)
    draw(X,y+35,f'{AUTHOR}，〈{p["title"]}〉，2026，研究手稿。','CN',10.2,NAVY)
    draw(X,y+51,f'《{VOL}》，第 {p["roman"]} 篇，v{VERSION}，第 {p["pages"]} 页，定理 {p["ex"]}。','CN',10.2,NAVY)
    y+=66
    draw(X,y+17,'参考文献选读    /    Selected references','Bold',11.4,TEAL)
    y+=37
    for idx in p['refs']:
        author,title,url=REFS[idx-1]
        s=author.replace('、',', ').replace('（',' (').replace('）',')')+'. '+title+'.'
        start=y
        y=para(y,s,'Times-Roman',10.2,12.2,SLATE)
        c.linkURL(url,(X,H-y+8,R,H-start+9),relative=0,thickness=0)
        y+=3
    assert y<777,(p['num'],y)
    rule(785)
    draw(X,803,'Yuchuan Shi 负责研究方向、问题提出及研究组织。主要数学推导、文稿整理和验证均由 AI 完成。','CN',9.1,SLATE)
    draw(X,820,'点击页首 HENDERSON 返回正文','CN',8.8,TEAL)
    draw(R,820,'候选证明    /    待独立复核','CN',8.8,AMBER,True)
    c.showPage()
    c.save()
    return PdfReader(io.BytesIO(stream.getvalue()))


def make_pdf(source, numbers, p):
    first,last=limits(p['id'])
    writer=PdfWriter()
    writer.append(source,pages=(first-1,last),import_outline=False,excluded_fields=['/Annots'])
    notes=companion(p)
    writer.append(notes,import_outline=False)
    end=last-first+1
    writer.add_annotation(end,Link(rect=(X,H-46,X+80,H-24),target_page_index=0))
    cross=0
    for j in range(end):
        for ref in source.pages[first-1+j].get('/Annots',[]):
            a=ref.get_object()
            action=a['/A']
            if action['/S']=='/URI':
                url=str(action['/URI'])
                assert url.startswith('https://')
                link=Link(rect=a['/Rect'],url=url)
            else:
                assert action['/S']=='/GoTo'
                d=action['/D']
                target=numbers[d[0].idnum]
                if first<=target<=last:
                    link=Link(rect=a['/Rect'],target_page_index=target-first,
                              fit=Fit.fit_horizontally(float(d[2])))
                else:
                    if target!=2:
                        assert any(limits(k)[0]<=target<=limits(k)[1] for k in p['deps'].split()),(p['id'],target)
                        cross+=1
                    link=Link(rect=a['/Rect'],target_page_index=end)
            writer.add_annotation(j,link)
    root=writer.add_outline_item(p['title'],0,bold=True)
    for row in places:
        if row['id']==p['id'] and row['key']!=p['title'] and not row['key'].startswith(('eq-','th-')):
            writer.add_outline_item(row['key'],int(row['page'])-first,parent=root)
    writer.add_outline_item('引用与配套证明',end,bold=True)
    writer.add_metadata({'/Title':p['title'],'/Author':AUTHOR,
                         '/Subject':SCHOOL+' · '+VOL+' · '+p['roman']+' · v'+VERSION+' · AI 推导及验证，候选证明待复核',
                         '/Keywords':p['terms'],'/Creator':'Henderson inverse problem','/Producer':'pypdf, ReportLab'})
    writer.root_object[NameObject('/Lang')]=TextStringObject('zh-CN')
    writer.compress_identical_objects(remove_duplicates=True,remove_unreferenced=True)
    path=EX/(p['num']+'.pdf')
    writer.write(path)
    assert path.stat().st_size<5_000_000
    print(p['num'],end,'original pages + 1 reference sheet,',cross,'cross-references,',path.stat().st_size,'bytes')


def parts():
    for i,item in enumerate(records,1):
        key='Vol'+str(i)
        source=docs[key]
        assert source['body'][4][3]=='摘要'
        yield dict(item, id=key, num=f'{i:02}', roman=ROMAN[i-1], title=source['title'],
                   pages=span(key), abstract=source['body'][5][3], src=source['src'])

def page(title,body,meta=''):
    return f'''<!doctype html>
<html lang="zh-CN"><head>
<meta charset="utf-8">
<title>{escape(title)}</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="referrer" content="no-referrer">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'self' file:; object-src 'none'; base-uri 'none'">
{meta}
<link rel="stylesheet" href="style.css">
</head><body>
<header><a href="index.html"><b>HENDERSON</b>　 /　 分篇引用</a><span>六篇研究手稿　 ·　 v{VERSION}</span></header>
<main>{body}</main>
<footer><a href="../Henderson-six.pdf#page=167">逐篇复核重点</a><a href="../Henderson-six.pdf#page=169">文献对照</a><a href="../index.html#Guide">离线阅读器</a><a href="../README.md">仓库说明与联系</a></footer>
</body></html>
'''


def save(name,content):
    (EX/name).write_text(content.strip()+'\n',encoding='utf-8')


def render_abstract(p,base,published,abstract_bib):
    i=p['num']
    attrs={'citation_title':p['title'],'citation_author':AUTHOR,
           'citation_language':'zh','citation_keywords':p['terms'],
           'description':p['summary']}
    if published:
        attrs['citation_publication_date']=published.isoformat().replace('-','/')
    if base:
        attrs['citation_pdf_url']=f'{base}/{i}.pdf'
        attrs['citation_abstract_html_url']=f'{base}/{i}.html'
    meta='\n'.join(f'<meta name="{escape(k)}" content="{escape(v)}">' for k,v in attrs.items())
    zh=re.sub(r'\$L\^([1sp])\$',r'<i>L</i><sup>\1</sup>',escape(p['abstract']))
    assert '$' not in zh
    deps=''.join(f'<a href="../{BOOK}#page={limits(k)[0]}"><b>{docs[k]["code"]}</b> {docs[k]["short"]}<small>{span(k)}</small></a>' for k in p['deps'].split())
    refs=''.join(f'<li>{escape(REFS[r-1][0])}　<a href="{escape(REFS[r-1][2])}">{escape(REFS[r-1][1])}</a>.</li>' for r in p['refs'])
    author=f'{AUTHOR}　{SCHOOL}'
    nav='<nav class="parts">'+''.join(f'<a href="{n:02}.html" ' +('aria-current="page"' if n==int(i) else '')+f'>{r}</a>' for n,r in enumerate(ROMAN,1))+'</nav>'
    main=f'''
<div class="label">第 {p['roman']} 篇　/　合订本 {p['pages']} 页　/　2026</div>
<h1>{p['title']}</h1>
<p class="serif" lang="en">{p['en']}</p>
<p class="byline">{author}</p>
<div class="actions"><a class="primary" href="{i}.pdf">阅读本篇 PDF</a><a href="{i}.bib" download>下载 BibTeX</a><a href="../{BOOK}#page={limits(p['id'])[0]}">完整合订本</a><a href="../{p['src']}">Markdown</a></div>
<p class="notice"><b>候选证明，待独立复核。</b>Yuchuan Shi 负责研究方向、问题提出及研究过程的组织。主要数学推导、文稿整理和验证均由 AI 完成。</p>
<h2>摘要</h2><p>{zh}</p>
<h2 lang="en">English summary</h2><p lang="en">{escape(p['summary'])}</p>
<p lang="en" class="minor">{EN_AI}</p>
<section><h2>配套证明与引用位置</h2><p>{p['note']}</p>
<p class="minor">分印本包含正文和一页阅读说明。下列链接按完整合订本页码定位，复核时请连读相关证明。</p>
<div class="deps">{deps}</div></section>
<section><h2>引用本篇</h2><p>{AUTHOR}，〈{p['title']}〉，《{VOL}》，第 {p['roman']} 篇，v{VERSION}，2026，第 {p['pages']} 页。研究手稿，候选证明待独立复核。</p>
<p class="minor">引用具体主张时，可再注明定理号，例如定理 {p['ex']}。引文中的页码均为原合订本页码。</p>
<pre>{escape(abstract_bib)}</pre>
</section>
<section><h2>参考文献选读</h2><ol>{refs}</ol></section>
{nav}
'''
    save(i+'.html',page(p['title'],main,meta))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base-url',help='Actual public HTTPS directory serving these rendered abstract pages')
    parser.add_argument('--publication-date',type=date.fromisoformat,help='Actual public date in ISO format')
    args=parser.parse_args()
    base=(args.base_url or '').rstrip('/')
    if base:
        u=urlsplit(base)
        if u.scheme!='https' or not u.hostname or u.username or u.password or u.query or u.fragment or re.search(r'[\s{}<>]',base):
            parser.error('Expected a public HTTPS directory, without credentials, query or fragment')
    setup()
    EX.mkdir(exist_ok=True)
    source=PdfReader(ROOT/BOOK)
    numbers={x.indirect_reference.idnum:i for i,x in enumerate(source.pages,1)}
    rows=[]
    bibs=[]
    for p in parts():
        make_pdf(source,numbers,p)
        i=p['num']
        entry=bib(p,base)
        save(i+'.bib',entry)
        bibs.append(entry)
        render_abstract(p,base,args.publication_date,entry)
        rows.append(f'''<section class="entry">
<div class="part">{p["roman"]}</div>
<div class="name"><a href="{i}.html">{p["title"]}</a>
<div class="eng" lang="en">{p["en"]}</div></div>
<div class="files"><small>第 {p["pages"]} 页</small><div>
<a href="{i}.html">摘要</a><a href="{i}.pdf">PDF</a><a href="{i}.bib" download>BibTeX</a></div></div></section>''')
    save('parts.bib','\n'.join(bibs))
    listing=f'''
<div class="label">统计力学　/　逆问题　/　2026</div>
<h1>Henderson 逆问题</h1>
<p class="serif" lang="en">The Inverse Henderson Problem</p>
<p class="byline">{AUTHOR}　{SCHOOL}</p>
<p class="notice"><b>候选证明，待独立复核。</b>Yuchuan Shi 负责研究方向、问题提出及研究过程的组织。主要数学推导、文稿整理和验证均由 AI 完成。</p>
<div class="actions"><a class="primary" href="../{BOOK}">完整合订本</a><a href="parts.bib" download>六篇 BibTeX</a><a href="../CITATION.bib" download>整集 BibTeX</a></div>
<div class="heading"><h2>按篇阅读与引用</h2><span>分印本保留原页码</span></div>
{''.join(rows)}
<section><h2>如何引用</h2><p>讨论某项结果时，引用该篇，并注明定理号或式号。概述整个研究计划时，引用合订本即可。分印本只含该篇正文和一页引用说明，共用证明与技术附录见合订本第 59–166 页。</p>
<p class="minor" lang="en">The six manuscripts are in Chinese. Each title links to a bilingual abstract page. Cite the relevant part and statement number, or cite the collection as a whole. Offprints retain the original pagination. Shared proofs and technical appendices appear in the collected volume.</p>
<p class="minor" lang="en">{EN_AI}</p></section>
'''
    save('index.html',page(VOL,listing))
    print('Six abstract pages, six individual BibTeX entries and one combined list. No upload performed.')


if __name__=='__main__':
    main()
