"""Set cover, contents, topic index and links on the A4 proof collection."""
import csv
import io
import json
import math
import os
import re
from pathlib import Path

from pypdf import PdfReader, PdfWriter
from pypdf.generic import (ArrayObject, DictionaryObject, Fit, NameObject,
                           NumberObject, TextStringObject)
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fonts
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from index import ROOT, VOLUMES, collect

RAW = ROOT/'build'/'raw'
OUT = ROOT/'Henderson-six.pdf'
LINK = 'https://proof.invalid/'
TITLE = 'Henderson 逆问题'
AUTHOR = 'Yuchuan Shi'
SCHOOL = '香港科技大学（广州）'
W, H, X = 594.96, 841.92, 54.4
R = W-X
NAVY,TEAL,SLATE = '#102f46','#006c66','#476475'
RULE, MINT, AMBER = '#b6cecf','#e7f4f1','#a75529'
INK, ACCENT = (0.065,0.18,0.26),(0,.4,.38)
META = [
    ('CN','CN_REGULAR','STHeiti Light.ttc',1),
    ('Bold','CN_BOLD','STHeiti Medium.ttc',1),
    ('Song','CN_TITLE','Supplemental/Songti.ttc',0)
]


def setup():
    for key, env, name, idx in META:
        path = os.getenv(env)
        if path:
            idx = int(os.getenv(env+'_INDEX','0'))
        else:
            path = Path('/System/Library/Fonts') / name
        if not Path(path).is_file():
            raise ValueError('Supply a CJK TrueType font path using '+env)
        fonts.registerFont(TTFont(key,str(path),subfontIndex=idx))


def front(docs, loc, meta):
    buf=io.BytesIO()
    c=Canvas(buf,pagesize=(W,H),invariant=1)
    c.setAuthor(AUTHOR)
    c.setTitle(TITLE)
    def typ(x,y,t,pt=11,face='CN',color=NAVY,right=False,limit=None):
        width=fonts.stringWidth(t,face,pt)
        if limit is not None and width>limit:
            raise ValueError('Front line too wide '+str((width,limit,t)))
        if face in ('CN','Song','Bold'):
            cw=fonts.getFont(face).face.charWidths
            assert all(ord(k) in cw for k in t),[t,[k for k in t if ord(k) not in cw]]
        c.setFillColor(HexColor(color)); c.setFont(face,pt)
        (c.drawRightString if right else c.drawString)(x,H-y,t)
    def rule(x,y,x1,y1,col=RULE,width=.58):
        c.setStrokeColor(HexColor(col));c.setLineWidth(width)
        c.line(x,H-y,x1,H-y1)
    def jump(x,y,w,h,key):
        assert key in loc,key
        c.linkURL(LINK+key,(x,H-y-h,x+w,H-y),relative=0,thickness=0)
    def head(label,num):
        typ(X,40,'HENDERSON',10,'Helvetica-Bold')
        typ(X+87,40,label,9,'Bold',TEAL)
        typ(R,40,'研究手稿    /    v1.0.0',9,'CN',SLATE,True)
        rule(X,51,R,51)
        rule(X,790,R,790)
        typ(X,810,'返回目录请点页眉的 HENDERSON',8.6,'CN',SLATE)
        typ(R,810,str(num),10,'Helvetica-Bold',TEAL,True)
        jump(X,22,80,23,'contents')

    typ(X,58,'MATHEMATICAL PHYSICS',10,'Helvetica-Bold',TEAL)
    typ(R,58,'手稿版本    v1.0.0      /      2026.12.19',10,'CN',SLATE,True)
    rule(X,76,R,76,NAVY,1.1)
    typ(X,159,'Henderson',46,'Times-Bold',NAVY)
    typ(X+238,159,'逆问题',39,'Song')
    typ(X+1,203,'存在性、信息与定量反演',21,'Bold')
    typ(X+2,234,'THE INVERSE HENDERSON PROBLEM',11.5,'Helvetica',SLATE)
    typ(X+1,293,AUTHOR,15,'Helvetica-Bold')
    typ(X+1+fonts.stringWidth(AUTHOR,'Helvetica-Bold',15)+17,293,SCHOOL,12,'CN',SLATE)
    typ(R,293,'候选证明    /    未经独立复核',10.4,'Bold',AMBER,True)
    # Actual dimensionless hard-rod variational function ME2. No scanned figure.
    l,r,top,bot=X+24,R-12,380,563
    a=8; h=-2.8741290186715
    def phi(x):
        return x*(1-math.log(x/(1-x))+h)+a*x*x/2 if x else 0
    def xx(x):return l+(r-l)*x/.75
    def yy(x):return bot-(bot-top)*x/.081
    q1,q2=.10284549782752,.60797688930582
    p=phi(q1)
    assert abs(p-phi(q2))<1.e-12
    for w in (0,.02,.04,.06):
        rule(l,yy(w),r,yy(w),RULE,.4)
        typ(l-7,yy(w)+3,'%.2f'%w,8.2,'Helvetica',SLATE,True)
    path=c.beginPath();path.moveTo(l,H-bot)
    for j in range(1201):
        q=.75*j/1200
        path.lineTo(xx(q),H-yy(phi(q)))
    path.lineTo(r,H-bot);path.close()
    c.setFillColor(HexColor(MINT));c.drawPath(path,stroke=0,fill=1)
    c.setDash(3,2);rule(xx(q1),yy(p),xx(q2),yy(p),AMBER,.72)
    for q in (q1,q2):
        rule(xx(q),yy(p),xx(q),bot,'#81a9aa',.62)
    c.setDash()
    path=c.beginPath();path.moveTo(l,H-bot)
    for j in range(1,1201):
        q=.75*j/1200
        path.lineTo(xx(q),H-yy(phi(q)))
    c.setLineWidth(2.2);c.setStrokeColor(HexColor(TEAL))
    c.drawPath(path,stroke=1,fill=0)
    for q in (q1,q2):
        c.setFillColor(HexColor(AMBER))
        c.circle(xx(q),H-yy(p),3.4,fill=1,stroke=0)
        typ(xx(q)-18.5,yy(p)-14,'%.5f'%q,9.6,'Helvetica-Bold',AMBER)
    rule(l,bot,r,bot,SLATE,.72)
    for k in range(6):
        q=k*.15
        typ(xx(q)-8,bot+15,'%.2f'%q,8.6,'Helvetica',SLATE)
    typ(l,top-26,'两种密度具有相同的最大值',11.4,'Bold',TEAL)
    typ(r,top-26,'ME2     /     a = 8',10,'Helvetica-Bold',SLATE,True)
    typ(r,bot+34,'硬杆密度',9.2,'CN',SLATE,True)
    typ(X,626,'给定相同的二体统计，熵极值过程可以唯一。',11.8,'Bold')
    typ(X,648,'在这个硬杆例中，允许的成对势却可能无法实现它。见第一篇与 ME。',10.8,'CN',SLATE)
    jump(X,345,R-X,311,'ME2')
    rule(X,700,R,700,NAVY,.95)
    typ(X,725,'六篇主稿    /    九份配套证明    /    三份技术附录',11.3,'Bold',TEAL)
    typ(R,725,'目录    02',10.6,'Bold',TEAL,True)
    typ(X,754,'Yuchuan Shi 确定研究方向、提出问题并组织研究。',10.4,'CN',SLATE)
    typ(X,774,'主要数学推导、文稿整理和验证均由 AI 完成。',10.4,'Bold',NAVY)
    typ(R,774,'复核说明    '+str(loc['Review'][0]+1),9.8,'Bold',TEAL,True)
    typ(R,754,'按问题查阅    03',9.8,'CN',SLATE,True)
    jump(X,702,R-X,34,'contents');jump(R-110,738,110,21,'topics')
    jump(X,760,R-X,23,'Review')
    c.showPage()
    head('CONTENTS    /    目录',2)
    typ(X,96,'分篇目录',24,'Song')
    typ(R,95,'点击任一行前往正文',9.7,'CN',SLATE,True)
    y=107
    sections=[('导读与六篇主稿',0,7),('共用证明与最大熵专章',7,12),
              ('第三篇的连续体系构造与附录 K',12,17),('第四篇的技术附录、复核说明与文献',17,21)]
    for title,i,j in sections:
        y+=23
        typ(X,y,title,10.5,'Bold',TEAL)
        typ(R,y,'起始页',9,'CN',SLATE,True);y+=8
        rule(X,y,R,y,TEAL,.72)
        for line in VOLUMES[i:j]:
            key=line[0];d=docs[key]; y+=22.1
            typ(X,y,d['code'],11,'Bold',TEAL)
            typ(X+56,y,d['title'].removeprefix(d['code']+'　'),11.75,'CN',NAVY,limit=390)
            typ(R-2,y,str(loc[key][0]+1),11,'Helvetica-Bold',NAVY,True)
            jump(X,y-16,R-X,21.8,key)
        y+=6
    assert y<745,y
    typ(X,757,'页脚右侧列全册页码，竖线左侧为本篇进度。点击页眉 HENDERSON 可返回本页。',9.3,'CN',SLATE)
    c.showPage()
    head('TOPICS    /    检索',3)
    typ(X,96,'按问题查阅',24,'Song')
    typ(R,95,'条目直接定位到公式附近',9.7,'CN',SLATE,True)
    targets=[
        ('对偶等式从何而来','EN7','矩约束分离，允许目标落在边界'),
        ('变分最优何时给出平衡律','VB6','稀疏内盒与条件核比较'),
        ('最优序列中的尾量','I.8','同层下确界相等时的精确恒等式'),
        ('最大熵唯一仍无成对势','ME16','隔离小区间内的占用概率'),
        ('熵损失与局部误差的最优阶','ME21','固定二体曲线的三点变化'),
        ('两个杆长的观察分界','ME32','恰有三个点的概率及窗口最优阶'),
        ('分箱反演的两层上界','II.14','固定外层后再放开内层'),
        ('普通硬核的整列反证','III.4','同一份输入、同一组旧回答'),
        ('两点标记与长程系数','AK17','两组平移积分须先保留长线'),
        ('最后一个方向如何受控','AD18','较弱指数下的算子范数'),
        ('一轮精确匹配','AZ15','全频消项和真实校正'),
        ('怎样返回可继续的低侧族','AZ23','所有后继都留在观测开集'),
        ('热力学信息何时足够','IV.4','有方向的熵读数'),
        ('两波形状与参数检验','H17','第四篇下界另需热力学引理'),
        ('相近二体数据与很远的势','V.6','固定密度、场和硬核'),
        ('有限窗口的最优误差阶','V.12','密度、维数、矩界及目标范数'),
        ('迭代玻尔兹曼反演的收敛','VI.4','固定密度的空腔函数迭代')]
    for j,(desc,key,note) in enumerate(targets):
        y=134+36*j
        rule(X,y-20,R,y-20)
        typ(X,y,key,10.8,'Helvetica-Bold',TEAL)
        typ(X+64,y,desc,11.5,'Bold',NAVY,limit=203)
        typ(X+255,y,note,10.1,'CN',SLATE,limit=203)
        typ(R-2,y,str(loc[key][0]+1),11,'Helvetica-Bold',TEAL,True)
        jump(X,y-19,R-X,35.5,key)
    typ(X,757,'圆括号中的编号指公式。定理号与式号须分别查阅。各篇的复核条件见卷末。',9.3,'CN',SLATE)
    c.showPage(); c.save()
    return buf.getvalue()


def book():
    setup()
    docs,tags=collect()
    keys=[v[0] for v in VOLUMES]
    meta={k:json.loads((RAW/(k+'.json')).read_text(encoding='utf-8')) for k in keys}
    loc={'contents':(1,842),'topics':(2,842)}
    pages={}
    global_page=3
    table=io.StringIO()
    dest=csv.writer(table,delimiter='\t',lineterminator='\n')
    dest.writerow(('id','source','line','key','page','module_page','anchor'))
    for k in keys:
        data=meta[k]
        if data['problems'] or data['small'] or min(p['gap'] for p in data['rows'])<0:
            raise ValueError('Recheck layout '+k)
        assert data['start']==global_page+1 and data['title']==docs[k]['title'],k
        loc[k]=(global_page,842)
        pages[k]=[]
        for row in data['rows']:
            pages[k].append([row['start'],global_page+1])
            for kind,ln,code,label,top in row['markers']:
                if code.startswith('eq-'):
                    tag=code[3:]
                    assert tag not in loc and tags[tag]==[k,ln],tag
                    loc[tag]=(global_page,min(842,int(842-.75*top+65)))
                dest.writerow([k,docs[k]['src'],ln,code or label,global_page+1,
                               row['page'],'#'+k+'/L'+str(ln)])
            global_page+=1
    assert tags.keys()<=loc.keys()
    cover=front(docs,loc,meta)
    out=PdfWriter()
    out.append(PdfReader(io.BytesIO(cover)),import_outline=False)
    assert len(out.pages)==3
    for n,key in enumerate(['封面','分篇目录','按问题查阅']):
        out.add_outline_item(key,n,color=ACCENT,bold=True)
    current=''
    for k in keys:
        data=meta[k]
        offset=len(out.pages)
        assert offset==loc[k][0]
        reader=PdfReader(RAW/(k+'.pdf'))
        assert len(reader.pages)==len(data['rows'])
        out.append(reader,import_outline=False)
        group=docs[k]['group']
        if group!=current:
            current=group
            label={'总览':'导读','主稿':'六篇主稿','共用':'共用证明与最大熵专章',
                   '技术':'第三篇技术证明及附录 K','附录':'第四篇技术附录','复核':'复核说明与相关文献'}[group]
            header=out.add_outline_item(label,offset,bold=True,is_open=True,color=ACCENT)
        parent=out.add_outline_item(docs[k]['code']+'　'+docs[k]['title'].removeprefix(docs[k]['code']+'　'),offset,
                                    parent=header,color=INK,is_open=False)
        tree={0:parent}
        for row in data['rows']:
            for kind,ln,code,label,top in row['markers']:
                if kind not in ('h1','h2','h3','h4') and not code.startswith('th-'):
                    continue
                level=5 if code.startswith('th-') else int(kind[-1])
                if level==5:
                    label=label.split(' ')[0]+' '+code[3:]
                above=max(j for j in tree if j<level)
                tree={j:p for j,p in tree.items() if j<level}
                tree[level]=out.add_outline_item(label,offset+row['page']-1,parent=tree[above],
                    color=ACCENT if level==5 else INK,is_open=False,
                    fit=Fit.fit_horizontally(min(842,int(842-top*.75+30))))
    assert len(out.pages)==global_page
    internal=external=0
    for p in out.pages:
        for item in p.get('/Annots',[]):
            a=item.get_object()
            if a.get('/Subtype')!='/Link':continue
            url=str(a['/A']['/URI'])
            if url.startswith(LINK):
                key=url[len(LINK):]
                idx,y=loc[key]
                a[NameObject('/A')]=DictionaryObject({
                    NameObject('/S'):NameObject('/GoTo'),
                    NameObject('/D'):ArrayObject([out.pages[idx].indirect_reference,
                                                    NameObject('/FitH'),NumberObject(y)])})
                internal+=1
            else:
                assert url.startswith('https://'),url
                external+=1
    out.page_mode='/UseOutlines'
    out.root_object[NameObject('/Lang')]=TextStringObject('zh-CN')
    out.add_metadata({'/Title':TITLE+' · 存在性、信息与定量反演 | v1.0.0',
                      '/Author':AUTHOR,'/Subject':SCHOOL+' · 主要数学推导、文稿整理和验证均由 AI 完成。候选证明，待独立复核。','/Creator':'Henderson inverse problem',
                      '/Producer':'ReportLab, Chromium, pypdf','/CreationDate':'D:20261219'})
    out.compress_identical_objects(remove_duplicates=True,remove_unreferenced=True)
    out.write(OUT)
    saved=PdfReader(OUT)
    assert len(saved.pages)==global_page and saved.outline
    assert LINK.encode() not in OUT.read_bytes()
    (ROOT/'tools/pages.js').write_text('window.PAGES='+json.dumps(pages,separators=(',',':'))+';\n',encoding='utf-8')
    (ROOT/'materials/pages.tsv').write_text(table.getvalue(),encoding='utf-8')
    print('PDF',global_page,'pages,',len(tags),'formula targets,',internal,'internal links,',external,'external links.')
    print('Math',sum(m['math'] for m in meta.values()),'inline and displayed formulas.')
    print('Page starts:',{k:v[0][1] for k,v in pages.items()})
    print('Size',OUT.stat().st_size,'bytes.')


if __name__=='__main__':
    book()

