"""Build a local reader and line-addressed index from the manuscript sources."""
from pathlib import Path
import hashlib
import json
import csv
import io
import re

ROOT = Path(__file__).resolve().parents[1]
NUMBER = re.compile(r'^(?:\*\*|\*)(定理|命题|引理|推论|结论|例|命题组)\s*((?:[IVX]+\.)?\d+|[A-Z]{1,6}\d+[a-z]?|[A-Z]+(?:-[A-Z])?)(?=[　 。\*（\.])')
TAG = re.compile(r'\\tag\{([A-Za-z0-9.]+)\}')


def blocks(text):
    rows = text.splitlines()
    if not rows[0].startswith('# '):
        raise ValueError('Expect a title')
    i = 0
    while i < len(rows):
        n = i + 1
        para = rows[i].strip()
        i += 1
        if not para:
            continue
        key = ''
        if para == '$$':
            j = rows.index('$$', i)
            para = '\n'.join(rows[i:j])
            i = j + 1
            if not para.strip():
                raise ValueError('Empty display at line ' + str(n))
            tags = TAG.findall(para)
            if len(tags) > 1:
                raise ValueError('Two tags in a single display')
            key = 'eq-' + tags[0] if tags else ''
            kind = 'eq'
        elif para.startswith('|'):
            table = [para]
            while i < len(rows) and rows[i].strip().startswith('|'):
                table.append(rows[i].strip())
                i += 1
            width = table[0].count('|')
            if width < 3 or len(table) < 2 or any(row.count('|') != width for row in table):
                raise ValueError('Malformed table at line ' + str(n))
            if not re.match(r'^\|[ :|\-]+\|$', table[1]):
                raise ValueError('Missing table delimiter at line ' + str(n))
            kind = 'table'
            para = '\n'.join(table)
        elif re.match(r'^(#{1,4}) ', para):
            h, para = para.split(' ', 1)
            kind = 'title' if n == 1 else 'h' + str(len(h))
        elif para.startswith('- '):
            kind = 'bullet'
        elif re.match(r'^\d+\. ', para):
            kind = 'item'
        else:
            kind = 'p'
            match = NUMBER.match(para)
            # A step within a proof (e.g. "引理 Z4 的平滑步骤") is not a second statement.
            if match and not para[match.end():].lstrip().startswith("的"):
                key = 'th-' + match[2]
        if kind != 'eq' and para.count('$') % 2:
            raise ValueError(f'Inline math error on line {n}')
        yield [kind, n, key, para]



# ID, reader label, source, short title, and suggested routes.
VOLUMES = [
  ("Guide", "导读", "materials/Guide.md", "问题、记号与阅读路线", "Review Vol1 Vol2 Vol3 Vol4 Vol5 Vol6"),
  ("Vol1", "Ⅰ", "papers/01.md", "一般存在性与最大熵", "EN VB PC ME"),
  ("Vol2", "Ⅱ", "papers/02.md", "分箱反演与极限层数", "Vol1 EN VB PC"),
  ("Vol3", "Ⅲ", "papers/03.md", "局部观测的反演下界", "AR K AK AD AZ Vol2"),
  ("Vol4", "Ⅳ", "papers/04.md", "热力学读数与恢复", "SR Vol2 Vol3 H HR"),
  ("Vol5", "Ⅴ", "papers/05.md", "稳定性与最优误差", "VB PC AR Vol6 Ref"),
  ("Vol6", "Ⅵ", "papers/06.md", "低密度反演与 IBI", "EN VB PC SR Vol2 Ref"),
  ("EN", "EN", "proofs/EN.md", "熵的对偶与有限表", "Vol1 Vol2 VB"),
  ("VB", "VB", "proofs/VB.md", "变分取等与唯一性", "EN Vol1 PC"),
  ("PC", "PC", "proofs/PC.md", "压力曲率", "VB Vol1 AD Vol5"),
  ("ME", "ME", "proofs/ME.md", "唯一熵极值与无解", "Vol1 EN"),
  ("SR", "SR", "proofs/SR.md", "由读数恢复参数", "Vol2 Vol4 Vol5"),
  ("AR", "AR", "proofs/AR.md", "硬杆与接触段", "Vol3 AK AZ Vol5"),
  ("K", "K", "lemmas/K.md", "长程估计的命题", "AR AK AD"),
  ("AK", "AK", "proofs/AK.md", "长程涨落", "AR K AD AZ"),
  ("AD", "AD", "proofs/AD.md", "固定密度与精确匹配", "AK PC AZ HR"),
  ("AZ", "AZ", "proofs/AZ.md", "两侧延续与物理解", "Vol3 AR AK AD"),
  ("H", "H", "lemmas/H.md", "热力学引理", "Vol4 SR HR"),
  ("HR", "H-R", "lemmas/H-refs.md", "热力学引理的引用附录", "H AR K AK AD AZ"),
  ("Review", "复核", "materials/Review.md", "证明状态与复核重点", "Guide Vol1 Vol2 Vol3 Vol4 Vol5 Vol6"),
  ("Ref", "文献", "materials/References.md", "文献与研究边界", "Guide Vol1 Vol5 Vol6")
]

def collect(require_all=True):
    docs = {}
    tags = {}
    for i,(id,code,src,brief,deps) in enumerate(VOLUMES):
        if not require_all and not (ROOT/src).exists():
            continue
        text=(ROOT/src).read_text(encoding="utf-8")
        body=list(blocks(text))
        title=body[0][3]
        assert body[1][3]=='**Yuchuan Shi　香港科技大学（广州）**'
        group='总览' if i==0 else '主稿' if i<=6 else '共用' if i<=11 else '技术' if i<=16 else '附录' if i<=18 else '复核'
        for kind,ln,key,val in body:
            if key.startswith('eq-'):
                assert key[3:] not in tags,key
                tags[key[3:]]=[id,ln]
        docs[id]=dict(id=id,code=code,title=title,short=brief,src=src,body=body,
                      group=group,see=deps.split())
    if require_all:
        for key,v in docs.items():
            assert set(v['see'])<=docs.keys(),key
    return docs,tags


def main():
    import sys
    require_all='--partial' not in sys.argv
    docs,tags=collect(require_all)
    meta = io.StringIO()
    out=csv.writer(meta,delimiter='\t',lineterminator='\n')
    out.writerow(['id','code','type','source','lines','title','sha256'])
    rows = io.StringIO()
    anchors=csv.writer(rows,delimiter='\t',lineterminator='\n')
    anchors.writerow(['id','label','kind','file','line','anchor'])
    for k,d in docs.items():
        p=ROOT/d['src']
        out.writerow([k,d['code'],d['group'],d['src'],len(p.read_bytes().splitlines()),d['title'],
                      hashlib.sha256(p.read_bytes()).hexdigest()])
        for kind,line,tag,txt in d['body']:
            if tag or kind.startswith('h') or kind=='title':
                a=tag or txt
                anchors.writerow([k,a,kind,d['src'],line,'#'+k+'/L'+str(line)])
    data = dict(docs=docs, tags=tags)
    (ROOT/'tools/library.js').write_text('window.HP='+json.dumps(data,ensure_ascii=False,separators=(',',':'))+';\n',encoding='utf-8')
    (ROOT/'materials/sources.tsv').write_text(meta.getvalue(),encoding='utf-8')
    (ROOT/'materials/anchors.tsv').write_text(rows.getvalue(),encoding='utf-8')
    print(len(docs),'sources /',len(tags),'numbered displays in this edition')
    return 0


if __name__=='__main__':
    raise SystemExit(main())
