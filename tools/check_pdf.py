"""Inspect the page trees, metadata, links and rendered pages of the review edition."""
import argparse
from pathlib import Path
import csv
import re
from collections import Counter
import pypdfium2 as pdfium
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
BAD = re.compile(r'file:/|/Users/|/private/var/|/home/|[A-Za-z]:\\Users\\|(?:[^\s@]+)@[^\s@.]+\.[a-z]+', re.I)


def ensure(condition, *where):
    if not condition:
        raise ValueError(' '.join(map(str,where)))


def inspect_outline(reader):
    def descend(entries):
        count = 0
        for obj in entries:
            if isinstance(obj,list):
                count += descend(obj)
            else:
                n = reader.get_destination_page_number(obj)
                ensure(n is not None and 0 <= n < len(reader.pages), 'Missing bookmark target', obj.title)
                ensure(not BAD.search(obj.title), 'Non-public bookmark')
                count += 1
        return count
    return descend(reader.outline)


def inspect(path):
    r = PdfReader(path)
    ensure(r.metadata.author=='Yuchuan Shi' and '均由 AI 完成' in r.metadata.subject,path.name,'credit')
    ensure(not BAD.search(str(r.metadata)),path.name,'metadata')
    ensure(not r.is_encrypted and '/OpenAction' not in r.root_object and
           '/EmbeddedFiles' not in r.root_object.get('/Names',{}),path.name,'PDF document action')
    if '/Metadata' in r.root_object:
        ensure(not BAD.search(r.root_object['/Metadata'].get_data().decode('utf8','ignore')),path.name,'XMP')
    count=inspect_outline(r)
    ensure(count>0,path.name,'Missing bookmarks')
    links=Counter()
    targets=[]
    registered={p.indirect_reference.idnum for p in r.pages}
    for idx,page in enumerate(r.pages,1):
        box=page.mediabox
        ensure(589<float(box.width)<602 and 835<float(box.height)<852,path.name,idx,'Page size')
        for ref in page.get('/Annots',[]):
            ann=ref.get_object()
            if '/A' not in ann:
                continue
            a=ann['/A']
            kind=a.get('/S')
            ensure(kind in ('/URI','/GoTo'),path.name,idx,kind)
            if kind=='/URI':
                u=a['/URI']
                ensure(u.startswith(('http://','https://')) and not BAD.search(u),path.name,idx,'Unexpected URI')
            elif kind=='/GoTo':
                dest=a['/D'][0]
                ensure(dest.idnum in registered,path.name,'destination',idx)
                if idx<=3:targets.append(dest.idnum)
            if kind=='/URI':
                ensure('proof.invalid' not in a['/URI'],path.name,'placeholder',idx)
            links[kind]+=1
    return len(r.pages),count,links,targets


def render(doc,index):
    page=doc[index]
    bmp=page.render(scale=.50,grayscale=True)
    try:
        a=bytes(bmp.buffer)
        ensure(sum(v<224 for v in a)>125,'Blank page',index+1)
        return a
    finally:
        bmp.close()
        page.close()


def main():
    import json
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compare',action='store_true',help='Compare rendered module pages before and after binding')
    args=parser.parse_args()
    page_table=json.loads((ROOT/'tools/pages.js').read_text(encoding='utf-8').split('=',1)[1].strip().rstrip(';'))
    paths=[ROOT/'Henderson-six.pdf']
    total=0
    for ix,path in enumerate(paths):
        pn,marks,links,targets=inspect(path)
        doc=pdfium.PdfDocument(path)
        ensure(pn==len(doc),'Page count',path.name)
        if not ix:
            reader=PdfReader(path)
            indexes=list(page_table.items())
            ensure(len(indexes)==21,'Proof sections')
            for i in range(3):render(doc,i)
            off=3
            for key,pages in indexes:
                ensure(reader.pages[off].indirect_reference.idnum in targets,'Missing contents target',key)
                ref=pdfium.PdfDocument(ROOT/'build/raw'/(key+'.pdf')) if args.compare else None
                if ref:ensure(len(ref)==len(pages),'Unbound count',key)
                for j,(ln,global_page) in enumerate(pages):
                    ensure(global_page==off+j+1,'Mismatch',key,j,ln)
                    a=render(doc,global_page-1)
                    if ref:ensure(a==render(ref,j),'Changed rendered content',key,j+1)
                if ref:ref.close()
                off+=len(pages)
            ensure(pn==off,'Bound page count')
            ensure(links['/GoTo']>500,'Unexpectedly few formula links')
        else:
            ensure(len(page_table[path.stem])==pn,'Reference map',path.name)
            for i in range(pn):render(doc,i)
        total+=pn
        print(path.name,pn,'pages,',marks,'bookmarks,',links['/GoTo'],'internal and',links['/URI'],'external links')
        doc.close()
    print('PASS',total,'pages rendered. Local layout and links only.')
    if args.compare:print('All 21 modules match pre-binding renders.')


if __name__=='__main__':
    main()

