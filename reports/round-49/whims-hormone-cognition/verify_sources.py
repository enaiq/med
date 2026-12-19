#!/usr/bin/env python3
"""Check downloaded primary-source versions, anchors, and dataset lists."""
from argparse import ArgumentParser
from hashlib import sha256
from html import unescape
from html.parser import HTMLParser
from pathlib import Path
from subprocess import check_output
from json import loads,dumps
from xml.etree import ElementTree as ET
import re, unicodedata

def norm(s):
    s=unicodedata.normalize('NFKC',unescape(s)).casefold()
    s=s.translate(str.maketrans({i:'-' for i in '‑‐–−—'}))
    return re.sub(r'[\s\u00ad\u200b]+','',s)

class Text(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.out=[]
        self.inside=0
    def handle_starttag(self,t,a):
        if t in ('style','script'): self.inside+=1
    def handle_endtag(self,t):
        if t in ('style','script'): self.inside-=1
    def handle_data(self,t):
        if not self.inside: self.out.append(t)

def txt(s):
    obj=Text(); obj.feed(s); return ' '.join(obj.out)

def source_text(f,k,c):
    if k=='pdf':
        p=str(c['page'])
        return '\n'.join(check_output(['pdftotext',mode,'-f',p,'-l',p,str(f),'-'],text=True)
                         for mode in ('-raw','-layout'))
    if k=='html':
        return txt(f.read_text(encoding='utf8'))
    if k=='epmc':
        matches=[x for x in loads(f.read_text())['resultList']['result'] if x['id']==c['pmid']]
        assert len(matches)==1,c
        return txt(matches[0]['abstractText'])+' '+matches[0]['doi']
    if k=='xml':
        doc=ET.parse(f)
        if 'scope' in c: elem=doc.find('.//*[@id="'+c['scope']+'"]')
        else: elem=doc.find(c.get('path','.//body'))
        assert elem is not None,c
        return ' '.join(elem.itertext())
    raise ValueError(k)

def verify(dir,manifest):
    out={}
    for s in manifest['sources']:
        k=s['type']
        if k=='manual':
            out[s['id']]={'source_type':k,'locator':s['locator']}
            continue
        f=dir/s['filename']; h=sha256(f.read_bytes()).hexdigest()
        a={'source_type':k,'sha256':h}
        assert h==s['sha256'], (s['id'],h,s['sha256'])
        if k=='catalog':
            t=norm(f.read_text(encoding='utf-8'))
            queries=manifest['catalogue_queries']
            a['exact_terms_tested']=len(queries)
            a['exact_matches']=[q for q in queries if norm(q) in t]
        elif k=='hash_visual':
            a['locator']=s['locator']
        else:
            hits={}
            for check in s['checks']:
                t=norm(source_text(f,k,check))
                miss=[v for v in check['tokens'] if norm(v) not in t]
                assert not miss,(s['id'],check['name'],miss)
                hits[check['name']]=len(check['tokens'])
            a['verified_anchors']=hits
        out[s['id']]=a
    return out

if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('downloads',type=Path)
    args=parser.parse_args()
    s=loads(Path(__file__).with_name('sources.json').read_text())
    print(dumps(verify(args.downloads,s),ensure_ascii=False,sort_keys=True,indent=2))
