#!/usr/bin/env python3
"""Verify versioned original publications, anchors, figure hashes and registry objects."""
from argparse import ArgumentParser
from hashlib import sha256
from html import unescape
from html.parser import HTMLParser
from pathlib import Path
from subprocess import check_output
from json import loads,dumps
from xml.etree import ElementTree as ET
import re, sys, unicodedata, warnings

BASE=Path(__file__).resolve().parent
def norm(s):
    s=unicodedata.normalize('NFKC',unescape(s)).casefold()
    s=s.translate(str.maketrans({i:'-' for i in '‑‐–−—'}))
    return re.sub(r'[\s\u00ad\u200b]+','',s)
class HTMLText(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True); self.out=[]; self.hidden=0
    def handle_starttag(self,t,a):
        if t in ('style','script'): self.hidden+=1
    def handle_endtag(self,t):
        if t in ('style','script'): self.hidden-=1
    def handle_data(self,t):
        if not self.hidden: self.out.append(t)
def html_text(s):
    o=HTMLText(); o.feed(s); return ' '.join(o.out)
def jats(f,k):
    if k=='xml': return ET.parse(f).getroot()
    return ET.fromstring(loads(re.search(r'xmlData:("(?:[^"\\]|\\.)*")',f.read_text()).group(1)))
def source_text(f,k,c):
    if k=='pdf':
        p=str(c['page'])
        return '\n'.join(check_output(['pdftotext',mode,'-f',p,'-l',p,str(f),'-'],text=True)
                         for mode in ('-raw','-layout'))
    if k=='html': return html_text(f.read_text())
    if k=='raw': return f.read_text()
    if k=='registry': return dumps(loads(f.read_text())['protocolSection'],ensure_ascii=False)
    if k=='epmc':
        m=[x for x in loads(f.read_text())['resultList']['result'] if x['id']==c['pmid']]
        assert len(m)==1
        return html_text(m[0]['abstractText'])+' '+m[0]['doi']
    if k in ('xml','jats_html'):
        root=jats(f,k)
        e=root.find('.//*[@id="'+c['scope']+'"]') if 'scope' in c else root.find(c.get('path','.//body'))
        assert e is not None, c
        return ' '.join(e.itertext())
    raise ValueError(k)
def verify(dir,manifest):
    out={}
    for s in manifest['sources']:
        k=s['type']
        if k=='manual':
            out[s['id']]={'source_type':k,'locator':s['locator']}; continue
        f=dir/s['filename']; h=sha256(f.read_bytes()).hexdigest()
        a={'source_type':k,'sha256':h}
        assert h==s['sha256'],(s['id'],h,s['sha256'])
        if k=='catalog':
            txt=norm(f.read_text())
            queries=manifest['catalogue_queries']
            a['exact_terms_tested']=len(queries)
            a['exact_matches']=[q for q in queries if norm(q) in txt]
        elif k=='hash_visual':
            a['locator']=s['locator']
        else:
            hits={}
            for check in s['checks']:
                txt=norm(source_text(f,k,check))
                miss=[v for v in check['tokens'] if norm(v) not in txt]
                assert not miss,(s['id'],check['name'],miss)
                hits[check['name']]=len(check['tokens'])
            a['verified_anchors']=hits
        out[s['id']]=a
    return out
if __name__=='__main__':
    ap=ArgumentParser(); ap.add_argument('downloads',type=Path); args=ap.parse_args()
    out=verify(args.downloads,loads((BASE/'sources.json').read_text()))
    print(dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
