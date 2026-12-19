#!/usr/bin/env python3
"""Revalidate public source anchors and frozen file hashes. Python stdlib, Poppler."""
import argparse
import hashlib
import html
import json
import re
import struct
import subprocess
import unicodedata
import xml.etree.ElementTree as ET
import zipfile
from html.parser import HTMLParser
from pathlib import Path

def norm(s):
    s=unicodedata.normalize('NFKC',html.unescape(s)).casefold()
    for c in ('‑','‐','–','−','—'):
        s=s.replace(c,'-')
    return re.sub(r'[\s\u00ad\u200b]+','',s)

class Text(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.parts=[]
    def handle_data(self,data):
        self.parts.append(data)
    def get(self,s):
        self.feed(s)
        return ' '.join(self.parts)

def xlsx(p):
    ns={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    with zipfile.ZipFile(p) as z:
        strings=[''.join(x.itertext()) for x in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si',ns)]
        root=ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
    vals={}
    for c in root.findall('.//m:c',ns):
        v=c.findtext('m:v',default=None,namespaces=ns)
        if v is not None:
            vals[c.get('r')]=strings[int(v)].strip() if c.get('t')=='s' else v
    return vals

def extract(p,typ,q):
    if typ=='pdf':
        page=str(q['page'])
        return '\n'.join(subprocess.run(['pdftotext',fmt,'-f',page,'-l',page,str(p),'-'],check=True,capture_output=True,text=True).stdout for fmt in ('-raw','-layout'))
    if typ=='xml':
        return ' '.join(ET.parse(p).getroot().itertext())
    if typ=='registry':
        d=json.loads(p.read_text())['protocolSection']
        if 'module' in q:
            d=d[q['module']]
        return json.dumps(d,ensure_ascii=False)
    original=p.read_text(encoding='utf-8')
    if typ=='jats':
        ref_id=q['scope']
        embedded=re.search(r'xmlData:("(?:[^"\\]|\\.)*")',original)
        assert embedded,p
        root=ET.fromstring(json.loads(embedded[1]))
        ref=root.find(f'.//ref[@id="{ref_id}"]')
        assert ref is not None,ref_id
        return ''.join(ref.itertext())
    if typ=='html':
        return Text().get(original)
    raise ValueError(typ)

def validate(folder,catalogues,manifest):
    results={}
    for s in manifest['sources']:
        typ=s['type']
        if typ=='manual':
            continue
        path=(catalogues if typ=='catalogue' else folder)/s['filename']
        digest=hashlib.sha256(path.read_bytes()).hexdigest()
        res={'sha256':digest,'source_type':typ}
        if typ=='png':
            raw=path.read_bytes()
            assert raw[:8]==b'\x89PNG\r\n\x1a\n'
            size=struct.unpack('>II',raw[16:24])
            assert list(size)==s['dimensions_px'],(path,size)
            res['dimensions_px']=size
            res['visual_locator']=s['locator']
        elif typ=='catalogue':
            hay=norm(path.read_text())
            res['exact_queries_present']=[q for q in manifest['catalogue_queries'] if norm(q) in hay]
            res['query_total']=len(manifest['catalogue_queries'])
        elif typ=='xlsx':
            cells=xlsx(path)
            a=s['cells']
            bad=[k for k,v in a.items() if norm(cells.get(k,''))!=norm(v)]
            assert not bad,(s['id'],[(k,cells.get(k),a[k]) for k in bad])
            res['cells_verified']=list(a)
        else:
            anchors={}
            for chk in s['checks']:
                h=norm(extract(path,typ,chk))
                miss=[t for t in chk['tokens'] if norm(t) not in h]
                assert not miss,(s['id'],chk['name'],miss)
                anchors[chk['name']]=len(chk['tokens'])
            res['anchors_verified']=anchors
        results[s['id']]=res
    return results

parser=argparse.ArgumentParser()
parser.add_argument('originals',type=Path)
parser.add_argument('--catalogues',type=Path)
a=parser.parse_args()
manifest=json.loads(Path(__file__).with_name('sources.json').read_text())
print(json.dumps(validate(a.originals,a.catalogues or a.originals,manifest),ensure_ascii=False,indent=2,sort_keys=True))
