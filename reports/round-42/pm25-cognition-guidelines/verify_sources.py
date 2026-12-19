#!/usr/bin/env python3
"""Re-run original source anchors. Standard library + Poppler."""
import argparse
import hashlib
import html
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import unicodedata
import zipfile
import xml.etree.ElementTree as ET

def norm(s):
    s=unicodedata.normalize('NFKC',html.unescape(s)).casefold()
    for a in ('‑','‐','–','−','—'):
        s=s.replace(a,'-')
    return re.sub(r'[\s\u00ad\u200b]+','',s)

class Text(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.out=[]
        self.el=0
    def handle_starttag(self,tag,attrs):
        if tag in ('style','script'): self.el+=1
    def handle_endtag(self,tag):
        if tag in ('style','script'): self.el-=1
    def handle_data(self,text):
        if self.el==0: self.out.append(text)

def get_text(f,kind,a):
    if kind=='pdf':
        p=str(a['page'])
        return '\n'.join(subprocess.run(['pdftotext',fmt,'-f',p,'-l',p,str(f),'-'],check=True,capture_output=True,text=True).stdout for fmt in ('-raw','-layout'))
    if kind=='docx_table':
        ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
        with zipfile.ZipFile(f) as z: root=ET.fromstring(z.read('word/document.xml'))
        tbl=root.findall('.//w:tbl',ns)[a['table']-1]
        return '\n'.join(' '.join(''.join(t.text or '' for t in c.findall('.//w:t',ns)) for c in row.findall('w:tc',ns)) for row in tbl.findall('w:tr',ns))
    if kind=='pubmed_xml':
        doc=ET.parse(f)
        for art in doc.findall('.//PubmedArticle'):
            if art.findtext('.//MedlineCitation/PMID')==a['pmid']:
                return ' '.join(art.itertext())
        raise ValueError(a)
    if kind=='bioc_json':
        def passages(node):
            if isinstance(node,list):
                for t in node: yield from passages(t)
            elif isinstance(node,dict):
                if isinstance(node.get('text'),str): yield node['text']
                for t in node.values(): yield from passages(t)
        return ' '.join(passages(json.loads(f.read_text())))
    if kind=='jats_xml':
        tree=ET.parse(f)
        tag=a.get('node','ref')
        node=tree.find('.//'+tag+'[@id="'+a['scope']+'"]') if 'scope' in a else tree.find(a.get('path','.//body'))
        assert node is not None,a
        return ' '.join(node.itertext())
    if kind=='registry_json':
        x=json.loads(f.read_text())
        for part in a.get('path',[]):
            x=x[part]
        return json.dumps(x,ensure_ascii=False)
    if kind=='news_json_html':
        source=json.loads(f.read_text(encoding='utf-8'))['data']['news']['content']
        if 'ref' in a:
            prefix=r'<p[^>]*>\s*\['+str(a['ref'])+r'\]'
            match=re.search(prefix+r'.*?</p>',source,re.I|re.S)
            assert match,a
            source=match[0]
        obj=Text()
        obj.feed(source)
        return ' '.join(obj.out)
    s=f.read_text(encoding=a.get('encoding','utf-8'))
    if kind=='extracted_text':
        return s
    if kind=='html':
        obj=Text()
        obj.feed(s)
        return ' '.join(obj.out)
    if kind=='jats_html':
        part=re.search(r'xmlData:("(?:[^"\\]|\\.)*")',s)
        assert part,f
        tree=ET.fromstring(json.loads(part[1]))
        node=tree.find('.//ref[@id="'+a['scope']+'"]') if 'scope' in a else tree.find(a.get('path','.//body'))
        assert node is not None,a
        return ' '.join(node.itertext())
    raise ValueError(kind)

def audit(orig,cat,manifest):
    out={}
    for s in manifest['sources']:
        k=s['type']
        if k=='manual':
            continue
        f=(cat if k=='catalogue' else orig)/s['filename']
        r={'sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'source_type':k}
        if 'expected_sha256' in s:
            assert r['sha256']==s['expected_sha256'],(s['id'],r['sha256'],s['expected_sha256'])
        if k=='catalogue':
            t=norm(f.read_text(encoding='utf-8'))
            r['matched_exact_queries']=[q for q in manifest['catalogue_queries'] if norm(q) in t]
            r['exact_queries_tested']=len(manifest['catalogue_queries'])
        else:
            hits={}
            for a in s['checks']:
                v=norm(get_text(f,k,a))
                m=[z for z in a['tokens'] if norm(z) not in v]
                assert not m,(s['id'],a['name'],m)
                unexpected=[z for z in a.get('absent_tokens',[]) if norm(z) in v]
                assert not unexpected,(s['id'],a['name'],unexpected)
                hits[a['name']]=len(a['tokens'])
            r['verified_anchors']=hits
        out[s['id']]=r
    return out

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('originals',type=Path)
    parser.add_argument('--catalogues',type=Path)
    args=parser.parse_args()
    m=json.loads(Path(__file__).with_name('sources.json').read_text())
    print(json.dumps(audit(args.originals,args.catalogues or args.originals,m),ensure_ascii=False,sort_keys=True,indent=2))
