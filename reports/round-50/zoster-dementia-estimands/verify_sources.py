#!/usr/bin/env python3
"""Verify original version identifiers, source anchors and primary OSF statistics."""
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
D=loads((BASE/'inputs.json').read_text())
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
def check_harris(f):
    root=jats(f,'xml')
    t=lambda k:[[''.join(q.itertext()).strip() for q in x] for x in
       root.find('.//*[@id="jad-95-jad221231-t00'+k+'"]').findall('.//tbody/tr') if len(x)==5]
    counts,t3=t('2'),t('3')
    ref=D['harris_table_2_counts_and_table_3_rr_arr']
    assert len(counts)==len(t3)==len(ref)==13
    for a,b,z in zip(counts,t3,ref):
        assert a[0].rstrip('*ab')==b[0].rstrip('*ab').strip(), (a,b)
        assert [int(x.replace(',','')) for x in a[1:]]==z[1:5], z
        assert [x.split()[0] for x in b[1:3]]==z[5:], z
    return len(ref)
def check_rds(f):
    try: import rdata
    except ModuleNotFoundError as err: raise SystemExit('RDS verification requires: python -m pip install rdata') from err
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='Missing constructor for R class "data.table".*')
        x=rdata.read_rds(f)
    assert str(x['cohort1'][0])=='After Oct 2017' and str(x['cohort2'][0])=='Before Oct 2017'
    k=[str(t) for t in x['outcomeNames']].index('Dementia')
    z=x['outcomes'][k]
    m=z['RMST']; km=z['KM']; t=km['time']; f0=1-km['values2']; f1=1-km['values1']
    f=lambda x:float(x)
    calc=dict(rr=[f(m['rRMTL'][0]),*[f(v) for v in m['rRMTL.ci']]],
        difference_days=[f(m['dRMST'][0]),*[f(v) for v in m['dRMST.ci']]],
        km_control_end=f(f0[-1]),km_later_end=f(f1[-1]),km_t=[int(t[0]),int(t[-1])],
        integral_time_lost_control=f(sum((t[1:]-t[:-1])*f0[:-1])),
        integral_time_lost_later=f(sum((t[1:]-t[:-1])*f1[:-1])))
    for key, val in calc.items():
        JSON=D['taquet']['osf_primary'][key]
        a=val if isinstance(val,list) else [val]
        b=JSON if isinstance(JSON,list) else [JSON]
        assert len(a)==len(b) and all(abs(i-j)<5e-9 for i,j in zip(a,b)),key
    return len(calc)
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
        elif k=='rds':
            a['verified_aggregate_arrays']=check_rds(f)
        else:
            hits={}
            for check in s['checks']:
                txt=norm(source_text(f,k,check))
                miss=[v for v in check['tokens'] if norm(v) not in txt]
                assert not miss,(s['id'],check['name'],miss)
                hits[check['name']]=len(check['tokens'])
            a['verified_anchors']=hits
            if s['id']=='P4-Harris-original': a['matched_numeric_rows']=check_harris(f)
        out[s['id']]=a
    return out
if __name__=='__main__':
    ap=ArgumentParser(); ap.add_argument('downloads',type=Path); args=ap.parse_args()
    out=verify(args.downloads,loads((BASE/'sources.json').read_text()))
    print(dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
