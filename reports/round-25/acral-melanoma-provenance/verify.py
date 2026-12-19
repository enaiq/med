#!/usr/bin/env python3
"""Reproduce the aggregate cohort audit. Python ≥3.10, pymupdf, openpyxl, scipy."""
import argparse
from collections import Counter,defaultdict
import hashlib
import io
import json
from math import comb
from pathlib import Path
import re
from statistics import mean,median
import unicodedata
from urllib.request import Request,urlopen
from xml.etree import ElementTree as E

import fitz
from openpyxl import load_workbook
from scipy.stats import mannwhitneyu

ROOT=Path(__file__).resolve().parent
Z='GSE215120'; L='GSE189889'; A='HRA006779'; EGA='EGAD00001009291'

def sha(b): return hashlib.sha256(b).hexdigest()

def normalize(x):
    return ' '.join(unicodedata.normalize('NFKC',x).split())

def xt(e): return normalize(''.join(e.itertext()))

def sofield(b,k):
    return re.findall(r'^!'+k+r' = ([^\r\n]*)',b.decode('utf-8'),re.M)

def key(st):
    return re.sub(r'[^a-z0-9]','',st.casefold())

def source_metadata(content):
    pools={}
    for src in (Z,L):
        raw=content(src+'-gsm.soft').decode('utf-8')
        arr=re.split(r'^\^SAMPLE = (GSM\d+)\s*$',raw,flags=re.M)
        labels={}
        for i in range(1,len(arr),2):
            gsm,s=arr[i:i+2]
            title=sofield(s.encode(),'Sample_title')[0]
            if src==Z:
                label=title.removeprefix('melanoma scRNA ')
                r=re.match(r'(Acral|Cutaneous)(\d+)',label,re.I)
                group='AM' if r[1].casefold()=='acral' else 'CM'
                donor=r[1].casefold()+r[2]
            else:
                label=title.removeprefix('Acral melanoma, ')
                r=re.match(r'(?:MOF-AM|Acral-)(\d+)',label,re.I)
                group,donor='AM','AM'+str(int(r[1]))
            labels[gsm]=(key(label),group,donor)
        pools[src]=labels
    assert (len(pools[Z]),len(pools[L]))==(11,9)
    x=E.fromstring(content('Zhang.xml'))
    text=xt(x)
    assert '5 acral and 3 cutaneous tumor specimens from 6 melanoma patients' in text
    assert 'pre- and post-treatment samples from one patient' in text
    a=E.fromstring(content('LiOriginal.xml'))
    assert '9 surgical specimens from 8 patients' in xt(a)
    assert 'matched primary and lymph node metastasis samples' in xt(a)
    return pools

def zhao(content,pools):
    d=fitz.open(stream=content('Zhao-supplement.pdf'),filetype='pdf')
    assert len(d)==15
    pages={p+1:d[p].get_text(sort=True) for p in (13,14)}
    assert 'Table S1 Summary of scRNA-seq datasets' in pages[14]
    assert 'Table S2 Summary of the melanoma sample information' in pages[14]
    summary,tail=pages[14].split('Table S2 Summary of the melanoma sample information')
    assert re.search(r'EGAD00001009291.*?Posniak et al. \(27\)',summary)
    entries=defaultdict(list)
    for ln in (tail+'\n'+pages[15]).splitlines():
        if not re.search(r'(All cell types|Melanoma cells only)',ln): continue
        m=re.match(r'^\s*(\S+)\s+(AM|CM)\s+.+?(HRA006779|GSE215120|GSE189889|EGAD00001009291)',ln)
        assert m,'table row extraction'
        sid,diag,src=m.groups()
        if src==EGA: assert 'Li et al. (28)' in ln and 'Melanoma cells only' in ln
        entries[src].append((sid,diag))
    c={s:dict(Counter(k for _,k in v)) for s,v in entries.items()}
    assert c=={A:{'AM':21,'CM':4},Z:{'AM':7,'CM':4},L:{'AM':9},EGA:{'AM':2,'CM':10}}
    upper={'AM':0,'CM':0}
    proven={}
    for src,v in entries.items():
        if src in pools:
            assert {sid for sid,_ in v}==set(pools[src])
            donor=defaultdict(set)
            for sid,label in v:
                assert pools[src][sid][1]==label
                donor[label].add(pools[src][sid][2])
            proven[src]={k:len(s) for k,s in donor.items()}
            for k,s in donor.items():upper[k]+=len(s)
        else:
            for _,group in v:upper[group]+=1
    assert upper=={'AM':37,'CM':17}
    p=E.fromstring(content('Zhao-meta.xml'))
    assert '39 AM patients and 18 CM cases' in xt(p.find('.//Abstract'))
    ega=content('EGA-study.html').decode('utf-8')
    assert EGA in ega and 'EGAS00001006488' in ega and 'pozniak' in ega.casefold()
    return dict(source_sites_S1_pdf_page=14,table_S2_pdf_pages=[14,15],
       source_by_diagnosis=c,EGA_S1_citation='Pozniak [27]',EGA_S2_printed_citation='Li [28]',
       EGA_rows_with_S2_citation=12,published_tumor_atlas={'AM':39,'CM':18},GEO_known_donor_counts=proven,
       tumor_atlas_unique_donor_upper_bounds=upper,
       all_cell_listed_tissues={'AM':37,'CM':8},all_cell_listed_AM_unique_donor_upper_bound=35)

def aacr(content,pools):
    w=load_workbook(io.BytesIO(content('AACR-S1.xlsx')),read_only=True,data_only=True).active
    assert w['C2'].value=='patients' and w['G2'].value=='scRNA-seq'
    ext=[]
    own=0
    for row,r in enumerate(w.values,1):
        if str(r[6]).strip().upper()!='YES':continue
        if r[5]=='in_house':
            own+=1;continue
        ext.append((row,r[1],r[2],r[3],r[5]))
    assert (own,len(ext),len({x[2] for x in ext}))==(25,17,13)
    lookup={label:(src,group,donor) for src,o in pools.items() for label,group,donor in o.values()}
    mapped={}
    for row,lab,d,group,credit in ext:
        src,disease,donor=lookup[key(lab)]
        assert group==disease
        mapped[row]=(src,donor,d,credit)
    assert len({x[:2] for x in mapped.values()})==14
    assert mapped[38][2]==mapped[41][2] and mapped[38][:2]!=mapped[41][:2]
    assert mapped[49][0]==L and mapped[49][3]=='Lin et.al'
    assert 'remaining 17 patients' in xt(E.fromstring(content('AACR.xml')))
    return dict(worksheet='Sheet1',filter='scRNA-seq = YES',external_S1_rows=[37,53],
       external_rows=17,external_printed_unique_donor_codes=13,
       external_source_distinct_donors_upper_bound=14,
       inconsistently_merged_sheet_rows=[38,41],secondary_author_field_sheet_row=49)

def fields(content):
    w=load_workbook(io.BytesIO(content('Zhang-SourceData.xlsx')),read_only=True,data_only=True)
    data={}
    for tab,targets in [('Figure 3F',['Treg']),('Figure 5C,5D,5E',['PD1','TIM3','GZMB'])]:
        sheet=w[tab]
        records=list(sheet.values)[2:]
        assert len(records)==40
        for i,target in enumerate(targets,1):
            v=defaultdict(list)
            for row in records:
                specimen=re.sub(r'_\d+$','',row[0])
                v[specimen].append(float(row[i]))
            assert len(v)==8 and {len(s) for s in v.values()}=={5}
            a={k:z for k,z in v.items() if k.startswith('AM')}
            b={k:z for k,z in v.items() if k.startswith('CM')}
            aug={'fields':[[x for z in seq.values() for x in z] for seq in (a,b)],
                 'specimens':[[mean(z) for z in seq.values()] for seq in (a,b)]}
            ag=[]
            for seq in (a,b):
                grouping=defaultdict(list)
                for key,z in seq.items():
                    grouping[re.sub('[_.-]?(?:pre|post|lym)$','',key,flags=re.I)].extend(z)
                ag.append([mean(z) for z in grouping.values()])
            aug['donors']=ag
            ans={}
            for unit,(u,h) in aug.items():
                method='asymptotic' if unit=='fields' and target=='Treg' else 'exact'
                r=mannwhitneyu(u,h,alternative='two-sided',method=method,use_continuity=True)
                ans[unit]=dict(n=[len(u),len(h)],method=method,U=float(r.statistic),P=float(r.pvalue))
            assert ans['fields']['n']==[25,15] and ans['specimens']['n']==[5,3]
            assert ans['donors']['n']==[4,2] and abs(ans['donors']['P']-2/comb(6,2))<1e-12
            if target=='Treg':
                ans['fields']['group_pooled_medians']=list(map(median,aug['fields']))
                ans['fields']['group_means_of_specimen_medians']=[mean(median(z) for z in k.values()) for k in (a,b)]
            data[target]=ans
    for t,reported in {'Treg':2.337e-6,'PD1':2.204e-7,'TIM3':.0001293,'GZMB':5.966e-10}.items():
        assert abs(data[t]['fields']['P']/reported-1)<.0003
    return dict(group_field_counts=[25,15],group_specimen_counts=[5,3],group_donor_counts=[4,2],
       exact_min_P_if_donor_unit_two_sided=2/comb(6,2),endpoints=data)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=ROOT/'source')
    p.add_argument('--output',type=Path,default=ROOT/'results.json')
    p.add_argument('--offline',action='store_true')
    a=p.parse_args();a.cache.mkdir(parents=True,exist_ok=True)
    sources=json.loads((ROOT/'sources.json').read_text())['downloads']
    cached={}
    def content(n):
        if n in cached:return cached[n]
        f=a.cache/n; r=sources[n]
        if not f.exists():
            if a.offline:raise SystemExit(f'missing {f}')
            req=Request(r['url'],headers={'User-Agent':'Mozilla/5.0 (public evidence audit)'})
            with urlopen(req,timeout=80) as dl:b=dl.read()
            if sha(b)!=r['sha256'] or len(b)!=r['bytes']:raise SystemExit(f'version changed {n}')
            f.write_bytes(b)
        b=f.read_bytes()
        assert sha(b)==r['sha256'],n
        cached[n]=b
        return b
    pools=source_metadata(content)
    data=dict(zhao=zhao(content,pools),aacr=aacr(content,pools),zhang=fields(content))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')

if __name__=='__main__':main()
