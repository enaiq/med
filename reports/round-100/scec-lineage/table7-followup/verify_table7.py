#!/usr/bin/env python3
"""Aggregate statistical fingerprints of the published 2×k Table 7."""
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import re
from sys import argv
import unicodedata

import fitz
from scipy.stats import chi2_contingency

BASE = Path(__file__).resolve().parent
REF = next(s for s in json.loads((BASE.parent / 'sources.json').read_text())['sources']
           if s['id']=='china261')


def strings(p):
    return unicodedata.normalize('NFKC', p.get_text())


def rows(seg, keys):
    out=[]
    for k in keys:
        m=re.search(r'\n'+re.escape(k.strip())+r'\n(\d+)\n(\d+)\n(\d+)\n(\d+)',seg)
        assert m,k
        out.append([int(x) for x in m.groups()])
    return list(map(list,zip(*out)))


def trim(t):
    return [[r[j] for j in range(len(r)) if t[0][j]+t[1][j]] for r in t]


def exact_ffh(t):
    """Fixed margins, two-sided probability ordering. Enumerate integer mass."""
    a,b = trim(t)
    m = [x+y for x,y in zip(a,b)]
    n = sum(a)
    choose=[[comb(k,i) for i in range(k+1)] for k in m]
    obs=1
    for z,v in zip(choose,a):
        obs*=z[v]
    def walk(i,r,w):
        if i==len(m)-1:
            if r<0 or r>m[i]:
                return 0,0,0
            u=w*choose[i][r]
            return 1,u,u if u<=obs else 0
        res=[0,0,0]
        for j in range(max(0,r-sum(m[i+1:])),min(r,m[i])+1):
            s=walk(i+1,r-j,w*choose[i][j])
            for k in range(3):
                res[k]+=s[k]
        return res
    tables,mass,hit=walk(0,n,1)
    assert mass==comb(sum(m),n)
    return dict(tables=tables,p=round(hit/mass,12))


def asymptotic(t):
    p=chi2_contingency(trim(t),correction=False)
    g=chi2_contingency(trim(t),correction=False,lambda_='log-likelihood')
    return dict(pearson=round(float(p.pvalue),12),minimum_expected=round(float(p.expected_freq.min()),8),
                likelihood_ratio=round(float(g.pvalue),12))


def main(path):
    b=path.read_bytes()
    assert sha256(b).hexdigest()==REF['sha256']
    d=fitz.open(stream=b,filetype='pdf')
    p= strings(d[8])
    loc=p.split('Tumor location\n')[1].split('Chemotherapy cycle\n')[0]
    labels=['Cervial','Upper thoracic','Middle thoracic','Lower thoracic','Overlap']
    lc=rows(loc,labels)
    p0=strings(d[4])
    loc1=p0.split('Primary site\n')[1].split('Smoking history\n')[0]
    baseline=[int(re.search(re.escape(k)+r'\n(\d+) \(',loc1)[1])
              for k in ['Cervical']+labels[1:]]
    counts=[81,91,44,44]
    assert sum(baseline)==261
    assert loc.splitlines()[:2]==['0.014','0.582']
    assert [sum(x) for x in lc]==[81,94,43,44]

    stage=rows(p.split('TNM stage\n')[1].split('Tumor length/cm')[0],
               ['I','II','III','IVA','IVB'])
    cycles=rows(p.split('Chemotherapy cycle\n')[1],['<4','≥4'])
    assert [sum(x) for x in stage]==[81,91,44,44]
    assert [sum(x) for x in cycles]==[81,91,44,44]
    assert p.split('TNM stage\n')[1].splitlines()[:2]==['<0.001','0.589']
    assert p.split('Chemotherapy cycle\n')[1].splitlines()[:2]==['0.002','0.395']

    repairs=[]
    for rid in range(2):
        for j,k in enumerate(labels):
            amended=[x[:] for x in lc[:2]]
            delta=counts[rid]-sum(amended[rid])
            if delta==0:
                continue
            amended[rid][j]+=delta
            if amended[rid][j]>=0 and [sum(x) for x in amended]==counts[:2] and all(
                x+y<=z for x,y,z in zip(*amended,baseline)):
                repairs.append(dict(row=rid,label=k,old=lc[rid][j],new=amended[rid][j],
                    exact=exact_ffh(amended),asymptotic=asymptotic(amended)))
    assert len(repairs)==1 and repairs[0]['label']=='Overlap' and repairs[0]['new']==0
    assert f"{repairs[0]['exact']['p']:.3f}"=='0.014'
    post_repairs={}
    for j,k in enumerate(labels):
        t=[x[:] for x in lc[2:]]
        t[0][j]+=1
        post_repairs[k]=asymptotic(t)
    post=asymptotic(lc[2:])
    assert f"{post['pearson']:.3f}"=='0.582'
    assert all(f"{z['pearson']:.3f}"!='0.582' for z in post_repairs.values())
    stage_post=exact_ffh(stage[2:])
    cycles_pre=asymptotic(cycles[:2])
    cycles_post=asymptotic(cycles[2:])
    assert f"{stage_post['p']:.3f}"=='0.589'
    assert f"{cycles_pre['pearson']:.3f}"=='0.002' and f"{cycles_post['pearson']:.3f}"=='0.395'
    obj=dict(pdf_sha256=REF['sha256'], n_columns_printed=counts,table7_location_columns=lc,
             table1_location_col=baseline,pre_printed_exact=exact_ffh(lc[:2]),
             pre_printed_asymptotic=asymptotic(lc[:2]),pre_single_cell_compatible_repairs=repairs,
             post_printed_exact=exact_ffh(lc[2:]),post_printed_asymptotic=post,
             post_all_repair_variants=post_repairs,
             calibration=dict(stage_post_exact=stage_post,cycles_pre=cycles_pre,cycles_post=cycles_post))
    print(json.dumps(obj,indent=2,sort_keys=True))


if __name__=='__main__':
    assert len(argv)==2, 'usage: python verify_table7.py /path/to/liu261new.pdf'
    main(Path(argv[1]))
