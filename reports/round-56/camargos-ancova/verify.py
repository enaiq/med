"""Reproduce baseline-adjusted arm contrasts from published aggregate moments."""
import argparse
import collections
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import re

from scipy.stats import f, t

HERE=Path(__file__).resolve().parent
names=['night_sleep_minutes','wake_after_sleep_onset_minutes','percent_asleep',
       'number_of_awakenings','day_sleep_minutes','number_of_naps']
sha='b9ef28fbcca8e4d02ffe030698010de0e60facf74ea4b945e99d29f0569ca540'
printed_f=dict(zip(names,[5.09,1.87,8.05,4.06,.17,.75]))
printed_p=dict(zip(names,[.045,.302,.013,.106,.753,.623]))

def verify_pdf(pdf, grouped):
    import fitz
    assert hashlib.sha256(pdf.read_bytes()).hexdigest()==sha
    with fitz.open(pdf) as d:
        p=d[38]
        content=' '.join(p.get_text().split())
        assert 'Tabela 5.' in content and 'Sombreado é o grupo que usou placebo' in content
        pix=p.get_pixmap()
        groups=collections.defaultdict(list)
        numeric=collections.defaultdict(list)
        for x0,y0,_,_,s,*_ in p.get_text('words'):
            if 130<x0<630 and 98<y0<487 and re.fullmatch(r'[0-9]+[,.][0-9]+',s):
                numeric[round(y0,1)].append((x0,int(100*Decimal(s.replace(',','.')))))
        for y,row in sorted(numeric.items()):
            assert len(row)==12
            arm='placebo' if max(pix.pixel(135,round(y+5)))<220 else 'trazodone'
            groups[arm].append([v for _,v in sorted(row)])
        for i,name in enumerate(names):
            for arm,rr in groups.items():
                x,y=zip(*((row[2*i],row[2*i+1]) for row in rr))
                assert [len(x),sum(x),sum(y),sum(v*v for v in x),sum(v*v for v in y),
                        sum(u*v for u,v in zip(x,y))]==grouped[name][arm]
        assert {g:sum(r[1]-r[0]>=3000 for r in rr) for g,rr in groups.items()}=={'trazodone':9,'placebo':5}

def fit(rows):
    def center(v):
        n,x,y,xx,yy,xy=v
        return n,x/n,y/n,xx-x*x/n,yy-y*y/n,xy-x*y/n
    l, r=map(center,(rows['trazodone'],rows['placebo']))
    n, mx,my=l[0],l[1]-r[1],l[2]-r[2]
    m=r[0]
    xx,yy,xy=[l[i]+r[i] for i in (3,4,5)]
    df=n+m-3
    slope=xy/xx
    effect=my-slope*mx
    se=math.sqrt((yy-xy*slope)/df*(1/n+1/m+mx*mx/xx))
    F=(effect/se)**2
    k=t.ppf(.975,df)
    return dict(n=[n,m],baseline_arm_means=[l[1]/100,r[1]/100],df=df,contrast=effect/100,
                ci95=[(effect-k*se)/100,(effect+k*se)/100],F=F,P=float(f.sf(F,1,df)))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--pdf',type=Path)
    args=ap.parse_args()
    grouped=json.loads((HERE/'inputs.json').read_text())
    if args.pdf: verify_pdf(args.pdf,grouped)
    result={}
    for key in names:
        result[key]=fit(grouped[key])|{'printed_F':printed_f[key],'printed_P':printed_p[key]}
    assert sum(round(r['F'],2)==r['printed_F'] for r in result.values())==5
    print(json.dumps(result,indent=2))
