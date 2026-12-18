#!/usr/bin/env python3
"""Standard-library recomputation of the three two-by-two tests in Chen et al., 2013, Table 2."""
import json, hashlib, math, pathlib, sys, urllib.request
from xml.etree import ElementTree as E
from fractions import Fraction
URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC3845539.1/PMC3845539.1.xml'
XML_SHA='881f615b09e41fcc229aff0c5ad69b1d234cca4f24904e54a5af72e27e3f413d'
if len(sys.argv)>1: raw=pathlib.Path(sys.argv[1]).read_bytes()
else:
    with urllib.request.urlopen(URL,timeout=60) as f: raw=f.read()
assert hashlib.sha256(raw).hexdigest()==XML_SHA, 'Source version differs: inspect before reusing these results.'
doc=E.fromstring(raw)
tables=[t for t in doc.iter('table-wrap') if t.findtext('label','').strip()== 'Table 2.']
assert len(tables)==1
def clean(el): return ' '.join(''.join(el.itertext()).split())
rows=[[clean(c) for c in row] for row in tables[0].findall('.//tbody/tr')]
expected=[('Lesion','0.005',[[26,23],[13,5]]),('Osteoradionecrosis','<0.001',[[13,25],[26,3]]),('Carotid artery exposure','<0.001',[[9,24],[30,4]])]
def pfit(a,b,c,d,yates=False):
    total=a+b+c+d; den=(a+b)*(c+d)*(a+c)*(b+d)
    val=total*max(0,abs(a*d-b*c)-(total/2 if yates else 0))**2/den
    return val, math.erfc(math.sqrt(val/2))
def fisher(a,b,c,d):
    row=a+b; n=row+c+d; col=a+c
    weights=[math.comb(col,i)*math.comb(n-col,row-i) for i in range(max(0,row+col-n),min(row,col)+1)]
    obs=math.comb(col,a)*math.comb(n-col,b)
    return float(Fraction(sum(w for w in weights if w<=obs),sum(weights)))
for i,(label,p,pair) in enumerate(expected):
    i*=3; tab=[[int(r[1]),int(r[2])] for r in rows[i+1:i+3]]
    assert rows[i][0]==label and rows[i][-1]==p and tab==pair
    (a,b),(c,d)=tab
    print(json.dumps(dict(label=label,published_P=p,table=tab,pearson_chi2=pfit(a,b,c,d)[0],pearson_P=pfit(a,b,c,d)[1],yates_P=pfit(a,b,c,d,True)[1],two_sided_fisher_P=fisher(a,b,c,d))))
pvals=[pfit(49-k,k,k-10,28-k)[1] for k in range(10,29)]
print('Tables with fixed margins and Pearson P rounding to 0.005:',sum(.0045<=p<.0055 for p in pvals),'of',len(pvals))

