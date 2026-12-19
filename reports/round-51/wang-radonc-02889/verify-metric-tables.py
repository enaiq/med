#!/usr/bin/env python3
"""Read formal Springer DOCX and reconcile rounded binary performance tables."""
from pathlib import Path
from decimal import Decimal
from collections import defaultdict, Counter
from zipfile import ZipFile
import hashlib,json,math,re,sys,xml.etree.ElementTree as E
p=Path(sys.argv[1]); f=p/'zh-supp.docx'; article=p/'zh-02889.pdf'
ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
def cell(x):return ''.join(v.text or '' for v in x.findall('.//w:t',ns)).strip()
def getid(d):return re.search(r'Supplementary Table\s+(\d+)\.',d)
doc=ZipFile(f)
x=E.fromstring(doc.read('word/document.xml'))
w={}
table=None
for b in x.find('w:body',ns):
    if b.tag.endswith('}p') and (m:=getid(cell(b))):
        table=int(m[1])
    if b.tag.endswith('}tbl') and table is not None:
        assert table not in w
        w[table]=[[cell(c) for c in rr.findall('w:tc',ns)] for rr in b.findall('w:tr',ns)]
        table=None
def chk(x,t,n):return n>0 and (2*t-1)*n<=2000*x<=(2*t+1)*n
def nearest(t,m):
    lo=max(0,((2*t-1)*m+1999)//2000)
    hi=min(m,((2*t+1)*m)//2000)
    return range(lo,hi+1)
def mat(n,q):
    ac,se,sp,pp,nv=q
    for p in range(1,n):
        m=n-p
        for tp in nearest(se,p):
            for tn in nearest(sp,m):
               fp=m-tn; fn=p-tp
               if chk(tp+tn,ac,n) and chk(tp,pp,tp+fp) and chk(tn,nv,tn+fn):
                   yield [tp,fn,tn,fp]
def norm(s):
    s=s.casefold()
    if 'train' in s:return 'training'
    if 'valid' in s:return 'validation'
    if 'test' in s:return 'test'
    raise ValueError(f'unknown cohort label: {s!r}')
def outputs(x):
    mono=len(x[0])==8
    have=None
    for row in x[1:]:
        if row[0]: have=norm(row[0])
        off=3 if mono else 4
        vals=tuple(int(Decimal(r)*1000) for r in row[off:off+5])
        yield have, row[0] if mono else row[1], vals
nmax={'training':390,'validation':166,'test':160}
full={'training':390,'validation':166,'test':160}
main_n={'training':352,'validation':133,'test':152}
supp_n={'training':352,'validation':152,'test':133}
exact_n={'training':352,'validation':152,'test':132}
a={}
for t in (4,5,8,9,10):
    z=defaultdict(list)
    for g,name,q in outputs(w[t]):
        nn={n:list(mat(n,q)) for n in range(2,nmax[g]+1)}
        nn={k:v for k,v in nn.items() if v}
        z[g].append((name,q,nn))
    a[str(t)]={}
    for g,ll in z.items():
        inter=set.intersection(*(set(nn) for _,_,nn in ll))
        zc={}
        for name, q, nn in ll:
            if t in (5,10):
                zc[name]={'printed_metrics_thousandths':q,'jointly_compatible_n_and_matrices_TP_FN_TN_FP':nn}
        ns_hypotheses={'main_full':full[g]} if t in (4,5) else {'main_text_subgroup':main_n[g],'supp_header_subgroup':supp_n[g],'fingerprint_subgroup':exact_n[g]}
        a[str(t)][g]={'count_model_rows':len(ll),'n_jointly_compatible_across_all_model_rows':sorted(inter),
           'n_match_counts_at_relevant_denominators':{k:{'n':n,'rows_matching':sum(n in nn for _,_,nn in ll)} for k,n in ns_hypotheses.items()}}
        if zc:a[str(t)][g]['details']=zc
        if t in (8,9):
           aa=[]
           for n in inter|{exact_n[g]}:
              q={m[0]+m[1] for _,_,nn in ll for m in nn.get(n,[])}
              if q:aa.append((n,sorted(q)))
           a[str(t)][g]['case_counts_implied_if_the_expected_denominator_is_used']=dict(aa)
bb=w[1]
cols=bb[0][1:3]+bb[0][4:5]
colsum={}
now=None
for line in bb[1:]:
    h=[line[i] for i in (1,2,4)]
    if not any(h):
       now=line[0]; continue
    if now is None:continue
    vals=[int(m[1]) if (m:=re.match(r'^(\d+)\s*\(',v)) else None for v in h]
    if all(v is not None for v in vals):
       colsum.setdefault(now,[0,0,0])
       colsum[now]=[a+b for a,b in zip(colsum[now],vals)]
ii=w[2]
same=[row[0] for row in ii[1:] if row[1]==row[2]]
def sha(f):
    with f.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
out={'article_pdf_sha256':sha(article),'supplement_docx_sha256':sha(f),
     'reported_subgroup_text_390_166_160_article_full_counts':full,
     'reported_subgroup_text':main_n,'formal_S1_headers':cols,'S1_totals_from_reported_category_counts':colsum,
     'S2_identical_imaging_parameter_rows_RADCURE_OPC':same,'S2_n_compared_parameters':len(ii)-1,
     'suppl_metrics_arithmetic':a,
     'intervals':'Conservatively includes both half-bin edges; assumes each row lists point metrics from one common integer 2x2 table, not independently averaged metrics.'}
print(json.dumps(out,indent=2,sort_keys=True))
