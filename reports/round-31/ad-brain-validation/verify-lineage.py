#!/usr/bin/env python3
"""Audit Duan et al. Figure 6's validation units using official GEO headers."""
import csv, gzip, hashlib, io, json, re
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from urllib.request import Request, urlopen

GEO = 'https://ftp.ncbi.nlm.nih.gov/geo/series/'
SERIES = ('GSE1297','GSE28146','GSE36980','GSE11882','GSE48350')
SHA = '3c4af3073ff1840fca1d4ecd5738a3755f003b7d'
REPO = 'https://raw.githubusercontent.com/Duankefei/AD-WGCNA/'+SHA+'/README.md'
QUICK = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28146&targ=self&form=text&view=quick'
ROC = {'GSE1297':(22,9,'0.9192'),'GSE28146':(22,8,'0.8523'),'GSE36980':(8,10,'0.9375')}
AIMS = ('Control','Incipient','Moderate','Severe')

def req(url):
    return urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=19)

def read(s):
    B=bytearray()
    url=f'{GEO}{s[:-3]}nnn/{s}/matrix/{s}_series_matrix.txt.gz'
    with req(url) as f, gzip.GzipFile(fileobj=f) as g:
        for line in g:
            if line.startswith(b'!series_matrix_table_begin'): break
            B+=line
    H=defaultdict(list)
    for r in csv.reader(io.StringIO(B.decode()),delimiter='\t'):
        if r and r[0].startswith(('!Sample_','!Series_')): H[r[0]].append(r[1:])
    rows=[]
    keys=('!Sample_title','!Sample_geo_accession','!Sample_platform_id','!Sample_source_name_ch1')
    for i,(title,gsm,platform,tissue) in enumerate(zip(*(H[k][0] for k in keys))):
        d={}
        for v in H['!Sample_characteristics_ch1']:
            if ':' in v[i]:
                k,x=v[i].split(':',1)
                d[k.strip().casefold()]=x.strip()
        rows.append(dict(title=title,gsm=gsm,platform=platform,tissue=tissue,chars=d))
    return s, (bytes(B),H,rows)

def donor(rows):
    D={}
    for r in rows:
        phase,code=r['title'].split()
        assert phase in AIMS and code.isdigit() and code not in D
        D[code]=phase
    return D

def four_dp_options(n,p):
    # AUC is a rank statistic with half-credit on tied case/control comparisons.
    res=[]
    for u2 in range(n*2+1):
        a=Fraction(u2,2*n)
        if abs(a-Fraction(p))<=Fraction(1,20000):
            res.append(dict(half_credit_rank_numerator=u2,auc=str(a)))
    return res

def main():
    with ThreadPoolExecutor(max_workers=len(SERIES)) as ex:
        records=dict(ex.map(read,SERIES))
    train, val = (records[s][2] for s in SERIES[:2])
    D, E = donor(train), donor(val)
    matched = set(D)&set(E)
    assert all(str(r['chars']['ref #']).split()[0]==r['title'].split()[1] for r in train)
    assert all(D[k]==E[k] for k in matched)
    gsm = lambda s: {x['gsm'] for x in records[s][2]}
    def hdr(s,b,h,r):
        return dict(matrix_header_sha256=hashlib.sha256(b).hexdigest(),
                    array_count=len(r),platforms=sorted({x['platform'] for x in r}),
                    reference_pubmed=h['!Series_pubmed_id'][0],
                    tissue_source_histogram=dict(Counter(x['tissue'] for x in r)) if s=='GSE36980' else None)
    proof={
       'source_headers':{s:hdr(s,*v) for s,v in records.items()},
       'gse1297_and_gse28146':dict(train_donors=len(D),validation_donors=len(E),
           shared_geo_sample_accessions=len(gsm('GSE1297')&gsm('GSE28146')),
           same_donors_same_diagnosis=len(matched),
           shared_by_diagnosis=dict(Counter(D[k] for k in matched)),
           train_only_by_diagnosis=dict(Counter(D[k] for k in D.keys()-matched)),
           validation_only_by_diagnosis=dict(Counter(E[k] for k in E.keys()-matched)),
           train_reference_number_matches_title=True),
       'positive_control_inherited_gsms_in_GSE48350_from_GSE11882':len(gsm('GSE48350')&gsm('GSE11882')),
       'figure6_labels_read_from_published_figure_caption':{
          k:dict(cases=n,controls=m,rank_pairs=n*m,published_AUC=p,rounded_concordance_candidates=four_dp_options(n*m,p))
          for k,(n,m,p) in ROC.items()}}
    # Han et al. 2026 section 2.5 reports all 123 hippocampal profiles.
    # Only the known cross-series pairs are removed: this computes an upper bound.
    hippocampal=[x for x in records['GSE48350'][2]
                  if x['chars'].get('brain region','').casefold()=='hippocampus']
    ad=sum(x['tissue'].casefold().endswith('_ad') for x in hippocampal)
    a4319=dict(AD=ad,control=len(hippocampal)-ad)
    all123=dict(AD=sum(v!='Control' for v in D.values())+sum(v!='Control' for v in E.values())+ad,
                control=sum(v=='Control' for v in D.values())+sum(v=='Control' for v in E.values())+a4319['control'])
    assert len(hippocampal)==62 and all123==dict(AD=63,control=60)
    removed=dict(AD=sum(D[k]!='Control' for k in matched),control=sum(D[k]=='Control' for k in matched))
    proof['Han_2026_hippocampal_10fold_upper_bound'] = dict(
        input_arrays=all123,GSE48350_hippocampal_arrays=a4319,known_cross_series_extra_records=removed,
        maximal_unique_donor_count=sum(all123.values())-len(matched),
        maximal_unique_donors_by_diagnosis={g:all123[g]-removed[g] for g in all123})
    # Public geoseries summary and pinned explanatory code are independent corroboration.
    for label,url,expect in [
          ('original_GEO_series_summary',QUICK,b'same subjects assessed in our prior study'),
          ('authors_pinned_readme',REPO,b'AUC<-0.9192')]:
        for attempt in range(2):
            try:
                with req(url) as f: b=f.read()
                assert expect in b
                proof[label]=dict(sha256=hashlib.sha256(b).hexdigest(),bytes=len(b),anchor_found=True)
                if url==REPO:
                    ll=b.decode().splitlines()
                    proof[label].update(
                        training_input_line=next(i for i,x in enumerate(ll,1) if '1297input.txt' in x),
                        manual_AUC_line=next(i for i,x in enumerate(ll,1) if 'AUC<-0.9192' in x),
                        other_roc_calculation_input_references=sum('28146input' in x or '36980input' in x for x in ll))
                break
            except (OSError,TimeoutError) as exc:
                if attempt==1: proof[label]=dict(fetch_error=type(exc).__name__)
    print(json.dumps(proof,indent=2,ensure_ascii=False,sort_keys=True))

if __name__=='__main__':
    main()
