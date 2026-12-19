#!/usr/bin/env python3
"""Recompute five prespecified gene ROC values on the submitter's GSE53697 RNA-seq table."""
import csv, gzip, hashlib, io, json
from fractions import Fraction
from statistics import mean
from urllib.request import Request, urlopen

ROOT = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53697/'
DATA = ROOT + 'suppl/GSE53697_RNAseq_AD.txt.gz'
META = ROOT + 'matrix/GSE53697_series_matrix.txt.gz'
GENES = ('CCL2','C3','FCGR2A','MS4A4A','TREM2')

def get(url):
    with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=35) as r:
        return r.read()

def roc(v, n):
    gt=sum(x>y for x in v[n:] for y in v[:n])
    ties=sum(x==y for x in v[n:] for y in v[:n])
    div=n*(len(v)-n)
    a=Fraction(2*gt+ties,2*div)
    lo, hi = map(float,(a,1-a))
    return dict(n_control=n,n_AD=len(v)-n,case_greater_pairs=gt,tied_pairs=ties,
                all_pairs=div,exact_auc_higher_is_AD=str(a),auc_higher_is_AD=lo,
                auc_post_hoc_best_direction=max(lo,hi),mean_AD_minus_control=mean(v[n:])-mean(v[:n]),
                leave_one_out_fixed_direction_range=[
                    min(roc_val(v[:i]+v[i+1:],n-(i<n)) for i in range(len(v))),
                    max(roc_val(v[:i]+v[i+1:],n-(i<n)) for i in range(len(v)))])

def roc_val(v,n):
    return sum((x>y)+.5*(x==y) for x in v[n:] for y in v[:n])/(n*(len(v)-n))

def main():
    src, met = get(DATA), get(META)
    rows=list(csv.reader(io.StringIO(gzip.decompress(met).decode()),delimiter='\t'))
    titles = next(r[1:] for r in rows if r[0:1]==['!Sample_title'])
    disease = next(r[1:] for r in rows if r[0:1]==['!Sample_characteristics_ch1']
                   and all(x.startswith('disease status:') for x in r[1:]))
    assert len(titles)==17 and disease==['disease status: control']*8+["disease status: advanced Alzheimer's Disease"]*9
    raw,rpkm=[],[]
    for t in titles:
        _, cls, i = t.split('_')
        p={'Ctrl':'C','AD':'A'}[cls]+i
        raw.append(p+'_raw');rpkm.append(p+'_rpkm')
    out={};totals=[0.]*17
    all_rows=list(csv.DictReader(io.StringIO(gzip.decompress(src).decode()),delimiter='\t'))
    for r in all_rows:
        for j,n in enumerate(raw): totals[j]+=float(r[n])
    for s in GENES:
        hits=[x for x in all_rows if x['GeneSymbol'].strip().upper()==s]
        assert len(hits)==1,(s,len(hits))
        x=hits[0]
        out[s]={'rpkm':roc([float(x[z]) for z in rpkm],8),
                'cpm_from_raw':roc([float(x[z]) / totals[i]*10**6 for i,z in enumerate(raw)],8),
                'raw_not_library_adjusted':roc([float(x[z]) for z in raw],8)}
    print(json.dumps({'data_sha256':hashlib.sha256(src).hexdigest(),'metadata_sha256':hashlib.sha256(met).hexdigest(),
                      'gene_rows':len(all_rows),'results':out},indent=2,sort_keys=True))

if __name__=='__main__': main()
