#!/usr/bin/env python3
"""Reproduce only published aggregates, display-precision checks and source metadata."""
import argparse,csv,gzip,hashlib,io,json,math,re
from collections import Counter
from decimal import Decimal
from pathlib import Path
from urllib.request import urlopen
from scipy.stats import t, ttest_ind
import numpy as np

HERE=Path(__file__).resolve().parent
METADATA=json.loads((HERE/'sources.json').read_text())
GROUPS={'LMCC':9,'PMCC':9,'PNMCC':10}
FU='TC06000012.hg.1'
N=sum(GROUPS.values())

def readgeo(local):
    m=METADATA['geo_matrix']
    raw=Path(local).read_bytes() if local else urlopen(m['url'],timeout=40).read()
    sha=hashlib.sha256(raw).hexdigest()
    if sha!=m['sha256']: raise ValueError('Unexpected GEO snapshot sha256 '+sha)
    meta={}
    rows=0
    probes=[]
    with io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(raw))) as f:
        for x in csv.reader(f,delimiter='\t'):
            if not x: continue
            if x[0].startswith('!Sample_'):
                meta.setdefault(x[0],[]).append(x[1:])
            if x[0].startswith('TC'): rows+=1
            if x[0]==FU: probes.append(x[1:])
    assert len(probes)==1
    keys={'tissue type: colorectal cancer liver metastasis':'LMCC',
          'tissue type: primary colorectal cancer liver metastasis':'PMCC',
          'tissue type: primary colorectal cancer without liver metastasis':'PNMCC'}
    groups=[keys[x] for x in meta['!Sample_characteristics_ch1'][0]]
    assert Counter(groups)==GROUPS
    assert len(meta['!Sample_geo_accession'][0])==len(set(meta['!Sample_geo_accession'][0]))==N
    assert set(meta['!Sample_platform_id'][0])=={'GPL17586'}
    organs=Counter((k,o) for k,o in zip(groups,meta['!Sample_source_name_ch1'][0]))
    numeric_suffixes={k:{re.search(r'\d+$',title).group() for g,title in zip(groups,meta['!Sample_title'][0]) if g==k} for k in groups}
    # Not sufficient to recover pair identities; the sample record lacks a pairing key.
    same_titles=len(numeric_suffixes['LMCC']&numeric_suffixes['PMCC'])
    values=np.array(probes[0],dtype=float)
    group_arr={k:values[np.array(groups)==k] for k in GROUPS}
    welch={}
    for a,b in [('LMCC','PNMCC'),('PMCC','PNMCC')]:
        test=ttest_ind(group_arr[a],group_arr[b],equal_var=False)
        welch[a+'-'+b]=dict(delta=float(group_arr[a].mean()-group_arr[b].mean()),welch_two_sided_p=float(test.pvalue))
    return dict(sha256=sha, samples=N, rows=rows, platform='GPL17586', groups=GROUPS,
        organ_counts={'/'.join(k):v for k,v in sorted(organs.items())},
        donors_by_published_design=19, matched_pairs_by_published_design=9,
        matching_numeric_suffixes_positive_identity_check=same_titles,
        foxc1_probe=FU, expression_units='log2 RMA signal',
        group_summary={k:dict(n=len(x),mean=float(np.mean(x)),sample_sd=float(np.std(x,ddof=1))) for k,x in group_arr.items()},
        two_distinct_donor_group_contrasts=welch)

def printed(value):
    x=Decimal(value); h=Decimal('0.5')*Decimal(10)**x.as_tuple().exponent
    return float(x-h),float(x+h)

def pearsonp(r,n):
    ar=abs(r)
    return float(2*t.sf(ar*math.sqrt((n-2)/(1-ar*ar)), n-2))

def p2r(p,n):
    z=t.isf(p/2,n-2)
    return float(z/math.sqrt(z*z+n-2))

def included(cell,n):
    r0,r1=printed(cell['r']); p0,p1=printed(cell['P'])
    lo=0 if r0<=0<=r1 else min(abs(r0),abs(r1))
    hi=max(abs(r0),abs(r1))
    return pearsonp(hi,n)<=p1 and p0<=pearsonp(lo,n)

def subset(cell):
    r0,r1=printed(cell['r']); p0,p1=printed(cell['P'])
    lo=0 if r0<=0<=r1 else min(abs(r0),abs(r1))
    hi=max(abs(r0),abs(r1))
    ns=np.arange(3,5001,dtype=float); dfs=ns-2
    h=2*t.sf(hi*np.sqrt(dfs/(1-hi*hi)),dfs)
    l=2*t.sf(lo*np.sqrt(dfs/(1-lo*lo)),dfs)
    return ns[(h<=p1)&(p0<=l)].astype(int).tolist()

def auditfig():
    cells=list(csv.DictReader((HERE/'figure-2a.tsv').open(),delimiter='\t'))
    assert len(cells)==15
    s={x['module']+':'+x['group']:subset(x) for x in cells}
    result={k:([min(ns),max(ns)] if ns else None) for k,ns in s.items()}
    bug=next(x for x in cells if x['module']=='1' and x['group']=='PMCC')
    good=[x for x in cells if x!=bug]
    assert all(included(x,N) for x in good); assert not included(bug,N)
    common=sorted(set.intersection(*(set(s[x['module']+':'+x['group']]) for x in good)))
    ps=printed(bug['P']); rs=printed(bug['r'])
    possible_r_pts=[-p2r(min(ps),N),-p2r(max(ps),N)]
    other=sorted([x for x in cells if x['module']=='1' and x['group']!='PMCC'],key=lambda x:x['group'])
    def infer_ri(cell):
        interval=sorted(p2r(x,N) for x in printed(cell['P']))
        return sorted(np.sign(float(cell['r']))*x for x in interval)
    w={g:math.sqrt(n*(N-n)) for g,n in GROUPS.items()}
    ri=[infer_ri(c) for c in other]
    derived=[-sum(w[c['group']]*r for c,r in zip(other, v))/w['PMCC'] for v in zip(*ri)]
    rtest=sorted(derived)
    return dict(n=N, compatible_cells=sum(included(x,N) for x in cells), inspected_cells=len(cells),
        allowed_n_search=[3,5000], compatible_n_range_by_cell=result, common_n_of_14=common,
        PMCC_at_printed_r_28=pearsonp(float(bug['r']),N),
        PMCC_P_range_possible_from_rounded_r_at_28=sorted(pearsonp(x,N) for x in rs),
        PMCC_signed_r_range_implied_by_rounded_p_at_28=possible_r_pts,
        PMCC_signed_r_range_from_other_two_p_and_onehot_identity_28=rtest,
        PMCC_p_range_from_other_two_p_and_onehot_identity_28=sorted(pearsonp(x,N) for x in rtest),
        published_abs_t_and_two_sided_p_at_df4=[
            dict(statistic=label,t=tt,p_printed=pp,p_two_sided=2*float(t.sf(tt,4)))
            for label,tt,pp in [('Fig7A',7.047,.002),('Fig7B',3.592,.023),('Fig8A',3.123,.035),('Fig8B',2.936,.043)]
        ],
        figure7A_roles={'plot_high':'NC-siRNA','plot_low':'FOXC1-siRNA','prose_high':'FOXC1-siRNA','prose_low':'negative control',
                        'published_means':[1.04,.41],'absolute_difference':.63})

def main():
    p=argparse.ArgumentParser();p.add_argument('--geo',help='local original GEO matrix gzip'); a=p.parse_args()
    print(json.dumps({'Fig_2A':auditfig(),'GEO':readgeo(a.geo)},indent=2,ensure_ascii=False,sort_keys=True))
if __name__=='__main__':main()
