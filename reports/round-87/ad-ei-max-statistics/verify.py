#!/usr/bin/env python3
"""Public-file statistical audit of 10.1186/s40035-026-00603-y.

Python >=3.10; numpy, scipy, openpyxl.
python verify.py [--source-dir DIRECTORY] > rerun.json
Reads only versioned publication documents and aggregate tables. It does not
download, link, or emit any clinical donor data or genomic sequences.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
from io import BytesIO, StringIO
from itertools import combinations
import json
from math import atanh, comb, exp, sqrt
from pathlib import Path
import re
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

import numpy as np
from openpyxl import load_workbook
from scipy.stats import f as fdist, t as tdist


ARCH='https://pmc-oa-opendata.s3.amazonaws.com/'
CURRENT='PMC13853813.1/'
PRE='PMC12632611.1/'
FILES={
 'formal':('PMC13853813.1.xml',CURRENT,'0efe5b3cea0580c64749274cd7c69c0081e83398e069d2a0c9850d7603d0441e'),
 'preprint':('PMC12632611.1.xml',PRE,'e183bf818405a7befaa04db13371385b1040188041ef45030543ea83d41482b3'),
}
TABS={
 3:('csv','bbba906ed7150f24d01c65fc2ef1ecbb07d9e76dba097729e1f83405221989c1'),
 4:('xlsx','1b99c64f74c17490328d9c8338c251d93c398269f055782697174626caa93775'),
 5:('xlsx','df4cc1db91440d395a72dfa3b380620eb3c485bdeaaf29f9c1ffd414aa521d98'),
 6:('xlsx','4f927c0c67d481ed7387cb2f5e1baf41be6e70fd264b3a022d5658d5fbcb64bb'),
}
for t,(ext,sha) in TABS.items():
    FILES[f'S{t}']=(f'40035_2026_603_MOESM{t-1}_ESM.{ext}',CURRENT,sha)
    FILES[f'pre_S{t}']=(f'media-{t-1}.{ext}',PRE,sha)

D1={
    'CERAD':3,'Braak':2,'Lewy bodies':3,'TDP-43':3,'Hipp. sclerosis':1,
    'Arteriolosclerosis':3,'Amyloid Angiopathy':3,'Atherosclerosis':3,
    'Infarcts':1,'sex':1,'age':1,'education':14,'MRI protocol':1,
}


def fetch(pair,directory):
    key,(name,folder,sha)=pair
    if directory is not None:
        d=(directory/name).read_bytes()
    else:
        for j in range(3):
            try:
                with urlopen(Request(ARCH+folder+name,headers={'User-Agent':'Mozilla/5.0'}),timeout=14) as t:
                    d=t.read()
                break
            except OSError:
                if j==2:
                    raise
    assert sha256(d).hexdigest()==sha,name
    return key,d


def table(raw,sheet='Sheet1'):
    w=load_workbook(BytesIO(raw),read_only=True,data_only=True)
    return list(w[sheet].values)


def parse_grouped(raw,expected):
    data=defaultdict(list)
    rows=table(raw)
    assert rows[0]==expected
    for i,row in enumerate(rows[1:],2):
        assert all(x is not None for x in row)
        data[row[1]].append((i,row[0],*map(float,row[2:])))
    for r in data.values():
        assert len(r)==104 and len({x[1] for x in r})==104
    return data


def ordinary_adjusted(p):
    p=np.sort(np.array(p))
    k=len(p)
    adj_bon=np.minimum(k*p,1)
    adj_hol=np.maximum.accumulate(np.minimum(p*np.arange(k,0,-1),1))
    adj_bh=np.minimum.accumulate((np.minimum(p*k/np.arange(1,k+1),1))[::-1])[::-1]
    return {'min_nominal_p':float(p.min()),'raw_p_lt_0p05':int(sum(p<.05)),
            'bonferroni_lt_0p05':int(sum(adj_bon<.05)),
            'holm_lt_0p05':int(sum(adj_hol<.05)),
            'BH_lt_0p05':int(sum(adj_bh<.05)),
            'minimum_holm':float(adj_hol.min()),'minimum_BH':float(adj_bh.min())}


def pairs(ordered):
    """Input: (row, location, observed statistic, published adjusted p)."""
    w=list(ordered)
    reversals=[]
    for a,b in combinations(w,2):
        if abs(a[2]-b[2])<=1e-12 or abs(a[3]-b[3])<=1e-12:
            continue
        s,t=(a,b) if a[2]>b[2] else (b,a)
        if s[3]>t[3]+1e-12:
            reversals.append((s[3]-t[3],s[2]-t[2],s,t))
    examples=sorted(reversals,reverse=True)[:2]
    by_t_gap=sorted(reversals,key=lambda x:(x[1],x[0]),reverse=True)[:1]
    return {'rows':len(w),'all_unordered_pairs':comb(len(w),2),'n_reversed':len(reversals),
            'reverse_pairs_crossing_alpha_0p05':sum(t[3]<.05<=s[3] for _,_,s,t in reversals),
            'reverse_pairs_crossing_alpha_0p025':sum(t[3]<.025<=s[3] for _,_,s,t in reversals),
            'reverse_pairs_crossing_alpha_0p01':sum(t[3]<.01<=s[3] for _,_,s,t in reversals),
            'largest_p_gap_examples':examples,'largest_stat_gap_example':by_t_gap}


def s4(raw):
    c=parse_grouped(raw,('Region','Variable','R','P_uncorrected','P_FWER'))
    out={}
    for v,rr in c.items():
        vals=[(i,r,abs(atanh(x)),p) for i,r,x,p0,p in rr]
        signed=[(i,r,atanh(x),p) for i,r,x,p0,p in rr]
        q=pairs(vals)
        q['inverse_pairs_if_signed_right_tail']=pairs(signed)['n_reversed']
        q['original_nominal_P_sensitivity']=ordinary_adjusted([p0 for i,r,x,p0,p in rr])
        q['P_FWER_lt_0p05']=sum(p<.05 for i,r,x,p0,p in rr)
        q['all_correlations_negative']=all(x<0 for i,r,x,p0,p in rr)
        q['printed_FWER_grid_1_over_1000_count']=sum(abs(p*1000-round(p*1000))<1e-8 for i,r,x,p0,p in rr)
        q['nominal_t_df150_reproduced_1e_minus_10']=sum(
            bool(abs(2*tdist.sf(abs(x)*sqrt(150/(1-x*x)),150)-p0)<1e-10) for i,r,x,p0,p in rr)
        q['nominal_vs_FWER_abs_delta_le_0p05']=sum(abs(p-p0)<=.05 for i,r,x,p0,p in rr)
        annotated={}
        for _,_,a,b in q['largest_p_gap_examples']:
            for i,r,x,p0,p in rr:
                if i in [a[0],b[0]]:
                    annotated[str(i)]={'region':r,'signed_r':x,'printed_nominal_p':p0,'printed_FWER_p':p}
        q['S4_source_cells_for_examples']=annotated
        q['nominal_non_sig_but_printed_FWER_sig']=[
            [i,r,x,p0,p] for i,r,x,p0,p in rr if p0>=.05 and p<.05]
        assert q['nominal_t_df150_reproduced_1e_minus_10']==104 and q['all_correlations_negative']
        assert q['n_reversed']>0
        out[v]=q
    return out


def s5(raw):
    a=parse_grouped(raw,('Region','Variable','F_stat','Eta_squared','P_uncorrected','P_FWER'))
    assert set(a)==set(D1)
    out={}
    for v,rr in a.items():
        d1=D1[v]
        q=pairs((i,r,x,p) for i,r,x,e,p0,p in rr)
        q['dfs_from_p_F_and_eta_squared']=[d1,116]
        fye=sum(bool(abs(fdist.sf(x,d1,116)-p0)<1e-10 and abs(x*d1/(x*d1+116)-e)<1e-10)
                for i,r,x,e,p0,p in rr)
        q['F_tail_and_partial_eta_sq_both_1e_minus_10']=fye
        q['original_nominal_P_sensitivity']=ordinary_adjusted([p0 for i,r,x,e,p0,p in rr])
        q['P_FWER_lt_0p05']=sum(p<.05 for i,r,x,e,p0,p in rr)
        q['printed_FWER_grid_1_over_1000_count']=sum(abs(p*1000-round(p*1000))<1e-8 for i,r,x,e,p0,p in rr)
        assert fye==104 and q['n_reversed']>0
        out[v]=q
    return out


def s3_control(raw):
    rr=list(csv.reader(StringIO(raw.decode('utf-8-sig'))))
    assert rr[0]==['Score','SelectedRegions','Coefficients','FWER_pvals']
    out={}
    for k,r,b,p in rr[1:]:
        if b=='N/A':
            assert p=='N/A'
            out[k]={'rows':0,'n_reversed':0,'tests_compared':0,'P_FWER_lt_0p05':0}
            continue
        g=r.split(', ')
        y=list(map(float,b.split(', ')))
        z=list(map(float,p.split(', ')))
        assert len(g)==len(y)==len(z)
        inv=pairs((i,a,abs(c),d) for i,(a,c,d) in enumerate(zip(g,y,z),start=1))
        out[k]={'rows':len(g),'n_reversed':inv['n_reversed'],
                'tests_compared':inv['all_unordered_pairs'],'P_FWER_lt_0p05':sum(x<.05 for x in z)}
    assert all(v['n_reversed']==0 for v in out.values())
    return out


def s6_control(raw):
    a=table(raw,'Selected')
    out={}
    for k,name in enumerate(('Transcriptomics','Proteomics')):
        b=table(raw,'Feature_Counts_'+name)[1:]
        feat={j:int(q) for j,q in b}
        lim=float(np.percentile(list(feat.values()),75))
        selected={r[k] for r in a[1:] if r[k] is not None}
        assert selected=={j for j,c in feat.items() if c>lim}
        out[name]={'candidate_features_in_count_table':len(feat),'P75':lim,
                    'strictly_greater_count':len(selected),'greater_or_equal_count':sum(v>=lim for v in feat.values())}
    return out


def quote_controls(article):
    e=ET.fromstring(article)
    p=[' '.join(''.join(x.itertext()).split()) for x in e.findall('.//body//p')]
    def has(s):
        assert any(s in x for x in p),s
        return True
    return {
         'S4_declares_common_Maximum_Fisher_z_over_regions':has('maximum Fisher z-transformed correlation was stored'),
         'S5_declares_maximum_permuted_F_statistics':has('maximum permuted F-statistics exceeding the observed F-statistic'),
         'declares_1000_iterations':has('1000 permutations'),
         'ROSMAP_explicitly_excludes_38':has('38 were included in the main cohort'),
         'ROSMAP_validation_counts_294_AD_230_NCI':has('294 AD and 230 NCI independent subjects'),
         'MSBB_validation_n_184':has('184 subjects with both data types'),
         'models_compared_and_selected_by_accuracy_in_validation_section':has('classification accuracy was used as the primary criterion for model selection'),
         'different_SVM_models_by_dataset':has('a linear SVM was selected as the best-performing model in the MSBB-PHG dataset'),
    }


def reference_control():
    stats=[(1,'hypothetical_A',1),(2,'hypothetical_B',2),(3,'hypothetical_C',3)]
    null_max=[0,1,1.5,2,3,3.2]
    fixed=[(i,r,x,sum(z>=x for z in null_max)/len(null_max)) for i,r,x in stats]
    separate_nulls=[[0]*9+[2],[0]*4+[4]*6,[0]*10]
    arbitrary=[(i,r,x,sum(z>=x for z in zz)/len(zz))
               for (i,r,x),zz in zip(stats,separate_nulls)]
    assert pairs(fixed)['n_reversed']==0 and pairs(arbitrary)['n_reversed']==1
    return {'one_common_synthetic_null':pairs(fixed)['n_reversed'],
            'synthetic_per_ROI_pvalues_required_by_no_common_null':pairs(arbitrary)['n_reversed']}


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--source-dir',type=Path)
    arg=a.parse_args()
    with ThreadPoolExecutor(max_workers=8) as ex:
        sources=dict(ex.map(lambda x:fetch(x,arg.source_dir),FILES.items()))
    identical={f'S{v}':sources[f'S{v}']==sources[f'pre_S{v}'] for v in TABS}
    assert all(identical.values())
    ctrl=quote_controls(sources['formal'])
    pre=ET.fromstring(sources['preprint'])
    assert any('1,000 permutations' in ''.join(n.itertext()) and 'max-T' in ''.join(n.itertext())
               for n in pre.findall('.//body//p'))
    s4a,s5a=s4(sources['S4']),s5(sources['S5'])
    table_n=sum(v['rows'] for v in s5a.values())
    m=sum(v['all_unordered_pairs'] for v in s5a.values())
    gap=max(v['largest_p_gap_examples'][0][0] for v in s5a.values())
    # Rounding removes at most .001 from the observed difference. Under the
    # identical target-null distribution, the tail probability is monotone
    # even when 1,000 draws are regenerated separately. Hoeffding + union bound.
    d=round(gap-.001,3); B=1000
    output={
        'DOI':'10.1186/s40035-026-00603-y',
        'preprint_DOI':'10.1101/2025.10.08.681211',
        'same_bytes_across_public_versions':identical,
        'main_methods_and_validation_locator_checks':ctrl,
        'S4_partial_correlations':s4a,
        'S5_anova':s5a,
        'S5_numerical_controls':{'same_denominator_df_all_rows':116,'rows':table_n,
                                  'sum_numerator_df_per_design':sum(D1.values()),
                                  'residual_plus_independent_columns_plus_intercept':116+sum(D1.values())+1},
        'S5_conditional_alternative_same_target_maxima_fresh_draws_bound':{
             'largest_observed_opposite_order_absolute_p_gap':round(gap,3),
             'worst_case_gap_after_three_decimal_display_uncertainty':d,
             'replicates_per_ROI':B,'whole_sheet_compared_pairs':m,
             'independent_ROI_batches_union_p_bound':m*exp(-B*d*d),
             'possibly_dependent_between_ROI_batches_each_internal_iid_union_p_bound':2*m*exp(-B*d*d/2)},
        'S3_selected_only_cognition_positive_control':s3_control(sources['S3']),
        'S6_count_quantile_positive_control':s6_control(sources['S6']),
        'synthetic_statistical_control':reference_control(),
    }
    assert sum(v['n_reversed'] for v in s4a.values())==280
    assert sum(v['n_reversed'] for v in s5a.values())==2475
    print(json.dumps(output,sort_keys=True,indent=2,ensure_ascii=False,allow_nan=False))


if __name__=='__main__':
    main()
