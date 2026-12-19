#!/usr/bin/env python3
"""S3 baseline t / chi-square/P audit; uses only rounded public counts and summaries."""
from argparse import ArgumentParser
from pathlib import Path
from math import sqrt
from json import dumps
from lxml import etree as ET
from scipy.stats import t as student, norm, chi2, chi2_contingency
from verify import fetch, doc_collect, jats_table, numbers, single, plain

def welch(n,a,b,sa,sb):
    na,nb=n
    x,y=sa**2/na,sb**2/nb
    dof=(x+y)**2/(x*x/(na-1)+y*y/(nb-1))
    t=(a-b)/sqrt(x+y)
    return t,dof,2*student.sf(abs(t),dof)

def q(v):
    return float(f'{v:.10g}')

def one_t(r, n, ab, observed, pos_stat, pos_p):
    a,sa,b,sb=ab
    t,dof,p=welch(n,a,b,sa,sb)
    rounded_variants=[welch(n,a+aa, b+bb, sa+xa, sb+xb)[0]
              for aa in (-.005,.005) for bb in (-.005,.005)
              for xa in (-.005,.005) for xb in (-.005,.005)]
    t0=single(r[pos_stat]); p0=plain(r[pos_p]);absmin=max(0,abs(t0)-.005);absmax=abs(t0)+.005
    any_p=(2*norm.sf(absmax),2*student.sf(absmin,1))
    valid=p0.startswith('<') and any_p[0]<single(p0) or (not p0.startswith('<') and
          any_p[0]<=single(p0)+.0005 and any_p[1]>=single(p0)-.0005)
    return {'variable':r[0],'available_n_in_printed_order':n,'printed_m_and_sd_by_group':[[a,sa],[b,sb]],
            'observed_from':observed,'printed_t':t0,'printed_p':p0,'welch_t':q(t),'welch_df':q(dof),
            'welch_two_sided_p':q(p),'t_bounds_from_rounding':[q(min(rounded_variants)),q(max(rounded_variants))],
            'printed_t_compatible_with_rounded_inputs':min(rounded_variants)<=t0+.005 and max(rounded_variants)>=t0-.005,
            'min_max_p_as_printed_t_over_any_df_ge1':[q(z) for z in any_p],
            'printed_p_compatible_with_any_df_ge1':bool(valid)}

def audit(source_dir):
    _,raw=fetch('supplement',source_dir)
    _,article=fetch('article',source_dir)
    s3=doc_collect(raw)[1][3]
    t_rows=[]; incompatible_chi=[]; observed_binary=[]
    sam=(8690,2962)
    for i,r in enumerate(s3):
        if len(r)!=6 or not all([r[0],r[4],r[5]]) or 'p-value' in r[5]:
            continue
        title=r[0]; pred=plain(r[5]); cost=single(r[4])
        if 'SD' in title:
            m=s3[i+1]
            assert m[0]=='Missing'
            n=[a-int(single(m[j])) for a,j in zip(sam,(2,3))]
            t_rows.append(one_t(r,n,numbers(r[2])+numbers(r[3]),'S3 denominators minus the next Missing row',4,5))
            continue
        if pred.startswith('<') and chi2.sf(cost+.005,1)>=single(pred):
            incompatible_chi.append({'variable':title, 'printed_chi2':cost,'printed_p':pred,
                                     'minimum_p_at_df_1_and_upper_rounding':q(chi2.sf(cost+.005,1))})
        if '(yes, %)' not in title:continue
        m=s3[i+1]
        if len(m)!=6 or m[0]!='Missing':continue
        yes=[int(single(r[k])) for k in (2,3)]
        na=[int(single(m[k])) for k in (2,3)]
        no=[n-y-d for n,y,d in zip(sam,yes,na)]
        table=[list(t) for t in zip(yes,no)]
        x=chi2_contingency(table,correction=True)
        p=chi2_contingency(table,correction=False)
        z=chi2_contingency([list(t) for t in zip(yes,no,na)],correction=False)
        observed_binary.append({'variable':title,'yes_no_missing_by_group':[list(t) for t in zip(yes,no,na)],
          'printed_chi2':cost,'printed_p':pred,'complete_yates':[q(x.statistic),q(x.pvalue)],
          'complete_pearson':[q(p.statistic),q(p.pvalue)],
          'missing_as_category_pearson':[q(z.statistic),q(z.pvalue)],
          'printed_chi2_matches_rounded_yates':bool(abs(x.statistic-cost)<.005),
          'printed_chi2_matches_rounded_pearson':bool(abs(p.statistic-cost)<.005),
          'printed_threshold_closes_with_missing_as_category':bool(pred.startswith('<') and z.pvalue<single(pred)),
        })
    tab=jats_table(ET.fromstring(article),1)
    t1=[]
    for r in tab:
        if len(r)==9 and 'mean (SD)' in r[0] and r[3].startswith('t'):
            t1.append(one_t(r,[2670,292],numbers(r[1])+numbers(r[2]),'main Table 1 printed disease-group N',3,4))
    return {'s3_continuous':t_rows,'s3_impossible_chi2_p_pairs':incompatible_chi,
            'number_of_s3_continuous_rows':len(t_rows),
            's3_continuous_t_rounding_compatible_count':sum(r['printed_t_compatible_with_rounded_inputs'] for r in t_rows),
            'number_of_s3_incompatible_t_pairs':sum(not r['printed_p_compatible_with_any_df_ge1'] for r in t_rows),
            'number_of_s3_incompatible_chi2_pairs':len(incompatible_chi),
            's3_observed_binary_with_missing':observed_binary,
            'n_binary_complete_case_rounded_yates_matches':sum(r['printed_chi2_matches_rounded_yates'] for r in observed_binary),
            'n_binary_complete_case_rounded_pearson_matches':sum(r['printed_chi2_matches_rounded_pearson'] for r in observed_binary),
            'n_binary_complete_case_yates_p_below_0.001':sum(r['complete_yates'][1]<.001 for r in observed_binary),
            'number_of_s3_binary_matches_upperbound_with_missing_against_censored_print':sum(r['printed_threshold_closes_with_missing_as_category'] for r in observed_binary),
            't1_hmacs_continuous':t1}

if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--source-dir',type=Path)
    print(dumps(audit(parser.parse_args().source_dir),ensure_ascii=False,sort_keys=True,indent=2))
