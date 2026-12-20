#!/usr/bin/env python3
"""公开的 PKUPH 模型出版链复验。仅用 Python 3 标准库和固定刊印汇总。"""
from fractions import Fraction
from math import exp, sqrt
from statistics import NormalDist
import json

CN=('92.5','81.8','90.2','85.7')
WJS=('94.5','70.0','87.8','84.8')
CQ=('69.51','73.55')
FULL_FIELDS=('sensitivity','specificity','positive_predictive_value','negative_predictive_value')

def frac_matches(value, printed):
    p=Fraction(printed)
    h=Fraction(1, 2*10**len(printed.partition('.')[2]))
    return p-h <= value < p+h

def rates(tp,fp,fn,tn):
    if tp+fn==0 or tn+fp==0 or tp+fp==0 or tn+fn==0:
        return None
    return (Fraction(100*tp,tp+fn), Fraction(100*tn,tn+fp),
            Fraction(100*tp,tp+fp), Fraction(100*tn,tn+fn))

def r(x):
    return round(float(x),10)

def row(tp,fp,fn,tn,places):
    raw=rates(tp,fp,fn,tn)
    return {'n':tp+fp+fn+tn,'n_positive':tp+fn,'n_negative':fp+tn,
            'TP_FP_FN_TN':[tp,fp,fn,tn],
            'percent':{k:r(x) for k,x in zip(FULL_FIELDS,raw)},
            'formatted':[f'{float(x):.{places}f}' for x in raw]}

def joint_search(max_n, printed):
    n_places=len(printed[0].partition('.')[2])
    sens={p:[i for i in range(p+1) if frac_matches(Fraction(100*i,p),printed[0])]
          for p in range(1,max_n)}
    spec={q:[i for i in range(q+1) if frac_matches(Fraction(100*i,q),printed[1])]
          for q in range(1,max_n)}
    found=[]
    for p in range(1,max_n):
        for q in range(1,max_n-p+1):
            for tp in sens[p]:
                for tn in spec[q]:
                    raw=rates(tp,q-tn,p-tp,tn)
                    if raw is not None and all(frac_matches(z,y) for z,y in zip(raw,printed)):
                        found.append(row(tp,q-tn,p-tp,tn,n_places))
    return sorted(found,key=lambda x:(x['n'],x['TP_FP_FN_TN']))

def cohort():
    cn=joint_search(67,CN); wjs=joint_search(145,WJS)
    assert [(x['n'],x['TP_FP_FN_TN']) for x in cn]==[(62,[37,4,3,18])]
    assert [(x['n'],x['TP_FP_FN_TN']) for x in wjs]==[(131,[86,12,5,28])]
    assert cn[0]['formatted']==list(CN) and wjs[0]['formatted']==list(WJS)
    cn_p=[j for j in range(372) if frac_matches(Fraction(100*j,371),'53.1')]
    w_p=[j for j in range(372) if frac_matches(Fraction(100*j,371),'54') and
         frac_matches(Fraction(100*(371-j),371),'46')]
    # CLLC: the same public article object's Clinical Data and Results excerpts.
    cllc_candidate_malignant=[j for j in range(372) if frac_matches(Fraction(100*j,371),'53')]
    cllc_candidate_benign=[j for j in range(372) if frac_matches(Fraction(100*j,371),'46')]
    path_pos,path_neg=229,142
    assert path_pos+path_neg==405-9-25==371
    assert path_pos not in cllc_candidate_malignant and path_neg not in cllc_candidate_benign
    assert cn_p==[197]
    matching_coeffs={}
    raw={'age':[.070,'1.073'],'diameter':[.676,'1.966'],'spiculation':[.736,'2.088'],
         'family_tumour_history':[1.267,'3.550'],'calcification':[-1.615,'.199'],'clear_border':[-1.408,'.245']}
    for name,(v,target) in raw.items():
        o=exp(v)
        match=frac_matches(Fraction(str(o)),target)
        assert match,(name,o,target)
        matching_coeffs[name]={'beta_Wang_2021':v,'OR_estimated':r(o),'OR_Li_2011':target,'exact_3dp':match}
    auc_l,auc_u=Fraction('.8875'),Fraction('.8885')
    p,n=cn[0]['n_positive'],cn[0]['n_negative']
    support=[j for j in range(2*p*n+1) if auc_l<=Fraction(j,2*p*n)<auc_u]
    return {'same_development_report':[371,197,174],
            'cllc_development_exact_article_fields':{
                'clinical_data_reviewed':405,'removed_incomplete_and_prior_malignancy':[9,25],
                'included':405-9-25,'abstract_printed_rounded_percent_malignant_benign':[53,46],
                'abstract_percent_candidates_malignant':cllc_candidate_malignant,
                'abstract_percent_candidates_benign':cllc_candidate_benign,
                'results_table2_n_malignant_benign':[path_pos,path_neg],
                'results_table2_percent_malignant_benign':[r(Fraction(100*x,371)) for x in (path_pos,path_neg)],
                'delta_positive_from_2011_cn_abstract':path_pos-cn_p[0]},
            'development_date_window_2011_cn_en_2012':['2000-01','2009-09'],
            '2011_cn_cllc_validation_window':['2009-10','2010-03'],
            '2012_wjs_validation_window':['2009-10','2011-05'],
            '2011_cn_and_cllc_n_reported':62,'2021_wang_n_described_for_2011_auc':67,
            '2011_four_rates_printed':CN,'solution_max_total_67':cn,
            '2011_CN_auc_rounding_grid_possible_twice_concordance_over_1760':support,
            'wjs_public_abstract_group_B_n':145,'wjs_four_rates_printed':WJS,
            'wjs_solution_max_total_145':wjs,'difference_from_wjs_n_under_single_table':145-wjs[0]['n'],
            '2011_cn_original_training_malignant_candidates_rounding_53_1':cn_p,
            '2012_en_training_malignant_candidates_rounding_54_and_46':w_p,
            'six_coefficients_2021_wang_back_to_CN_2011':matching_coeffs}

def ci(c):
    # 2011 中刊 ± 的记载，作为 SE 条件复算；此处未假定作者采用 DeLong。
    a=.888; s=.054; nd=NormalDist()
    def normal_interval(center,se,c):
        z=nd.inv_cdf((1+c)/2)
        return [r(center-z*se),r(center+z*se)]
    l50=normal_interval(a,s,.50)
    l95=normal_interval(a,s,.95)
    marked=(.78,.99)
    n1=c['solution_max_total_67'][0]['n_positive']
    n0=c['solution_max_total_67'][0]['n_negative']
    # 任一 DeLong placement 值 z∈[0,1]，均值为 AUC，z²≤z。
    # 同一ROC、两类普通经验DeLong、正态Wald，容许并列和小数舍入。
    aa=.885
    vmax=aa*(1-aa)*(1/(n1-1)+1/(n0-1))
    se_max=sqrt(vmax)
    h=nd.inv_cdf(.75)*se_max
    lmin=(marked[1]-.005)-(marked[0]+.005)
    assert 2*h<lmin
    assert [f'{x:.2f}' for x in l95]==['0.78','0.99']
    return {'CLLC_publication_abstract_ci':{'coverage_pct':50,'display_auc':.89,'interval':marked},
            'CN_if_printed_spread_is_normal_standard_error':{'center':a,'spread':s,'normal_50':l50,'normal_95':l95,
               'corresponding_50_as_printed':[f'{x:.2f}' for x in l50],'corresponding_95_as_printed':[f'{x:.2f}' for x in l95]},
            'conditional_DeLong_bound':{'n_pos_neg':[n1,n0],'low_auc_compatible_with_rounding':aa,
               'max_variance':r(vmax),'max_standard_error':r(se_max),'max_normal_50_width':r(2*h),
               'printed_interval_minimum_width_with_rounding':r(lmin)}}

def transfer(c):
    p,n=82,397
    tp=[j for j in range(p+1) if frac_matches(Fraction(100*j,p),CQ[0])]
    tn=[j for j in range(n+1) if frac_matches(Fraction(100*j,n),CQ[1])]
    assert tp==[57] and tn==[292]
    result=row(tp[0],n-tn[0],p-tp[0],tn[0],2)
    fmt=('0.754',*result['formatted'][:2])
    cq_exact=('0.754','69.51','73.55')
    frontiers_prose=('0.754','69.51','73.55')
    frontiers_t1=('0.888','92.5','81.8')
    orig=('0.888',*c['solution_max_total_67'][0]['formatted'][:2])
    assert fmt==cq_exact==frontiers_prose and frontiers_t1==orig
    def hits(a,b):return sum(x==y for x,y in zip(a,b))
    return {'field_order':['AUC','sensitivity_pct','specificity_pct'],
            'cq_external_validation':{'window':['2018-06','2019-06'],'model_result':cq_exact,'integer_check':result,
                 'AUC_95_CI':[.697,.812],'denominator_positive_negative':[82,397],
                 'positive_reference_r4_in_this_repository':True},
            'frontiers_tab1_n_reported':62,'frontiers_tab1_combined_study_dates':['2000-01','2010-05'],
            'frontiers_ref_18_publication_text':'(!!! INVALID CITATION!!! (18))',
            'prose_matches_cq_fields':hits(frontiers_prose,cq_exact),'prose_matches_2011_fields':hits(frontiers_prose,orig),
            'table_matches_2011_fields':hits(frontiers_t1,orig),'table_matches_cq_fields':hits(frontiers_t1,cq_exact),
            'pkuph_chongqing_minus_2011_printed_values':[r(Fraction(a)-Fraction(b)) for a,b in zip(cq_exact,orig)]}

def main():
    c=cohort()
    print(json.dumps({'publication_windows_and_denominators':c,'confidence_interval_comparison':ci(c),
                      'downstream_fingerprint':transfer(c)},ensure_ascii=False,indent=2,sort_keys=True))

if __name__=='__main__': main()
