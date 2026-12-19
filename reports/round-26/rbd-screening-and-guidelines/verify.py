#!/usr/bin/env python3
"""Recompute the RBD figure/table findings using public aggregate counts."""
from decimal import Decimal
from fractions import Fraction
from math import comb
from pathlib import Path
import json

D=json.loads((Path(__file__).resolve().parent/'inputs.json').read_text())

def pct(n,d):
    return 100*n/d

def iround_pct(n,d,decs=1):
    f=100*10**decs
    return (2*f*n+d)//(2*d)

def target(x,decs=1):
    return int(Decimal(x)*10**decs)

def raw(c):
    a,b,c,d=c  # TP, FN, FP, TN
    return [(a,a+b),(d,c+d),(a,a+c),(d,b+d)]

def val(c):
    return [round(pct(n,d),9) for n,d in raw(c)]

def pmatch(c,ps,decs=1):
    return all(iround_pct(n,d,decs)==target(x,decs) for (n,d),x in zip(raw(c),ps))

def feasible(ps, n, limits=None, fixed=None):
    p1,p2=limits or (n-1,n-1)
    possible_case=[(a,k-a) for k in ([fixed[0]] if fixed else range(1,p1+1)) for a in range(k+1)
          if iround_pct(a,k)==target(ps[0])]
    possible_control=[(k-d,d) for k in ([fixed[1]] if fixed else range(1,p2+1)) for d in range(k+1)
          if iround_pct(d,k)==target(ps[1])]
    ans=[]
    for a,b in possible_case:
        for c,d in possible_control:
            if a+b+c+d<=n and a+c>0 and b+d>0 and pmatch((a,b,c,d),ps):
                ans.append([a,b,c,d])
    return ans

def pair_test(a,b,n):
    # Discordant pairs for each possible intersection, margins only.
    rows=[]
    for i in range(max(0,a+b-n),min(a,b)+1):
        l,r=a-i,b-i
        n_disc=l+r
        p=min(Fraction(1),Fraction(2*sum(comb(n_disc,z) for z in range(min(l,r)+1)),2**n_disc))
        rows.append({'overlap':i,'discordant_a_only':l,'discordant_b_only':r,
            'exact_two_sided_mcnemar':round(float(p),10)})
    return {'all_overlap_settings':rows,
            'p_range':[min(r['exact_two_sided_mcnemar'] for r in rows),
                       max(r['exact_two_sided_mcnemar'] for r in rows)]}

def dom(n,ps,limit):
    return [d for d in range(max(1,n),limit+1) if iround_pct(n,d)==target(ps)]

def run():
    z={}
    c=D['published_chang_2014']
    a,b=c['hk18_19']['fig1'],c['beijing28_29']['fig2']
    hp=c['hk18_19']['table3_pct']
    bp=c['beijing28_29']['table3_pct']
    fixed=[a[0]+a[1],a[2]+a[3]]
    candidates=feasible(hp,224)
    assert candidates==[[102,3,16,79]]
    ca=candidates[0]
    z['chang2014']={
       'hk_fig1_percent':val(a),'beijing_fig2_percent':val(b),
       'hk_from_fig1_vs_table3_delta_pp':[round(float(t)-x,6) for t,x in zip(hp,val(a))],
       'hk_feasible_from_printed_metrics_fixed_118_106':feasible(hp,224,fixed=fixed),
       'hk_feasible_from_printed_metrics_any_N_at_most_224':candidates,
       'hk_feasible_from_printed_metrics_limited_to_fig1_group_sizes':feasible(hp,224,limits=fixed),
       'hk_best_matching_subtable_pct':val(ca),
       'hk_full_fig_minus_arithmetic_subtable':[x-y for x,y in zip(a,ca)],
       'hk_table3_case_control_if_subtable':[ca[0]+ca[1],ca[2]+ca[3]],
       'beijing_feasible_from_printed_metrics_fixed_118_106':feasible(bp,224,fixed=fixed),
       'beijing_versus_hk_full_marginal_delta_pp':[round(v-u,7) for u,v in zip(val(a),val(b))],
       'positive_ref_false_negatives_p_sensitivity_bounds':pair_test(a[1],b[1],fixed[0]),
       'negative_ref_false_positives_p_specificity_bounds':pair_test(a[2],b[2],fixed[1]),
       'severe_osa_false_positives_p_bounds':pair_test(10,2,29),
       'severe_osa_share_of_HK_false_positive_pct':pct(10,a[2]),
       'severe_osa_share_of_HK_all_misclassified_pct':round(pct(10,a[1]+a[2]),9),
       'severe_osa_share_of_HK_OSA_false_positive_pct':round(pct(10,17),9),
       'non_RBD_fig_cat_totals':{k:list(map(sum,v)) for k,v in c['non_RBD_figures_by_diagnosis'].items()},
       'non_RBD_fig_cat_FP_sums':[sum(v[arm][0] for v in c['non_RBD_figures_by_diagnosis'].values())
                                 for arm in range(2)]
    }
    h=D['li2010_hk_table']
    z['li2010_hk_feasible']=feasible(h['pct'],sum(h['n_case_n_control']),fixed=h['n_case_n_control'])
    j=D['zha2016_ruijin_zhang_abst']; n=j['n_case_n_control']
    z['ruijin2016_feasible']={k:feasible(j[k],sum(n),fixed=n) for k in ('rbdsq_pct','rbdq_hk_pct')}
    z['RBD1Q_comparison']={
        'Postuma_original_pct':val(D['postuma2012_RBD1Q_counts']),
        'Ma_psg_validation_pct':val(D['ma2016_RBD1Q_C_counts']),
        'specificity_diff_pp':round(val(D['postuma2012_RBD1Q_counts'])[1]-val(D['ma2016_RBD1Q_C_counts'])[1],9),
        'Ma_community_questionnaire_positive_pct':round(pct(*D['ma2016_community_screen_raw_count']),9)
    }
    d=D['dede2019_iRSWA']
    z['prevalence_followup']={
        'Chiu_confirmed_percent':round(pct(*D['chiu2000_confirmed_RBD']),9),
        'Kang_crude_subclinical_percent':round(pct(*D['kang2013_subclinical_RBD']),9),
        'Dede_crude_event_pct':[round(pct(d[k],d['patients']),9) for k in
                  ('converted_to_iRBD','converted_to_neurodegenerative_disorder')],
        'Dede_matches_truncation_to_1_decimal':[int(1000*d[k]/d['patients'])/10 for k in
                  ('converted_to_iRBD','converted_to_neurodegenerative_disorder')]
    }
    y=D['yuan2025']
    rows=D['yuan2025_printed_male_by_group']
    cells=[a.translate(str.maketrans({'(':' ',')':' ','%':' '})).split() for a in rows]
    sols=[dom(int(v),s,n) for (v,s),n in zip(cells,y['group_total'])]
    z['yuan2025']={
         'possible_male_denoms':sols,
         'table_sum_male':sum(int(row[0]) for row in cells),
         'body_male_pct':round(pct(D['yuan2025_total_male'][0],y['analysed']),9),
         'hypothetical_table_excluded_people_groups':[n-k[0] for n,k in zip(y['group_total'],sols)],
         'hypothetical_overall_males_difference':D['yuan2025_total_male'][0]-sum(int(row[0]) for row in cells),
         'conversion_crude_pct_at_3_5_10_years':[round(pct(k,y['analysed']),9) for k in y['events_at_times']],
         'converted_case_mix_pct':[round(pct(k,y['group_total'][0]),9) for k in D['yuan2025_conversion_by_type']]
    }
    return z

if __name__=='__main__':
    print(json.dumps(run(),ensure_ascii=False,indent=2,sort_keys=True))
