#!/usr/bin/env python3
"""Reproduce published aggregate checks without fitting a different cohort model."""
import argparse
from decimal import Decimal as D
import json
import math
from pathlib import Path

root=Path(__file__).resolve().parent
a=json.loads((root/'inputs.json').read_text(),parse_float=D)
def dem(hr):
    return {'point':hr[0],'ci':hr[1:],'relative_difference_percent':100*(hr[0]-1),'ci_contains_1':hr[1]<=1<=hr[2]}
def bounds(point,low,high,step):
    h=step/2
    # Most generous possible rounding comparison. Ratios here are positive.
    return {'point_within_ci_as_printed':low<=point<=high,
            'point_within_any_rounding_expanded_ci':low-h<=point+h and point-h<=high+h,
            'minimum_remaining_gap_after_rounding':max(low-h-point-h,point-h-high-h,0)}
def rp(a,b):
    return 100*(a/b-1)
def norm(x):
    if isinstance(x,D): return float(x)
    if isinstance(x,dict): return {k:norm(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [norm(i) for i in x]
    return x

def calc():
    s=a['song2018_national_projection']; pop=s['nbs_unicef_age18plus_2020_million']
    proj={}
    for year,x in s['table6'].items():
        p=x['prevalence_percent']; v=x['affected_million']
        proj[year]={'prevalence_percent':p,'affected_million':v,
                    'implied_model_age45_to_89_population_million':v/p*100,
                    'possible_division_bounds_million_using_nearest_last_digit':[(v-D('0.005'))/(p+D('0.005'))*100,(v+D('0.005'))/(p-D('0.005'))*100]}
    p=proj['2020']['prevalence_percent']; v=proj['2020']['affected_million']
    s0={'input_source_projections':proj,
        'actual_2020_census_18_plus_million_rounded':pop,
        'if_22_78_percent_were_applied_to_2020_all_adults_illustration_million':pop*p/100,
        'if_131_92_million_divided_by_2020_all_adults_illustration_percent':v/pop*100,
        'if_130_million_divided_by_2020_all_adults_illustration_percent':D(s['guide_2023_headline_2020_million'])/pop*100,
        'amount_of_2020_population_from_wrong_age_cut_is_larger_than_implied_source':pop>proj['2020']['possible_division_bounds_million_using_nearest_last_digit'][1],
        'percent_growth_in_model_prevalence_2020_to_2050':rp(proj['2050']['prevalence_percent'],p),
        'percent_growth_in_model_count_2020_to_2050':rp(proj['2050']['affected_million'],v)}
    c=a['cataract_clinical']; t=c['yu_2015_ref7']; g=c['geng_conference']; m=c['ma_2023_ref8']; cnp=c['cnph_2026_ref7']
    checks={}
    for k,q in g.items():
        checks[k]=bounds(*q,D('.01'))
    interval_literal={}
    for k, q in cnp.items():
        if not isinstance(q,list): continue
        point,l,h=q
        interval_literal[k]=dict(published_with_percent_sign_scaled_ci=[l/100,h/100],
              raw_digits_without_unit_ci=[l,h],
              literal_interval_contains_point=l/100<=point<=h/100)
    rr=t['rates_per_1000py']
    v1={'reconstruction_from_taiwan_stated_arms':{'n_total_matched':sum(t['n_matched']),'crude_incidence_rate_ratio':rr[0]/rr[1], 'per_1000py_reduction':rr[1]-rr[0],'source_adjusted_hazard_ratio':dem(t['surgery_to_dementia'])},
        'geng_point_interval_checks':checks,
        'cnph_and_geng_exact_allcause_numerical_match':cnp['cataract_to_all_dementia']==g['cataract_to_all_dementia'],
        'cnph_and_geng_ad_point_same_ci_changed':cnp['cataract_to_AD'][0]==g['cataract_to_AD'][0] and cnp['cataract_to_AD'][1:]!=g['cataract_to_AD'][1:],
        'cnph_literal_percent_bound_check':interval_literal,
        'ma_2023_surgery':{x:dem(m[x]) for x in ('surgery_to_dementia','surgery_to_AD')},
        'ma_2023_cataract_vs_no_cataract':{x:dem(m[x]) for x in ('non_surgical_cataract_vs_no_cataract_all_dementia','non_surgical_cataract_vs_no_cataract_ad')},
        'lee_2022_surgery_to_all_dementia':dem(c['lee_2022_ACT']['surgery_to_all_dementia']),
        'nagarajan_included_designs_sum':sum(c['nagarajan_2022_review'][k] for k in ('cross_sectional','longitudinal','case_control')),
        'nagarajan_fraction_studies_with_association_not_patient_effect_percent':c['nagarajan_2022_review']['positive_direction']/D(c['nagarajan_2022_review']['included'])*100,
        'shang_distinct_endpoints':{k:dem(v) for k,v in c['shang_2021_secondary_reference'].items()}}
    r=a['areds2']; wrong=100*(r['cnph_5y'][0]-1); actual=100*(r['forward_primary_5y'][0]-1)
    d={'overall_ticsm_5y_excess_printed_percent':wrong,'overall_ticsm_5y_actual_relative_hazard_excess_percent':actual,
       'excess_change_percentage_points':wrong-actual,'ratio_of_relative_hazard_excess':wrong/actual,
       'forward_source_uses_eye_and_reverse_source_uses_person':{'eyes_forward':r['early_forward_enrolled_eyes'],'people_forward':r['early_forward_participants'],'people_reverse':r['reverse_participants_ticsm']},
       'raw_events_among_reverse_participants_percent':100*D(r['reverse_events_ticsm_10y'])/r['reverse_participants_ticsm'],
       'original_models':{k:dem(v) for k,v in r.items() if k in ('forward_primary_5y','forward_primary_10y','reverse_primary_5y','reverse_primary_10y')}}
    y=a['glaucoma']
    b={'ratio_of_age_stratum_hazard_ratios_not_a_direct_age_contrast':y['park_age65_and_over_all_dementia']/y['park_age_under65_all_dementia'],
          'park_primary':dem(y['park_glaucoma_all_dementia']),
          'swedish_comparator': {k:dem(v) for k,v in y.items() if k in ('crump_all_dementia','crump_AD','crump_vascular_dementia')}}
    assert not checks['cataract_to_AD']['point_within_any_rounding_expanded_ci']
    assert all(checks[k]['point_within_ci_as_printed'] for k in checks if k!='cataract_to_AD')
    assert v1['nagarajan_included_designs_sum']==c['nagarajan_2022_review']['included']
    return norm({'population_denominator_chain':s0,'cataract_clinical_chain':v1,'areds2_both_directions':d,'glaucoma_endpoints':b})

p=argparse.ArgumentParser()
p.add_argument('--check',action='store_true')
args=p.parse_args()
text=json.dumps(calc(),ensure_ascii=False,sort_keys=True,indent=2)+'\n'
if args.check:
    assert text==(root/'results.json').read_text()
else:
    print(text,end='')
