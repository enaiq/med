#!/usr/bin/env python3
"""Recalculate the audit from fallible, published aggregate values only."""
import itertools
import json
import math
from datetime import date
from fractions import Fraction
from pathlib import Path

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text())

def f(x):
    return round(float(x), 10)

def pct(x, n):
    return f(Fraction(x * 100, n))

def candidate_counts(n, tenth_percent):
    return [k for k in range(n + 1)
            if (2 * tenth_percent - 1) * n <= 2000 * k < (2 * tenth_percent + 1) * n]

def pearson(a, b, c, d):
    n = a + b + c + d
    chi = Fraction(n * (a*d - b*c)**2, (a+b)*(c+d)*(a+c)*(b+d))
    return {'chi2': f(chi), 'p': f(math.erfc(math.sqrt(float(chi)/2)))}

def mcnemar(b, c):
    n = b + c
    return min(Fraction(1), Fraction(2 * sum(math.comb(n, k)
               for k in range(min(b, c) + 1)), 2**n))

def single_stratum(n, a, b):
    return max(0, a+b-n), min(a, b)

z=data['zhang_2024']; za=z['advanced_assignments']; zn=z['nonadvanced_assignments']
zv=z['colonoscopy']['by_test_printed']; ztot=z['n_dual_tests']; zp=z['positive']
zcol=[(za,[ztot,ztot]),(za,zv),(zn,[ztot,ztot]),(zn,zv)]
zcompare=[pearson(a, n-a, b, m-b) for (a,b),(n,m) in zcol]
zpat=z['colonoscopy']['crc']+z['colonoscopy']['tubular_adenoma']
ztall=sum(za)+sum(zn)
assert zp['mt']+zp['fit']-zp['both']==zp['at_least_one']
zout={
 'printed_table_vs_pearson':[{**out, 'printed_chi2':chi, 'printed_p':p}
      for out,chi,p in zip(zcompare,z['table_chi2'],z['table_p'])],
 'possible_exact_mcnemar_for_observed_advanced_yield':[
     {'intersection':i,'p':f(mcnemar(za[0]-i,za[1]-i))}
     for i in range(min(zp['both'],*za)+1)],
 'observed_advanced_ppv_percent_among_verified':[pct(k,n) for k,n in zip(za,zv)],
 'verification_percent_among_index_positives':[pct(m,n) for m,n in zip(zv,[zp['mt'],zp['fit']])],
 'marginal_ppv_percent_outer_bounds_for_all_positives':[
     [pct(k,n), pct(k+n-v,n)] for k,n,v in zip(za,[zp['mt'],zp['fit']],zv)],
 'required_named_lesion_people_with_max_6_shared':[ztall-zp['both'],ztall],
 'named_lesion_people_in_results':zpat,
 'minimum_required_excess':ztall-zp['both']-zpat,
 'verified_intersection_if_table_groups_each_include_all_verified_own_positives':sum(zv)-z['colonoscopy']['union_n'],
 'ref13_recomputed':[pct(k,n) for k,n in zip(z['ref13']['compatible_counts'],z['ref13']['original_n'])]
}

h=data['clear_c_2023']; ht=h['table2']
hages={}
hboth={}
for key,age in h['table3_age'].items():
    condition='non_advanced' if key=='non_advanced_specificity' else key
    age_options=[]
    for n,a,b in age:
        aa=candidate_counts(n,a)
        bb=candidate_counts(n,b)
        if key=='non_advanced_specificity':
            aa=[n-k for k in aa]
            bb=[n-k for k in bb]
        age_options.append([(n,xa,xb) for xa in aa for xb in bb])
    ns,A,B=ht[condition]
    options=[rows for rows in itertools.product(*age_options)
             if tuple(sum(row[i] for row in rows) for i in range(3))==(ns,A,B)]
    assert options
    bounds=[tuple(sum(single_stratum(*row)[i] for row in rows)
          for i in range(2)) for rows in options]
    hages[condition]={'compatible_age_margin_sets':len(options),
        'both_positive_min_max':[min(x[0] for x in bounds),max(x[1] for x in bounds)]}
    hboth[condition]=hages[condition]['both_positive_min_max']
ha=ht['crc'][1]+ht['apl'][1]; hb=ht['crc'][2]+ht['apl'][2]
notn,not_a,not_b=ht['non_advanced']; adv_both=[sum(hboth[k][i] for k in ('crc','apl')) for i in (0,1)]
mt_advanced=[ha-adv_both[1],ha-adv_both[0]]
mt_not=[not_a-hboth['non_advanced'][1],not_a-hboth['non_advanced'][0]]
fit_adv=[hb-adv_both[1],hb-adv_both[0]]
aid=[sum(x) for x in zip(mt_advanced,mt_not)]
land=[date.fromisoformat(h['registry'][k]) for k in ('primary_completion','first_posted')]
positive_a=ha+not_a;positive_b=hb+not_b
hout={
 'published_table_2_test_rates_pct':{k:[pct(a,n),pct(b,n)] if k!='non_advanced' else [pct(n-a,n),pct(n-b,n)]
       for k,(n,a,b) in ht.items()},
 'fitted_crc_if_taking_prose_181_literally_pct':pct(h['text']['fit_crc_num'],h['text']['fit_crc_denom']),
 'prospective_evaluable_fraction_pct':pct(h['prospective_evaluable'],h['prospective_enrolled']),
 'trial_versions_difference_evaluable':h['source_financial_filing']['evaluable']-h['prospective_evaluable'],
 'registry_first_post_after_primary_completion_days':(land[1]-land[0]).days,
 'age_strata_feasible_both_positive_ranges':hages,
 'strategy_replacement':{'total_positives':[positive_a,positive_b],
                        'total_true_positives':[ha,hb],
                        'net_extra_colonoscopies':positive_a-positive_b,
                        'net_extra_detected_advanced':ha-hb,
                        'net_ratio_percent':pct(ha-hb,positive_a-positive_b)},
 'strategy_add_mt_after_negative_fit':{
      'mt_only_advanced_range':mt_advanced,'mt_only_other_range':mt_not,'mt_only_total_range':aid,
      'fit_only_advanced_range':fit_adv,
      'mt_only_advanced_fraction_percent_range':[
          pct(mt_advanced[0],mt_advanced[0]+mt_not[1]),
          pct(mt_advanced[1],mt_advanced[1]+mt_not[0])]},
 'paired_exact_two_sided_p_upper_for_sensitivity':{
         k: float(mcnemar(a-v[0],b-v[0])) for k in ('crc','apl')
         for n,a,b in [ht[k]] for v in [hboth[k]]}
}
g=data['guan_2021']; gtab=g['table4']; fam,fp=g['family_tests']; norm,np=g['normal_tests']
gout={'normal_only_specificity_pct':pct(norm-np,norm),
      'all_recruited_non_crc_family_specificity_pct':pct(fam-fp,fam),
      'printed_counts_grand_sum':sum(gtab['counts']),
      'positive_negative_grand_sum':sum(gtab['positive'])+sum(gtab['negative']),
      'family_met_count':g['people']-g['cancer'],
      'printed_benign_row_n':gtab['counts'][2],
      'benign_row_positive_plus_negative':gtab['positive'][2]+gtab['negative'][2]}

d=data['deep_c_and_blue_c']; n,crc,apl,other=d['pivotal_2014']; ar,ac,aa,ao=d['archived_2024']
assert n==crc+apl+other and ar==ac+aa+ao
oldap,newap=[candidate_counts(aa,t) for t in d['archived_apl_reported_tenth_pct']]
assert len(oldap)==len(newap)==1
oldap,newap=oldap[0],newap[0]
pn=d['pivotal_apl_firstgen_positive']; pa=pn-oldap
ms=sum(d['ebner_table1_mt_rows'])
dout={
  'archive_share_of_2014_pct':{k:pct(a,b) for k,a,b in zip(('all','crc','apl','other'),(ar,ac,aa,ao),(n,crc,apl,other))},
  'archived_first_and_next_apl_sensitivity_counts':[oldap,newap,aa],
  'two_report_rows_sum':n+ar,'two_report_rows_max_distinct_people':n,
  'seven_meta_table_rows_sum':ms,
  'seven_table_rows_distinct_people_upper_if_full_rows':ms-ar,
  'apl_within_deep_c_only_pct':{
     'raw_union_of_measurements':pct(pn+newap,apl+aa),
     'keep_first_generation_per_person':pct(pn,apl),
     'keep_new_generation_when_available':pct(pa+newap,apl),
     'one_equal_weight_per_person_with_mean_for_pairs':f((Fraction(pa)+Fraction(oldap+newap,2))*100/apl)},
  'cn_epi_deep_c_n_delta':n-d['cn_epi_attributed_pivotal_n'],
  'model_and_meta_reported_values_pct':{'meta':d['ebner_pooled_apl_pct'],'model':d['kisiel_table1_apl_input_pct']}}
print(json.dumps({'clear_c':hout,'deep_c':dout,'guan':gout,'zhang':zout},
      ensure_ascii=False,indent=2,sort_keys=True))
