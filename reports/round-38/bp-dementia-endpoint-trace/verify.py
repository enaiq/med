#!/usr/bin/env python3
"""Recompute public numerical checks; stdlib only. No cluster or individual records."""
import argparse
import itertools
import json
import math
from pathlib import Path

D = Path(__file__).resolve().parent
inputs = json.loads((D / 'inputs.json').read_text())
Z95 = 1.959963984540054

def p_envelope(effect, lo, hi, scale='log'):
    """Exact extrema (closed bounds) over all nearest-hundredth roundings.
    l,u are CI endpoints on log/identity scale; their midpoint must round to effect.
    On the feasible convex polygon, the linear-fractional z extrema occur at vertices.
    All current accepted intervals here lie below 1, including rounding.
    """
    transform = math.log if scale == 'log' else lambda x: x
    l0,l1=map(transform,(lo-.005,lo+.005))
    u0,u1=map(transform,(hi-.005,hi+.005))
    m0,m1=map(transform,(effect-.005,effect+.005))
    null=transform(1)
    assert u0>l1 and u1<null
    lines=((1,0,l0),(1,0,l1),(0,1,u0),(0,1,u1),(1,1,2*m0),(1,1,2*m1))
    candidates=[]
    t=1e-12
    for (a,b,c),(d,e,f) in itertools.combinations(lines,2):
        det=a*e-b*d
        if not det: continue
        l=(c*e-b*f)/det
        u=(a*f-c*d)/det
        if l0-t<=l<=l1+t and u0-t<=u<=u1+t and 2*m0-t<=l+u<=2*m1+t:
            z=Z95*(2*null-l-u)/(u-l)
            candidates.append((math.erfc(z/math.sqrt(2)), l, u))
    if not candidates: return None
    return min(candidates)[0],max(candidates)[0]

def check_dementia(name,e,l,u,p):
    return dict(case=name, printed_effect=e, printed_ci=[l,u],
                printed_upper_bound=p,
                log_wald_p_bounds=p_envelope(e,l,u,'log'),
                identity_wald_p_bounds=p_envelope(e,l,u,'identity'),
                below_printed_bound_possible_log=min(p_envelope(e,l,u,'log'))<p,
                below_printed_bound_possible_identity=min(p_envelope(e,l,u,'identity'))<p)

def group_risk(c,n):
    return [c[i]/n[i] for i in range(2)]
def calc():
    x=inputs['crhcp']
    en=x['enrolled']; loss=x['lost_to_follow_up']; fu=x['completed_followup']; co=x['cognitive_outcome']
    dem=x['dementia_events']; cind=x['cind_events']
    assert x['screened']-sum(x['screening_exclusions'])==sum(en)
    assert [a-b for a,b in zip(en,loss)]==fu
    assert [a+b for a,b in zip(dem,cind)]==x['dementia_or_cind_events']
    rates={}
    for name,n in [('randomized',en),('completed_followup',fu),('cognitive_outcome',co)]:
        r=group_risk(dem,n)
        rates[name]={'percent': [100*a for a in r],'naive_risk_ratio': r[0]/r[1]}
    missed=[a-b for a,b in zip(en,co)]
    extrema=[]
    for i,j in itertools.product((0,1),repeat=2):
        extrema.append((dem[0]+i*missed[0])/en[0]-(dem[1]+j*missed[1])/en[1])
    # Simple descriptive margins only, not adjusted cluster estimator or missingness model.
    main_controls=[]
    for k,p in zip(('table3_unadjusted_dementia','table3_adjusted_dementia'),x['f3_source_dementia_p']):
        e,l,u,printed=x[k]
        rng=p_envelope(e,l,u)
        assert rng[0]<=p<=rng[1]
        main_controls.append(dict(row=k, printed_p=printed, source_exact_p=p,
                                  log_wald_p_bounds=rng, exact_p_compatible=True))
    checks=[check_dementia(*row) for row in inputs['imputed_dementia']]
    pos=check_dementia(*inputs['imputed_other_positive_control'])
    others=[check_dementia(f'{m}: {out}',*rr,0.0001)
            for m,rows in inputs['imputed_other_rows'].items() for out,rr in rows.items()]
    imputed_all=checks+others
    misc={"cells_total":len(imputed_all),
          "printed_value_same_upper_bound":True,
          "log_wald_incompatible":[q["case"] for q in imputed_all if not q["below_printed_bound_possible_log"]],
          "identity_wald_incompatible":[q["case"] for q in imputed_all if not q["below_printed_bound_possible_identity"]]}
    sg={}
    for cov,out in inputs['figure3_continuous_strata'].items():
        sg[cov]={}
        for name,(cut,eh0,eh1,el0,el1) in out.items():
            hi=eh0+eh1; lo=el0+el1
            sg[cov][name]={'cutpoint':cut,'case_count_high':hi,'case_count_low':lo,
                           'share_of_cases_high_percent':100*hi/(hi+lo)}
    # Cantelli, giving the source the most favorable unit and final-digit rounding.
    risk=inputs['ascvd_risk_scale_conditional']
    r=[]
    for m,s,k,n in zip(risk['baseline_mean_percent'],risk['baseline_sd_percent_points'],risk['dementia_high'],en):
        mu=m+.05; sd=s+.05; t=risk['threshold_percent']-.05
        gap=t-mu; prop=k/n
        max_prop=sd**2/(sd**2+gap**2)
        min_sd=gap*math.sqrt(prop/(1-prop))
        r.append({'max_share_at_or_above_threshold_percent_if_unweighted':100*max_prop,
                  'min_observed_share_using_all_enrolled_as_denominator_percent':100*prop,
                  'max_number_at_threshold_if_unweighted':math.floor(n*max_prop),
                  'min_sd_points_if_all_enrolled_and_same_scale':min_sd})
    s={}
    sprint=inputs['sprint_mind']
    for name,row in (*sprint['main_2019'].items(),('dementia_2025',sprint['additional_followup_2025_dementia'])):
        k0,y0,k1,y1,e,l,u,p=row
        s[name]={'cases':[k0,k1],'rate_per_1000_person_years':[1000*k0/y0,1000*k1/y1],
                 'hazard_ratio':e,'confidence_interval':[l,u],'p':p,'ci_contains_1':l<=1<=u}
    return {'crhcp':{'enrolled_total':sum(en),'completed_followup_total':sum(fu),
                      'followup_share_percent':[100*a/b for a,b in zip(fu,en)],
                      'observed_cognitive_outcome_total':sum(co),
                      'observed_cognitive_share_percent':[100*a/b for a,b in zip(co,en)],
                      'followup_minus_cognitive_data':[a-b for a,b in zip(fu,co)],
                      'randomized_minus_cognitive_data':missed,
                      'crude_dementia_with_same_cases_under_three_denominators':rates,
                      'crude_missing_outcome_extreme_unconditional_sensitivity_pp':[100*min(extrema),100*max(extrema)],
                      'figure3_a_and_b_use_distinct_numerators':dem!=cind,
                      'dementia_cind_sum_reproduces_composite':True,
                      'main_table3_p_positive_control':main_controls},
            'supplement_imputed_dementia':checks,
            'supplement_other_outcome_audit':others,
            'supplement_p_check_summary':misc,
            'supplement_cind_positive_control':pos,
            'sprint_mind':s,
            'figure3_cutpoint_case_balance':sg,
            'ascvd_same_unweighted_scale_conditional':r}

parser=argparse.ArgumentParser()
parser.add_argument('--check',action='store_true')
args=parser.parse_args()
out=json.dumps(calc(),ensure_ascii=False,sort_keys=True,indent=2)+'\n'
if args.check:
    assert (D/'results.json').read_text()==out
else:
    print(out,end='')
