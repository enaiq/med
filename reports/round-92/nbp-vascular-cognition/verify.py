#!/usr/bin/env python3
"""Replicate the aggregate checks without person-level or clinical data."""
import datetime as dt
import json
import math
from decimal import Decimal as D
from pathlib import Path

A=json.loads((Path(__file__).parent/'inputs.json').read_text())
J=A['Jia2016']
R=A['WHO_ICTRP']
P=A['publication_protocol_synopsis']
Z=A['Zhao2016']

def interval(val):
    d=D(val); h=D('.5').scaleb(d.as_tuple().exponent)
    return d-h,d+h

def pct_candidates(n,p):
    l,h=interval(p)
    return [k for k in range(n+1) if l<=D(100*k)/n<=h]

def sqrt(n):
    return float(D(n).sqrt())

def bound_age(x):
    lo,hi=map(D,J['age_window']); n=x['baseline_n']
    mlo,mhi=interval(x['age_mean']); slo,shi=interval(x['age_SD'])
    m_star=min(max((lo+hi)/2,mlo),mhi)
    vmax=(m_star-lo)*(hi-m_star)
    varmin=slo**2*(n-1)/n
    # These means exceed 50+sqrt(varmin), so implied minimum upper age is minimized at mlo.
    assert mlo-lo>varmin.sqrt()
    lower_required_U=mlo+varmin/(mlo-lo)
    # For fixed max 70, compatible highest minimum age is attained at mlo
    # when the derivative of x-varmin/(70-x) is nonpositive in the allowed interval.
    assert hi-mlo<varmin.sqrt()
    upper_required_L=mlo-varmin/(hi-mlo)
    p_bound=sqrt(vmax*D(n)/(n-1))
    return {
      'n':n,'printed_mean_SD':[x['age_mean'],x['age_SD']],
      'allowed_mean_window':list(map(float,(mlo,mhi))),
      'minimum_printed_compatible_SD':float(slo),
      'maximum_sample_SD_if_all_in_50_through_70':p_bound,
      'maximum_population_SD_if_all_in_50_through_70':sqrt(vmax),
      'minimum_discrepancy_in_SD':float(slo)-p_bound,
      'variance_bound_gap_population_using_sample_SD':float(varmin-vmax),
      'if_minimum_age_at_least_50_true_max_at_least':float(lower_required_U),
      'if_maximum_age_at_most_70_true_min_at_most':float(upper_required_L),
      'if_whole_year_ages_and_minimum_age_at_least_50_max_at_least':math.ceil(lower_required_U)}

def positive_p_from_ci(v):
    a,b,d,l,h,p=v
    z=abs(float(d))/((float(h)-float(l))/(2*1.96))
    return {'printed_NBP_placebo_difference_CI_P':v,'approximate_two_sided_P':math.erfc(z/math.sqrt(2)),
      'printed_ci_includes_zero':float(l)<=0<=float(h),'lower_is_better':True}

def fisher_two(a,b,n,m):
    total=a+b
    den=math.comb(n+m,total)
    weights=[math.comb(n,k)*math.comb(m,total-k) for k in range(max(0,total-m),min(n,total)+1)]
    this=math.comb(n,a)*math.comb(m,b)
    return sum(x for x in weights if x<=this)/den

def pearson_two(a,b,n,m):
    p=(a+b)/(n+m)
    z=(a/n-b/m)/math.sqrt(p*(1-p)*(1/n+1/m))
    return math.erfc(abs(z)/math.sqrt(2))

n,p=J['arms'].values()
def table2x2(a,b):
    return {'event_counts':[a,b], 'n':[140,140],'risk_difference':(a-b)/140,
      'P_Pearson':pearson_two(a,b,140,140),'P_Fisher_two_sided':fisher_two(a,b,140,140)}
nr,pr=[pct_candidates(140,x['CIBIC_improved_pct']) for x in (n,p)]
assert len(nr)==len(pr)==1
out={
  'age_bound':{k:bound_age(v) for k,v in J['arms'].items()},
  'clinical_contrasts_24_week':{k:positive_p_from_ci(J['Table2'][k]) for k in ('ADAS_cog','CIBIC_plus','ADL')},
  'CIBIC_percent_integer_reconstruction':{
    'source_two_ITT_denominators':[140,140], 'printed_pct':[n['CIBIC_improved_pct'],p['CIBIC_improved_pct']],
    'compatible_event_counts':[nr,pr],
    'unstratified_positive_control':table2x2(nr[0],pr[0]),
    'conditional_min_diff_if_completers_ALL_observed_and_any_missing_placebo_respond':((nr[0])-(pr[0]+(140-p['completers'])))/140,
    'minimum_extra_placebo_responses_to_tie_when_no_extra_active_responses':nr[0]-pr[0],
    'minimum_extra_placebo_responses_to_reverse_when_no_extra_active_responses':nr[0]-pr[0]+1},
  'flow':{'screened':563,'excluded':282,
          'randomized':[n['trial_randomized'],p['trial_randomized']],'paper_ITT':[140,140],
          'completed':[n['completers'],p['completers']],
          'ITT_discontinued':table2x2(140-n['completers'],140-p['completers'])},
  'safety_positive_controls':{k:table2x2(n[k],p[k]) for k in ('any_AE','any_serious_AE')},
  'Table1_percentage_positive_control':{k:pct_candidates(x['baseline_n'],x['female_pct']) for k,x in J['arms'].items()},
  'registration':{
      'same_ChiCTR_field_two_papers':J['registry_printed']==Z['registry_printed'],
      'registry_target_n':sum(R['target_N_by_arm']),
      'registered_after_reported_first_enrolment_days':(dt.date.fromisoformat(R['registration_date'])-dt.date.fromisoformat(R['first_enrolment_as_posted'])).days,
      'registry_eligibility_age_field':{'lower':R['age_lower_written'],'upper':R['upper_bound_in_displayed_inclusion_field']},
      'Jia_age_protocol_and_paper_equal':P['age_window']==J['age_window'],
      'paper_a_two_study_populations':[sum(x['trial_randomized'] for x in J['arms'].values()),280],
      'paper_b_two_arms':Z['arms']}
}
assert all(v['minimum_discrepancy_in_SD']>0 for v in out['age_bound'].values())
assert out['clinical_contrasts_24_week']['ADL']['printed_ci_includes_zero']
assert not out['clinical_contrasts_24_week']['ADAS_cog']['printed_ci_includes_zero']
assert out['Table1_percentage_positive_control']=={'NBP':[48],'placebo':[48]}
assert [nr[0],pr[0]]==[80,59]
print(json.dumps(out,indent=2,ensure_ascii=False))
