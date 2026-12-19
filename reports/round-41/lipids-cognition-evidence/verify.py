#!/usr/bin/env python3
"""Recompute published aggregates and registered model checks."""
import json
import math
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path
import sys

def decstr(x, digits=2):
    return str(D(x).quantize(D(1).scaleb(-digits), rounding=ROUND_HALF_UP))

def pct(num, den, digits=2):
    return decstr(100*D(num)/D(den), digits)

def audit(d):
    b=d['bernick_cardiovascular_health_study']
    s=[{"comparison":name,"extra_annual_3ms_points_retained_by_users":delta,"p":p,"p_below_point_05":D(p)<D('0.05')} 
       for name,delta,p in zip(b['comparison_groups'],b['reported_user_decline_slower_by_3ms_points_per_year'],b['p_values'])]
    h=d['hps_2002']; ht=h['original_randomized_group_n']; hd=h['original_reported_dementia_n']; hp=h['original_printed_end_assessment_cognitive_impairment_percent']
    n=sum(ht.values())
    risk={k:D(hd[k])/ht[k] for k in ht}
    log_rr=math.log(float(risk['simvastatin']/risk['placebo']))
    rr_se=math.sqrt(sum(1/hd[k]-1/ht[k] for k in ht))
    rr_ci=[round(math.exp(log_rr + sign*1.96*rr_se),5) for sign in (-1,+1)]
    p=d['prosper']; pn=sum(p['original_randomized_group_n'].values()); cy=12*D(p['2017_consensus_follow_up_years'])
    e=d['ebbinghaus']; er=sum(e['registry_primary_outcome_perm_grp'].values())
    estimate=D(e['registry_standardized_difference_placebo_minus_evolocumab']); se=D(e['registry_model_se'])
    margin=D(e['upper_noninferiority_boundary']); lo,hi=map(D,e['registry_ci'])
    comparison={
      "rounded_registry_standardized_mean_difference":str(estimate),
      "registered_95pct_ci":[str(lo),str(hi)],
      "upper_noninferiority_boundary":str(margin),
      "ci_upper_edge_margin_gap":str(margin-hi),
      "normal_approximation_superiority_p":round(math.erfc(abs(float(estimate/se))/math.sqrt(2)),6),
      "normal_approximation_one_sided_noninferiority_p":round(math.erfc(float((margin-estimate)/se)/math.sqrt(2))/2,9)
    }
    w=d['swiger_2013']
    return {
      "bernick_outcomes":s,
      "prosper":{"source_total_n":pn,"consensus_extra_n":p['2017_consensus_n']-pn,
           "consensus_minus_cognitive_article_duration_months":str(cy-D(p['2010_cognitive_average_months'])),
           "consensus_minus_original_main_trial_duration_months":str(cy-12*D(p['2002_original_main_trial_average_years']))},
      "hps":{"source_total_n":n,"consensus_extra_n":h['2017_consensus_randomized_n']-n,
             "denominator_reconstructed_dementia_percent":{k:pct(hd[k],ht[k],5) for k in ht},
             "dementia_percent_to_one_decimal_as_print":{k:pct(hd[k],ht[k],1) for k in ht},
             "printed_end_assessment_test_percent":hp,
             "printed_tics_m_test_mean_difference":str(D(h['original_printed_end_assessment_mean_tics_m_scores']['simvastatin'])-
                                                       D(h['original_printed_end_assessment_mean_tics_m_scores']['placebo'])),
             "printed_outcome_percent_ratios_only":{k:decstr(D(hp[k])/D(h['2017_consensus_cognitive_impairment_percent'])) for k in ht},
             "unadjusted_dementia_rr_95pct_log_wald_interval":rr_ci,
             "consensus_reference_matches_primary_trial":h['consensus_bibliographic_ref_45'].lower()==h['hps_primary_trial_doi'].lower()},
      "ebbinghaus":{"consensus_duration_months_converted":str(12*D(e['chinese_2020_consensus_follow_up_years'])),
                    "consensus_minus_cognitive_analysis_duration_months":str(12*D(e['chinese_2020_consensus_follow_up_years'])-D(e['cognitive_primary_median_months'])),
                    "enrolled_as_percent_of_mother_trial":pct(e['enrolled'],e['mother_trial_randomized_n']),
                    "primary_as_percent_of_enrolled":pct(e['primary_analysis_population_n'],e['enrolled']),
                    "registered_measured_comparative_n":er,"primary_analysis_population_minus_registry_measure_n":e['primary_analysis_population_n']-er,
                    "extension_as_percent_of_cognition_substudy_enrolled":pct(e['voluntary_open_label_extension_n'],e['enrolled']),
                    "noninferiority_positive_control":comparison},
      "swiger_incident_dementia":{"pooled_hr_percent_reduction":str(100*(1-D(w['long_term_incident_dementia_hr']))),
                    "transformed_ci_percent_reduction":list(map(str,[100*(1-D(w['long_term_ci'][1])),100*(1-D(w['long_term_ci'][0]))]))}
    }

if __name__=='__main__':
    root=Path(__file__).resolve().parent
    v=audit(json.loads((root/'inputs.json').read_text()))
    s=json.dumps(v,ensure_ascii=False,sort_keys=True,indent=2)+'\n'
    if '--check' in sys.argv:
        assert (root/'results.json').read_text()==s
        print('results.json checks')
    else:
        sys.stdout.write(s)
