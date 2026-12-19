#!/usr/bin/env python3
"""Recompute displayed counts and composite scoring fingerprints in CHIGER."""
from fractions import Fraction as F
from datetime import date
from pathlib import Path
import json
from math import erfc,sqrt

X=json.loads(Path(__file__).with_name('trial-cells.json').read_text(encoding='utf-8'))


def ticks(s):
    last_place=F(1,2*10**len(s.partition('.')[2]))
    return F(s)-last_place,F(s)+last_place


def overlaps(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])


def p2(cells):
    (a,b),(c,d)=cells
    n=a+b+c+d
    x=n*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return round(erfc(sqrt(x/2)),8)


def forest_points(values):
    b,l,u,p=values
    lo,hi=ticks(l),ticks(u)
    mid=((lo[0]+hi[0])/2,(lo[1]+hi[1])/2)
    return {
        "printed":[b,l,u,p],
        "symmetry_midpoint_interval":list(map(float,mid)),
        "symmetric_ci_available_at_printed_precision":overlaps(ticks(b),mid),
        "95pct_interval_guaranteed_to_straddle_zero":lo[1]<0<hi[0],
        "printed_p_guaranteed_below_point05": not p.startswith('<') and ticks(p)[1]<F('.05')
    }


def run():
    reg=X["registry"]
    d=date.fromisoformat(reg["date_of_registration"])
    output={
        "days_claimed_first_enrolment_minus_registration": (
            date.fromisoformat(reg["date_of_first_enrolment"])-d
        ).days,
        "days_paper_first_recruitment_minus_registration": (
            date.fromisoformat(reg["paper_stated_recruitment_start"])-d
        ).days,
        "flow":{}
    }
    for group,v in X['flow'].items():
        ex=sum(v[k] for k in ['not_eligible','exclusion_criterion','refused','other_exclusion'])
        assert v['assessed']-ex==v['enrolled']
        output["flow"][group]={
            "enrolled":v["enrolled"],
            "was_assigned_before_eligibility_assessed_in_diagram":True,
            "exclusion_criteria_n":v["exclusion_criterion"],
            "exclusion_criteria_as_pct_of_assessed":round(100*v["exclusion_criterion"]/v["assessed"],6),
            "withdrawn_at_9m_n":v["withdrew_9"],
            "lost_at_4_5_months":v["enrolled"]-v["followup_4_5"],
            "lost_at_9_months":v["enrolled"]-v["followup_9"]
        }
    output["flow_totals"]={key:sum(v[key] for v in X["flow"].values())
                          for key in ['assessed','enrolled','followup_4_5','followup_9','withdrew_9']}
    out=[]
    for model,records in X["contrasts"].items():
        for months,data in records.items():
            for a,e,b,t,v in data:
                fits=[]
                for sign in [1,-1]:
                    xs=[ticks(b),ticks(v),ticks(t) if sign==1 else (-ticks(t)[1],-ticks(t)[0])]
                    estimate=(sum(z[0] for z in xs)/3,sum(z[1] for z in xs)/3)
                    fits.append({"TMT_sign":sign,
                                 "interval_under_common_linear_estimator":list(map(float,estimate)),
                                 "matches_at_printed_precision":overlaps(ticks(e),estimate)})
                out.append({"model":model,"months":months,"arm":a,"printed":e,"components":[b,t,v],"tests":fits})
    assert len(out)==12
    assert all((not r['tests'][0]['matches_at_printed_precision']) and r['tests'][1]['matches_at_printed_precision'] for r in out)
    output['contrast_tests']=out
    output['selected_ci_checks']={k:forest_points(X[k]) for k in ['TMT_B_per_protocol_9m_B','TMT_B_MNAR_9m_B','DST_B_per_protocol_9m_BMR']}
    e_n=output["flow_totals"]["enrolled"]
    y=sum(X["baseline_exercise_yes_by_arm"])
    n=sum(X["baseline_exercise_no_by_arm"])
    output["exercise_counts_and_proportions"]={"yes_by_arms":y,"no_by_arms":n,"yes_pct":round(100*y/e_n,6),"no_pct":round(100*n/e_n,6),"sum_of_published_counts":X['printed_exercise_yes_n']+X['printed_exercise_no_n']}
    output["conditional_raw_pairwise_pearson_p"]={k:p2(v) for k,v in X["baseline_nominal_comparison"].items()}
    output["valid_q1_median_q3_print_order"]=X["BMR_TMT_B_baseline_median_q1_q3"][1]<=X["BMR_TMT_B_baseline_median_q1_q3"][0]<=X["BMR_TMT_B_baseline_median_q1_q3"][2]
    return output


print(json.dumps(run(),indent=2,ensure_ascii=False))
