#!/usr/bin/env python3
"""Recalculate published aggregate checks with no external dependencies or inputs."""
import json
import math
import statistics
from fractions import Fraction as F
from pathlib import Path

data=json.loads((Path(__file__).resolve().parent/"inputs.json").read_text(encoding="utf-8"))
m=data["mother"]
c=data["child"]
m1,m2=m["n"]


def interval(a):
    a=str(a)
    eps=F(1,2*10**len(a.partition(".")[2]))
    return F(a)-eps,F(a)+eps


def overlap(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])


def pct_point(x,n):
    return 100*F(x,n)


def check_pct(num,n,display):
    v=pct_point(num,n)
    a,b=interval(display)
    return {"count":num,"denominator":n,"printed":display,
            "computed_percent":round(float(v),8),"rounding_compatible":a<=v<=b}


def symmetric_check(b,L,U):
    ll,lu=interval(L);ul,uu=interval(U)
    mid=((ll+ul)/2,(lu+uu)/2)
    return {"published_b":b,"published_ci":[L,U],
            "ci_midpoint_range":[float(x) for x in mid],
            "same_symmetric_model_rounding_compatible":overlap(interval(b),mid)}


def interval_diff(a,b):
    l,u=interval(a);p,q=interval(b)
    return l-q,u-p


def npi_table():
    z=statistics.NormalDist().inv_cdf(.975)
    results=[]
    for month,l,u,r,v,b,lo,hi in m["npi_table_rows"]:
        cond=symmetric_check(b,lo,hi)
        point=F(l)-F(r)
        se=math.hypot(float(u),float(v))
        results.append({"month":month,"actual_means_difference":float(point),
                        "mean_difference_compatible":overlap(interval_diff(l,r),interval(b)),
                        "if_parentheses_are_independent_standard_errors_normal95":[
                            round(float(bn),7) for bn in (float(b)-z*se,float(b)+z*se)],
                        **cond})
    assert all(x["mean_difference_compatible"] for x in results)
    assert [x["month"] for x in results if not x["same_symmetric_model_rounding_compatible"]]==[3]
    reg=m["current_registry"]["Neuropsychiatric Inventory Questionnaire (NPI-Q) for Patient Symptom and Severity"]
    matched=[all(overlap(interval(rr),interval(ss)) for rr,ss in zip(reg["s"][i],[results_field,sd_field]))
             for i,(results_field,sd_field) in enumerate((m["npi_table_rows"][-1][1:3],m["npi_table_rows"][-1][3:5]))]
    assert matched==[True,True] and reg["dispersion"]=="Standard Deviation"
    return {"table":results,"arithmetic_equal_time_mean":[round(float(sum(F(row[j]) for row in m["npi_table_rows"])/9),8) for j in [1,3]],
            "registered_24mo_fingerprint_matches":matched,"registered_label":reg["dispersion"],
            "registered_numeric_values":reg["s"],"registered_interaction_p":reg["p"],
            "raw_baseline_sd":m["baseline_raw_npi_sd"],
            "raw_baseline_sd_if_divided_by_sqrt_n":[round(float(a)/math.sqrt(b),8) for a,b in zip(m["baseline_raw_npi_sd"],m["n"])]}


def acute():
    events={}
    arms={}
    periods=[]
    z=statistics.NormalDist().inv_cdf(.975)
    for name,row in m["acute_table"].items():
        b1,sd1,b2,sd2,est,lo,hi,RR,rl,ru=row
        q=[]
        for n,print_mean in zip([m1,m2],[b1,b2]):
            mlo,mhi=interval(print_mean)
            bounds=[v for v in range(math.ceil(mlo*n),math.floor(mhi*n)+1)]
            assert len(bounds)==1
            q+=bounds
        arms[name]=q
        e=F(q[0],m1)-F(q[1],m2)
        se=math.sqrt(float(sd1)**2/m1+float(sd2)**2/m2)
        r=F(q[0],m1)/F(q[1],m2)
        qratio=F(q[1],q[0])
        rlo,rhi=interval(RR)
        periods.append((qratio*rlo,qratio*rhi))
        events[name]={"reconstructed_event_counts":q,"event_count_quotient":round(float(r),8),
                      "raw_difference":round(float(e),8),
                      "unadjusted_fixed_followup_normal95_sensitivity":[round(float(e)-z*se,8),round(float(e)+z*se,8)],
                      **symmetric_check(est,lo,hi)}
    assert [sum(v) for v in zip(arms["ed"],arms["hospital"]) ]==arms["compound"]
    assert [k for k,v in events.items() if not v["same_symmetric_model_rounding_compatible"]]==["hospital"]
    rr=m["current_registry"]["Emergency Department Visits and Hospitalizations"]
    any_n=[int(x[0]) for x in rr["s"]]
    any_p=[check_pct(a,n,b) for a,n,b in zip(any_n,m["n"],m["acute_any_display_pct"])]
    assert all(x["rounding_compatible"] for x in any_p)
    assert F(m["acute_compound_text_upper_rr"])!=F(m["acute_table"]["compound"][-1])
    lo,hi=max(v[0] for v in periods),min(v[1] for v in periods)
    assert lo<=hi
    return {"rows":events,"registered_patients_with_any_event":any_p,
            "crude_any_patient_risk_ratio":round(float(F(any_n[0],m1)/F(any_n[1],m2)),8),
            "same_two_arm_poisson_offset_compatible_total_observation_time_ratio_range":[float(lo),float(hi)],
            "compound_rr_upper_table":m["acute_table"]["compound"][-1],
            "compound_rr_upper_body":m["acute_compound_text_upper_rr"]}


def terminal():
    counts=[]
    marg_items=[]
    for name,*cs in c["table1_item_counts"]:
        n=sum(num for num,_ in cs)
        counts.extend({"item":name,"category":i+1,**check_pct(num,n,p)}
                      for i,(num,p) in enumerate(cs))
        weights=[3,2,1] if name in {"Serenity","Peace","Calm"} else [1,2,3]
        marg_items.append([name,n,sum(w*j for w,[j,_] in zip(weights,cs))])
    assert [(x["item"],x["category"]) for x in counts if not x["rounding_compatible"]]==[("Gurgling",1),("Calm",1)]
    assert [i[0] for i in marg_items if i[1]!=c["n_cad_score"]]==["Difficulty swallowing"]
    score_sum=sum(i[2] for i in marg_items)
    a=(F(score_sum+1,c["n_cad_score"]),F(score_sum+3,c["n_cad_score"]))
    assert overlap(interval(c["overall_cad_total_mean"]),a)
    checks={}
    for key,(a_s,b_s,t_s,p) in c["regression_table4"].items():
        beta_lo,beta_hi=interval(a_s);se_lo,se_hi=interval(b_s)
        assert se_lo>0
        possible=[b/se for b in [beta_lo,beta_hi] for se in [se_lo,se_hi]]
        iv=(min(possible),max(possible))
        checks[key]={"ratio_point":round(float(F(a_s)/F(b_s)),8),
                     "ratio_range":list(map(float,iv)),
                     "reported_t":t_s,"reported_p":p,"same_ratio_compatible":overlap(iv,interval(t_s))}
    assert [k for k,v in checks.items() if not v["same_ratio_compatible"]]==["unadjusted_divorced"]
    assert c["result_text_direction"]=="lower" and F(c["regression_table4"]["adjusted_intervention"][0])>0
    return {"marginal_category_rounding_42_cells":counts,"single_item_missing_score_sensitivity":{
        "observed_14_item_sum":score_sum,
        "hypothetical_raw_1_to_3_item_mean_range":[float(x) for x in a],
        "ties_to_printed_mean":c["overall_cad_total_mean"]},
        "regression":checks,
        "death_rate_checks":[check_pct(*z) for z in c["droprate_arms"]]}


def domestic():
    x=data["china_base"]
    B,L,U=map(F,x["pain_adjusted"])
    P,Q,R=map(F,x["behaviour_adjusted"])
    assert L < 0 < U and Q<R<0
    return {"pain_adjusted_at_six_months":x["pain_adjusted"],"behaviour_adjusted_at_six_months":x["behaviour_adjusted"],
            "pain_within_intervention":x["pain_intervention_within_p"],"pain_within_control":x["pain_control_within_p"]}


print(json.dumps({"own_setting_domestic_direct_citation":domestic(),"mother_npi":npi_table(),
                  "mother_acute_utilization":acute(),"terminal_subcohort":terminal()},
                 ensure_ascii=False,indent=2))
