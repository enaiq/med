#!/usr/bin/env python3
"""Exact referral, denominator and transition arithmetic using Python stdlib."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F
import json, math
from pathlib import Path

def rn(x,n=9):
    return round(float(x),n)

def pct(n,d):
    return rn(F(100*n,d))

def printed(x,places):
    v=Decimal(x.numerator)/Decimal(x.denominator) if isinstance(x,F) else Decimal(str(x))
    return v.quantize(Decimal(10)**(-places),rounding=ROUND_HALF_UP)

def den_candidates(events, percent, max_n, places=1):
    return [n for n in range(events,max_n+1) if printed(F(100*events,n),places)==printed(percent,places)]

def at_baseline_vs_followup(s):
    n,b,f=[s[k] for k in ("n","baseline_screen_positive","three_month_screen_positive")]
    rows=[]
    for a in range(max(0,b+f-n),min(b,f)+1):
        rem=b-a; new=f-a
        return_no=F(1,1)
        d=rem+new
        if d:
            tail=sum(math.comb(d,k) for k in range(min(rem,new)+1))
            return_no=min(F(1,1),F(2*tail,2**d))
        rows.append((a,rem,new,n-(a+new+rem),return_no))
    return {"n":n,"baseline_percent":pct(b,n),"followup_percent":pct(f,n),
            "followup_minus_baseline_pp":pct(f-b,n),
            "incident_screen_positive_count_range_fixed_marginals":[min(r[2] for r in rows),max(r[2] for r in rows)],
            "incident_screen_positive_percent_of_baseline_negatives_range":[pct(min(r[2] for r in rows),n-b),pct(max(r[2] for r in rows),n-b)],
            "return_to_negative_count_range":[min(r[1] for r in rows),max(r[1] for r in rows)],
            "exact_two_sided_McNemar_p_range_if_all_paired":[rn(min(r[4] for r in rows),16),rn(max(r[4] for r in rows),12)]}

def wald_check(v):
    p,l,u=v
    step=.005
    possible=(math.sqrt((l-step)*(u-step)),math.sqrt((l+step)*(u+step)))
    hr=(p-step,p+step)
    return {"published_hr":p,"ci_geometric_center":rn(math.sqrt(l*u)),"center_bounds_allowing_two_decimal_rounding":[rn(q) for q in possible],
            "printed_HR_rounding_bounds":[rn(q) for q in hr],"intersects":max(possible[0],hr[0])<min(possible[1],hr[1])}

def three_missing_bounds(n0,n1,e0,e1,m):
    out=[]
    for na in range(m+1):
        nb=m-na
        for ea in range(na+1):
            for eb in range(nb+1):
                out.append(F(e0+ea,n0+na)-F(e1+eb,n1+nb))
    return [rn(100*min(out)),rn(100*max(out))]

def audit(d):
    refs=d["domestic_2023_references"]
    bydoi={r["original_doi"]:r["label"] for r in refs}
    mapping={r["label"]:bydoi[r["printed_doi"]] for r in refs}
    assert mapping=={91:91,92:93,93:94,94:95,95:95}
    a=d["cacciatore_2012"]
    c1,e1=a["AF_event_percent_counts"]
    c0,e0=a["no_AF_event_percent_counts"]
    n1=den_candidates(e1,c1,a["overall_n"])
    n0=den_candidates(e0,c0,a["overall_n"])
    assert (n1,n0)==([44],[314]) and sum(n1+n0)==a["overall_n"] and e1+e0==135
    check=wald_check(a["AF_extreme_rate_HR_CI"])
    check2=wald_check(a["base_AF_vs_nonAF_HR_CI"])
    assert not check["intersects"] and check2["intersects"]
    p=d["piccini_2020"]
    assert all(p["all_ablation_with_cognition"][k]==p["recurrence"][k]+p["no_recurrence"][k] for k in p["all_ablation_with_cognition"])
    ptab={k:at_baseline_vs_followup(p[k]) for k in ("all_ablation_with_cognition","recurrence","no_recurrence")}
    assert ptab["all_ablation_with_cognition"]["incident_screen_positive_count_range_fixed_marginals"]==[0,113]
    assert ptab["all_ablation_with_cognition"]["return_to_negative_count_range"]==[44,157]
    m,u,b=(d[k] for k in ("medi_2013","deneke_2011","brain_af"))
    n1b,n0b=b["rivaroxaban_n"],b["placebo_n"]
    e1b,e0b=b["primary_composite_events"]
    assert n1b+n0b==b["reported_ITT"]==b["registered_actual_n"]-b["post_randomization_exclusions_in_flowchart"]
    assert b["figure_1_randomized_n"]==b["registered_actual_n"]
    assert e1b+e0b==256
    assert b["planned_n_discussion"]-b["planned_n_abstract_methods"]==4
    z=d["ukbiobank_two_reports"]["zhai_2024"]
    assert z["n_with_af"]+z["n_without"]==z["n"]
    return {"domestic_printed_doi_actual_article_labels":mapping,
            "cacciatore_original_af_and_nonaf_n":[n1[0],n0[0]],"cacciatore_actual_AF_share_percent":pct(n1[0],a["overall_n"]),
            "cacciatore_AF_vs_nonAF_HR_conditional_Wald_control":check2,"cacciatore_extreme_rate_HR_conditional_Wald_check":check,
            "piccini_paired_margins_fixed_by_source":ptab,
            "medi_all_procedural_day2_and_day90_percent":[pct(m[k],m["procedure_groups_n"]) for k in ("day2_POCD","day90_POCD")],
            "deneke_screen_to_imaging_repeat_and_lesion_percentage":[pct(u["with_new_lesions_n"],u["MRI_n"]),pct(u["repeat_imaging_n"],u["with_new_lesions_n"]),pct(u["not_visible_on_followup"],u["lesions"])],
            "brain_af_itt_composite_raw_percent":[pct(e1b,n1b),pct(e0b,n0b)],
            "brain_af_itt_cognitive_raw_percent":[pct(b["cognitive_only_events"][0],n1b),pct(b["cognitive_only_events"][1],n0b)],
            "brain_af_if_three_additional_randomized_any_arm_any_outcome_crude_treated_minus_control_RD_percent_points":three_missing_bounds(n1b,n0b,e1b,e0b,b["post_randomization_exclusions_in_flowchart"]),
            "brain_af_reported_composite_fraction_of_planned_event_count_percent":pct(e1b+e0b,b["planned_event_count"])}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    a=p.parse_args()
    base=Path(__file__).resolve().parent
    out=json.dumps(audit(json.loads((base/"inputs.json").read_text())),ensure_ascii=False,sort_keys=True,indent=2)+"\n"
    if a.check:
        assert (base/"results.json").read_text()==out
        print("Reproduction matches results.json")
    else:
        print(out,end="")
