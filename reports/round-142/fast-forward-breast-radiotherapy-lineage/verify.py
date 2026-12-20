#!/usr/bin/env python3
"""Offline checks of publicly reported aggregate end points, arm labels and counts."""
import json
from fractions import Fraction
from math import comb, erfc, sqrt
from pathlib import Path
from statistics import NormalDist
from argparse import ArgumentParser


def props(vals):
    return [round(100*k/n, 8) for k,n in vals]


def difference(test, control):
    a, n = test
    b, m = control
    p, q = a/n, b/m
    d = p-q
    h = NormalDist().inv_cdf(.975)*sqrt(p*(1-p)/n+q*(1-q)/m)
    return [100*d,100*(d-h),100*(d+h)]


def checks(d):
    f, g, z = (d[k] for k in ("fast5","fast10","zhao"))
    assert f["randomized"]-f["withdrawn"] == sum(f["itt"]) == 4096
    assert sum(f["ipsilateral_events"]) == 79
    assert f["cao_reported_p_in_27_26_order"] == f["chen_reported_p_in_27_26_order"] == f["primary_hr"][::-1]
    assert all(a!=b for a,b in zip(f["cao_reported_p_in_27_26_order"],f["two_sided_logrank_p"]))
    assert g["enrolled"]-g["withdrawn"] == sum(g["itt"]) == 4087
    assert sum(g["events"])==116
    out = []
    for label, counts, printed in g["patient_table4"]:
        for arm, values, pr in zip((27,26),counts[1:],printed):
            est=difference(values,counts[0])
            same=[abs(a-b)<.05 for a,b in zip(est,pr)]
            out.append({"outcome":label,"arm":arm,"reported_pp":pr,
                        "independent_wald_pp":[round(x,8) for x in est],
                        "within_rounding_0p1":same,
                        "ordered_ci_contains_printed_point":pr[1]<=pr[0]<=pr[2]})
    odd=[r for r in out if not r["ordered_ci_contains_printed_point"]]
    assert len(odd)==1 and odd[0]["outcome"]=="smaller" and odd[0]["arm"]==27
    assert sum(sum(r["within_rounding_0p1"]) for r in out)==44
    assert len(out)==16
    candidates = [n for n in range(z["pneumonitis"], z["n"]) if abs(100*z["pneumonitis"]/n-z["rate_high_pct"])<.05]
    assert candidates == [31]
    n=candidates[0]; m=z["n"]-n; k=z["pneumonitis"]; N=n+m
    t=((k,n-k),(0,m))
    D=abs(t[0][0]*t[1][1]-t[0][1]*t[1][0])
    denom=n*m*k*(N-k)
    pearson=N*D**2/denom
    yates=N*max(0,D-N/2)**2/denom
    plist=[Fraction(comb(n,x)*comb(m,k-x),comb(N,k)) for x in range(k+1)]
    right=plist[-1]
    fisher=sum(p for p in plist if p<=right)
    assert int(10000*right)/10000==z["p_caption_mean"]
    assert abs(erfc(sqrt(yates/2))-z["p_reported_body"])<.0005
    assert float(fisher)>.05
    assert all(sum(row)==N for row in z["toxicity_table"])
    return {
      "fast5":{"itt_arm_n":f["itt"],"total_ibtr_events":sum(f["ipsilateral_events"]),
        "reported_crude_percent":props(zip(f["ipsilateral_events"],f["itt"])),
        "cao_chen_p_27_26":f["cao_reported_p_in_27_26_order"],"reversed_primary_hr_27_26":f["primary_hr"][::-1],
        "original_two_sided_p_27_26":f["two_sided_logrank_p"],"original_noninferiority_p_27_26":f["one_sided_noninferiority_p"],
        "clinician_five_year_visit_percent":props(f["clinician_at_visit"]),
        "clinician_five_year_first_event_percent":f["clinician_first_event_five_year"],
        "clinician_longitudinal_or_27_26":f["clinician_longitudinal_or"]},
      "fast10":{"itt_arm_n":g["itt"],"total_ibtr_events":sum(g["events"]),"clinician_ten_year_visit_percent":props(g["clinician_at_visit"]),
         "clinician_ten_year_first_event_percent":g["clinician_cum_incidence"],"patient_table4":out,
         "table4_components_wald_same_at_rounding":[44,48],"index_ci_outside":odd,
         "recruitment_difference_pku":g["peking_article_enrolled"]-g["enrolled"],"nodal_enrolled_and_itt":[g["nodal_enroll"],g["nodal_itt"]],
         "nodal_5yr_locoregional_recurrence_26_40":g["nodal_5yr_locoregional_recurrence_26_40"],
         "nodal_5yr_locoregional_recurrence_ci_26_40":g["nodal_5yr_ci_26_40"],
         "nodal_5yr_complements_percent":[round(100-v,8) for v in g["nodal_5yr_locoregional_recurrence_26_40"]]},
      "zhao":{"conditional_counts":t,"high_denominator_candidates":candidates,
        "two_sided_pearson":round(erfc(sqrt(pearson/2)),12),"two_sided_yates":round(erfc(sqrt(yates/2)),12),
        "right_tail_fisher":round(float(right),12),"two_sided_fisher":round(float(fisher),12),
        "attribution":"Conditional replication when each dichotomy uses all 62 and the published 16.1% versus zero is the separate-arm rate; authors' actual test selection remains unknown.",
        "retention_qlqc30_percent":props((k,N) for k in z["retention_qlqc30"])}
    }


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--values",type=Path,default=Path(__file__).with_name("source-values.json"))
    a=p.parse_args()
    print(json.dumps(checks(json.loads(a.values.read_text(encoding="utf-8"))),indent=2,sort_keys=True))
