#!/usr/bin/env python3
"""Offline aggregate-only arithmetic; no network imports or patient data."""
from pathlib import Path
from math import exp, log, fsum
import json

d=json.loads((Path(__file__).parent/"source-values.json").read_text(encoding="utf-8"))
li=d["li"]; z=d["zhan"]; t=d["polo"]; x=d["propagation"]
r=lambda v:round(v,9)

# In each interval apply beginning-of-cycle discount and truncate the last interval.
def li_bound(utility):
    days=li["days_per_year_assumed"]; c=li["cycle_days"]; total=li["years"]*days
    return fsum(utility*min(c,total-i)/days/(1+li["annual_discount"])**(i/days) for i in range(0,total,c))
c=li["cycle_days"]; dy=li["days_per_year_assumed"]; g=li["reported_increment"]
li_res={
 "unweighted_undiscounted_upper_years":li["years"],
 "baseline_max_utility_no_discount":li["years"]*max(li["utilities"]),
 "baseline_left_discounted_bound":r(li_bound(max(li["utilities"]))),
 "ceiling_1_left_discounted_bound":r(li_bound(1)),
 "over_unweighted_five":[r(v-li["years"]) for v in [*li["reported_qalys"],g]],
 "periods_and_final_partial_days":list(divmod(li["years"]*dy,c)),
 "raw_printed_icer_recreated":[r(v/g) for v in li["historical_incremental_costs"]],
 "conditional_21_day_units_to_years":[r(v*c/dy) for v in [*li["reported_qalys"],g]],
 "if_increment_counts_cycles_and_costs_fixed_ICER":[r(v/(g*c/dy)) for v in li["historical_incremental_costs"]],
 "remaining_historical_WTP":li["historical_thresholds"],
}
assert all(round(v)==a for v,a in zip(li_res["raw_printed_icer_recreated"],li["reported_icers"]))
assert all(a>b for a,b in zip(li_res["if_increment_counts_cycles_and_costs_fixed_ICER"],li["historical_thresholds"]))
assert all(a>li["years"] for a in li["reported_qalys"]+[g])

def weib(p, q, fuzz=0):
    return exp(-(p["lambda"]-fuzz)*q**(p["shape"]-fuzz))
def qcalc(s,n,timing):
    a,b,_=z["utilities"]
    u=[a*i[0]+b*i[1] for i in s]
    ann=1+z["annual_discount"]; m=z["months_per_year"]
    if timing=="mid":
        return fsum((u[j]+u[j+1])/2/(ann**((j+.5)/m))/m for j in range(n))
    times=range(n) if timing=="left" else range(1,n+1)
    return fsum(u[j]/ann**(j/m)/m for j in times)

rows=[]
n=z["months"]
for i,label in enumerate(("olaparib","placebo")):
    pp=z["params"]["pfs"][i]; oo=z["params"]["os"][i]
    F=[weib(pp,v) for v in range(n+1)]
    O=[weib(oo,v) for v in range(n+1)]
    m=[(1.,0.,0.)]
    for j in range(n):
        u,v,w=m[-1]
        a=1-F[j+1]/F[j]  # exit PF: published PFS is progression/death
        b=1-O[j+1]/O[j]  # applying all-patient OS conditional risk only to prior PD state
        m.append((u*(1-a),u*a+v*(1-b),w+v*b))
    p=[(F[j],O[j]-F[j],1-O[j]) for j in range(n+1)]
    for s in [m,p]:
        assert all(min(u)>=-1e-12 and abs(sum(u)-1)<1e-12 for u in s)
    assert max(abs(v[0]-f) for v,f in zip(m,F))<1e-12
    # Cohort-by-entry convolution as an independent check of sequential PD survival.
    closed_pd=[fsum((F[k]-F[k+1])*O[j]/O[k+1] for k in range(j)) for j in range(n+1)]
    closed_error=max(abs(v[1]-f) for v,f in zip(m,closed_pd))
    assert closed_error < 1e-12
    row={
      "arm":label,
      "independent_closed_form_max_absolute_PD_difference":closed_error,
      "timing":{
         mode:{"figure1_sequential_QALY":r(qcalc(m,n,mode)),"overall_survival_constrained_QALY":r(qcalc(p,n,mode))}
            for mode in ("left","mid","right")
      },
      "monthly_snapshots":{j:{"pfs":r(F[j]),"fitted_all_patient_OS":r(O[j]),"figure1_reconstructed_alive":r(sum(m[j][:2]))}
                           for j in (6,12,18,24,36,60)},
      "OS_constrained_unweighted_all_alive_undiscounted_QALY_limit":r(max(z["utilities"])/12*fsum(O[:-1])),
      "OS_constrained_bound_with_print_rounding": r(max(z["utilities"])/12*fsum(weib(oo,j,z["rounding_tolerance_lambda_or_shape"]) for j in range(n))),
    }
    rows.append(row)
assert [round(p["timing"]["mid"]["figure1_sequential_QALY"],2) for p in rows]==z["printed"]
assert rows[0]["OS_constrained_bound_with_print_rounding"] < z["printed"][0]-.005
zres={
   "arms":rows,
   "published_values":z["printed"],
   "conditional_midpoint_QALY_differences":{
      m:r(rows[0]["timing"]["mid"][m]-rows[1]["timing"]["mid"][m]) for m in rows[0]["timing"]["mid"]
   },
   "ICER_over_threshold":r(z["icer"]/z["wtp"]),
   "printed_ICER_figures_recreated":r(z["incremental_cost"]/z["increment_rounded"]),
   "printed_alternate_multiplier":z["printed_multiplier"],
}
assert round(zres["printed_ICER_figures_recreated"],2)==z["icer"]
pf=t["primary_centrally_reviewed_pfs"]; loc=t["local_investigator_pfs"]
first=t["safety"]["early"]; final=t["safety"]["final"]
def rates(m):
    return {k:[r(100*x/n) for x,n in zip(v,m["denominators"])] for k,v in m.items() if k!="denominators"}
pr={
  "randomized_n":sum(t["randomized"]),
  "safety_n_early_and_final":[sum(first["denominators"]),sum(final["denominators"])],
  "initial_safety_rates":rates(first),
  "final_safety_rates":rates(final),
  "primary_events_by_count_and_contrast":[[a+b,a,b] for a,b in zip(pf["progressions"],pf["deaths_before_progression"])],
  "first_OS_and_final_are_separate":{"initial":t["os_first"],"final":t["os_final"]},
  "hr_point_risk_reductions_pct":[r((1-pf["hr"])*100),r((1-loc["hr"])*100)],
  "measurable_response_pct":[r(a/b*100) for a,b in t["tumor_response_measurable"]],
  "DOR_and_all_exposed_study_drug_duration":[t["dor"],t["exposure_median_first"]],
}
assert [q[0] for q in pr["primary_events_by_count_and_contrast"]]==pf["composite_events"]
assert [round(q) for q in pr["initial_safety_rates"]["all_cause_grade3_or_higher"]]==x["published_nci_dco1_event_pct"]
assert round(pr["hr_point_risk_reductions_pct"][0])==x["pku_approval"]["advertised_reduction_pct"]
assert t["local_investigator_pfs"]["hr"]==x["pku_approval"]["hr"]
out={"Li":li_res,"Zhan":zres,"POLO":pr}
if "price" in li:
    g=li["price"]
    out["Li_price_attribution"]={
      "unit_price_reproduced_from_source_pack":g["guy_pack_price"],"article_cycle_days":li["cycle_days"],
      "source_days_per_pack":g["guy_pack_days"],"source_unit_per_article_21_day_if_prorated":r(g["guy_pack_price"]*c/g["guy_pack_days"]),
      "printed_per_cycle_over_prorated_source":r(g["li_us_cycle_price"]/(g["guy_pack_price"]*c/g["guy_pack_days"])),
      "printed_minus_prorated_historical_cost":r(g["li_us_cycle_price"]-g["guy_pack_price"]*c/g["guy_pack_days"]),
    }
print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
