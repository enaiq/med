#!/usr/bin/env python3
"""R74 reproducibility checks. Python standard library; published aggregates."""
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction as F
from json import dumps,loads
from math import comb,erfc,sqrt
from pathlib import Path
from statistics import NormalDist

base=Path(__file__).resolve().parent
x=loads((base/'inputs.json').read_text(encoding='utf-8'))
d=lambda v:D(str(v))
r={}
epoch=x['epoch'];apecs=x['apecs']
r['study_entry_scope']={"EPOCH_age":epoch["age"],"APECS_age":apecs["age"],
 "age_at_least_55_only_matches_epoch":epoch["age"][0]==55 and apecs["age"][0]!=55}
a=epoch['partI_registry_arms_12_40_60_PBO']; m=epoch['paper_main_arms_12_40_PBO']
non60=[a[j]-ni for j,ni in zip([0,1,3],m)]
high_in_early=epoch['planned_removed_early']-sum(non60)
high_outside=a[2]-high_in_early
paper=sum(m)
assert sum(a)==sum(m)+epoch['planned_removed_early']+epoch['planned_removed_60_additional']
assert high_outside==epoch["planned_removed_60_additional"]
r["EPOCH_population_bridge"]={
 "registered_randomized_all":sum(a),"primary_paper_randomized":paper,
 "paper_arms_main_treated":sum(epoch['paper_main_treated_12_40_PBO']),
 "excluded_outside_primary_by_all_randomized_arms_12_40_60_PBO":[non60[0],non60[1],a[2],non60[2]],
 "derived_early_200_by_12_40_60_PBO":[non60[0],non60[1],high_in_early,non60[2]],
 "additional_60_excluded":high_outside,
 "ADL_observed_at_week78_by_figure":sum(epoch["observed_ADL_week78_12_40_PBO"])
}
r["APECS_population_bridge"]={"registered_randomized":sum(apecs["partI_registry_arms_12_40_PBO"]),
 "treated":sum(apecs["partI_registry_treated_12_40_PBO"]),"104_week_regimen_completion":sum(apecs["paper_completed_study_regimen_at_week104"]),
 "observed_score_week104":sum(apecs["observed_CDR_SB_week104_12_40_PBO"])}
def phi_p(z):
    return erfc(abs(z)/sqrt(2))
def fits_rounded_pairwise(arm,contrast):
    place=d(arm[2])
    qd=D("0.05")
    return [max(d(a)-place-2*qd,d(c)-qd)<=min(d(a)-place+2*qd,d(c)+qd) for a,c in zip(arm[:2],contrast)]
for nm,src in (("EPOCH",epoch),("APECS",apecs)):
    for k,v in src["scale"].items():
        lab=v["direction_of_higher"]
        vv=v["arm_delta"]
        printed=v["contrasts"]
        cmp=[]
        for point,ci in zip(printed,v['CI']):
            z=NormalDist().inv_cdf((1+v['CI_level'])/2)
            le,ri=map(d,ci)
            se=float(ri-le)/2/z
            cmp.append({"reported":point,"bounds":ci,"approx_two_sided_p_from_se":phi_p(point/se),
                "CI_includes_zero":le<=0<=ri,
                "larger_decline_active_as_read_on_correct_scale":point>0 if lab=="worse" else point<0})
        r.setdefault(nm+"_outcomes",{})[k]={
          "between_group_semantics":cmp,"ordinary_displayed_arm_differences":[str(d(a)-d(vv[-1])) for a in vv[:2]],
          "all_three_groups_worsened":all(a>0 for a in vv) if lab=="worse" else all(a<0 for a in vv)}
        if nm=="EPOCH" or len(str(vv[0]))<5 and k in ("ADCS-ADL-MCI","ADAS-Cog13","MMSE"):
           r[nm+"_outcomes"][k]["adjusted_difference_is_compatible_with_displayed_arm_rounding_approx"]=fits_rounded_pairwise(vv,printed)
def risk_cmp(tab):
    events=tab["with_event"]
    ns=tab["N"]
    rates=[F(ev,n) for ev,n in zip(events,ns)]
    dif=[k-rates[-1] for k in rates[:2]]
    pr=[d(a) for a in tab["printed_risk_difference_pp"]]
    def rounded(a): return (100*D(a.numerator)/a.denominator).quantize(D(".01"),rounding=ROUND_HALF_UP)
    return {"event_rates_pct":[float(a*100) for a in rates],
            "drug_minus_placebo_pp":[str(rounded(z)) for z in dif],
            "printed_drug_minus_placebo_pp":[str(z) for z in pr],
            "printed_equals_calculated":[z==rounded(c) for z,c in zip(pr,dif)]}
r["EPOCH_safety_table3"]= {k:risk_cmp(v) for k,v in epoch["table3"].items()}
assert r["EPOCH_safety_table3"]["incident_vasogenic_edema"]["printed_equals_calculated"]==[True,False]
assert all(all(v["printed_equals_calculated"]) for k,v in r["EPOCH_safety_table3"].items() if k!="incident_vasogenic_edema")
r["EPOCH_safety_table3_rounding_audit"]={
  "risk_rows":len(epoch["table3"]),"comparisons":2*len(epoch["table3"]),
  "point_differences_reproduced":sum(sum(v["printed_equals_calculated"]) for v in r["EPOCH_safety_table3"].values())}
eps=epoch["table3"]["incident_vasogenic_edema"]
def fisher(a,n,b,m):
    k=a+b
    def prob(i):return F(comb(n,i)*comb(m,k-i),comb(n+m,k))
    q=prob(a)
    return float(sum(prob(i) for i in range(max(0,k-m),min(n,k)+1) if prob(i)<=q))
r["EPOCH_safety_table3"]["incident_vasogenic_edema"]["ordinary_Fisher_two_sided_each_comparison"]= [
    fisher(eps["with_event"][i],eps["N"][i],eps["with_event"][2],eps["N"][2]) for i in (0,1)]
r["EPOCH_AE_registry_all_cohort_percent_vs_paper_primary_cohort"]={
 "registry_includes_lead_in_12_40_60_PBO":[round(100*ev/n,6) for ev,n in zip(epoch["registry_including_run_in_all_AE_12_40_60_PBO"],epoch["partI_registry_treated_12_40_60_PBO"])],
 "publication_Primary_Cohort_12_40_PBO":r["EPOCH_safety_table3"]["all_AE"]["event_rates_pct"]}
r["biomarker_81_percent_rounding"]={k:{"values":l,"nearest_integer":[int(d(z).quantize(D("1"),rounding=ROUND_HALF_UP)) for z in l],
 "mates_to_81pct":[i for i,z in enumerate(l) if d(z).quantize(D("1"),rounding=ROUND_HALF_UP)==81]} for k,l in epoch["csf_78_week_decline_pct"].items()}
print(dumps(r,ensure_ascii=False,indent=2,allow_nan=False))

