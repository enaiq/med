"""Recompute the trial-label, effect and event-containment audit from aggregate inputs."""
from decimal import Decimal as D, ROUND_HALF_UP
import json
from pathlib import Path

p=Path(__file__).resolve().parent
i=json.loads((p/"inputs.json").read_bytes())
def rate(n,d,places=".1"):
    return str((D(n)*100/D(d)).quantize(D(places),rounding=ROUND_HALF_UP))
def candidates(n,printed):
    y=D(printed)
    return [k for k in range(n+1) if D(rate(k,n))==y]

trial={}
for k in ("EMERGE","ENGAGE"):
    t=i[k]; vals=list(map(D,t["CDRSB_adjusted_change_78"]))
    assert sum(t["dosed_arms"])==t["randomized_and_dosed"]
    trial[k]={
        "randomized_minus_dosed":t["randomized"]-t["randomized_and_dosed"],
        "CDRSB_contrast_from_printed_means":[str(z-vals[0]) for z in vals[1:]],
        "reported_registry_minus_FDA_effect":[str(D(r["point"])-D(f["point"])) for r,f in zip(t["registry_CDRSB"],t["FDA_CDRSB"])],
        "printed_registry_CI_matches_FDA":[r["ci"]==f["ci"] for r,f in zip(t["registry_CDRSB"],t["FDA_CDRSB"])],
        "printed_registry_P_matches_FDA":[r["p"]==f["p"] for r,f in zip(t["registry_CDRSB"],t["FDA_CDRSB"])],
        "prespecified_interim_CDRSB_pct":t["prespecified_interim_pct_treatment_minus_placebo"],
        "final_CDRSB_pct":t["final_pct_treatment_minus_placebo"]
    }
    for j,(d,a) in enumerate(zip(t["FDA_CDRSB"],trial[k]["CDRSB_contrast_from_printed_means"])):
        assert abs(D(d["point"])-D(a))<=D(".011"),(k,j,d,a)

t=i["ENGAGE"]
assert t["registry_CDRSB"][0]["point"]==t["FDA_CDRSB"][0]["ci"][1]
assert D(t["registry_CDRSB"][0]["point"])>0>D(t["FDA_CDRSB"][0]["point"])
assert trial["ENGAGE"]["CDRSB_contrast_from_printed_means"]==["-0.18","0.03"]
assert trial["ENGAGE"]["printed_registry_CI_matches_FDA"]==[False,True]
assert trial["EMERGE"]["printed_registry_CI_matches_FDA"]==[True,True]
assert all(all(t["printed_registry_P_matches_FDA"]) for t in trial.values())

a=i["ARIA_source_table_1"]
c,n=a["APOE_4_carriers"],a["APOE_4_noncarriers"]
for k in ("MRI_n","ARIA_E_n","microhemorrhage_n"):
    assert [x+y for x,y in zip(c[k],n[k])]==a[k]
def nc(q,k):
    d=sum(n["MRI_n"][j] for j in q)
    u=sum(n[k][j] for j in q)
    return [u,d,rate(u,d)]
bounds={label: nc(cols,"microhemorrhage_n") for label,cols in (("placebo",[0]),("high_dose",[3]),("all_active",[1,2,3]))}
cn=i["Chinese_psychiatry_2024"]["reported_APOE_4_noncarrier_ARIA_H"]
assert D(bounds["placebo"][-1])>D(cn["placebo"])
assert all(D(bounds[z][-1])>D(cn["treatment"]) for z in ("high_dose","all_active"))
sides={"placebo":nc([0],"superficial_siderosis_n"),"high_dose":nc([3],"superficial_siderosis_n")}
rounding={z:candidates(bounds[z][1],cn["placebo" if z=="placebo" else "treatment"]) for z in ("placebo","high_dose","all_active")}
gen={}
for label,h in (("carrier",c),("noncarrier",n)):
    f,g=sum(h["ARIA_E_n"][1:]),sum(h["MRI_n"][1:])
    gen[label]={"all_active_ARIA_E":[f,g,rate(f,g)],"high_dose_ARIA_E":[h["ARIA_E_n"][-1],h["MRI_n"][-1],rate(h["ARIA_E_n"][-1],h["MRI_n"][-1])]}
    assert gen[label]["high_dose_ARIA_E"][-1]==i["Chinese_psychiatry_2024"]["reported_ARIA_E_explicitly_called_treatment_group"][label]
assert a["paper_running_text_high_at_least_one_events_n"]==a["recurrent_ARIA_E_n"][-1]
assert a["ARIA_E_n"][-1]-a["recurrent_ARIA_E_n"][-1]==253
summary = {
    "trials":trial,
    "ENGAGE_registry_low_point_is_FDA_reference_upper_CI":True,
    "pooled_randomized_and_dosed":sum(i[j]["randomized_and_dosed"] for j in ("EMERGE","ENGAGE")),
    "pooled_MRI_eligible_n":sum(a["MRI_n"]),
    "EMERGE_registry_MMSE_nominal_p":i["EMERGE"]["high_MMSE_point_and_p"][1],
    "PET_source_week":78,"PET_source_group_contrast":[i[j]["high_PET_SUVR_between_arm_78w"] for j in ("EMERGE","ENGAGE")],
    "ARIA_H_noncarrier_minimum_from_microhemorrhage":bounds,
    "ARIA_H_noncarrier_additional_minimum_from_siderosis":sides,
    "ARIA_H_noncarrier_chinese_integer_numerators_under_same_denominators":rounding,
    "ARIA_E_risk_high_arm_vs_all_active":gen,
    "ARIA_E_all_participants_per_arm": [rate(n,d) for n,d in zip(a["ARIA_E_n"],a["MRI_n"])],
    "any_ARIA_all_participants_per_arm": [rate(n,d) for n,d in zip(a["any_ARIA_n"],a["MRI_n"])],
    "JAMA_high_dose_ARIA_E": {
        "at_least_one_from_table":[a["ARIA_E_n"][-1],a["MRI_n"][-1],rate(a["ARIA_E_n"][-1],a["MRI_n"][-1])],
        "recurrent_from_table":[a["recurrent_ARIA_E_n"][-1],a["MRI_n"][-1],rate(a["recurrent_ARIA_E_n"][-1],a["MRI_n"][-1])],
        "recurrent_among_those_with_ARIA_E_pct":rate(a["recurrent_ARIA_E_n"][-1],a["ARIA_E_n"][-1]),
        "count_gap":a["ARIA_E_n"][-1]-a["recurrent_ARIA_E_n"][-1],
        "percentage_point_gap":rate(a["ARIA_E_n"][-1]-a["recurrent_ARIA_E_n"][-1],a["MRI_n"][-1])
    }
}
print(json.dumps(summary,ensure_ascii=False,indent=2))
