#!/usr/bin/env python3
"""Recompute public aggregate discrepancies, offline, using Python standard library."""
import json
from pathlib import Path
from math import comb, erfc, sqrt
from fractions import Fraction
from decimal import Decimal

p = Path(__file__).parent
d = json.loads((p / "source-values.json").read_text(encoding="utf8"))

def diff(xs):
    return float(Decimal(str(xs[0]))-Decimal(str(xs[1])))

def between_rates(xs):
    a,b=xs
    return round(100*(a[0]/a[1]-b[0]/b[1]),8)

def fisher(counts):
    (a,n),(b,m)=counts
    successes=a+b
    denom=comb(n+m,successes)
    w=lambda x:comb(n,x)*comb(m,successes-x)
    obs=w(a)
    return float(Fraction(sum(w(x) for x in range(max(0,successes-m),min(n,successes)+1) if w(x)<=obs),denom))

def ranks(counts):
    xs,ys=counts
    n,m=sum(xs),sum(ys)
    t=n+m
    total_rank_x=0
    seen=0
    tie=0
    for a,b in zip(xs,ys):
        k=a+b
        total_rank_x+=a*(seen+(k+1)/2)
        tie+=k**3-k
        seen+=k
    ux=total_rank_x-n*(n+1)/2
    var=n*m/12*(t+1-tie/(t*(t-1)))
    z=(ux-n*m/2)/sqrt(var)
    return {"n":[n,m],"U_for_second_group":n*m-ux,"sigma":round(sqrt(var),9),
            "absolute_z":round(abs(z),9),"p_two_sided_without_continuity":round(erfc(abs(z)/sqrt(2)),9)}

pan=d["pan"]; ea=d["eau"]; dr=d["dutch"]; rt=d["rt01"]
pr=d["prog"]; md=d["md"]; rr=d["rtog"]; pa=d["pace"]; hy=d["hypo"]; ha=d["han"]
ns,nt=ha["matched_control_treatment"]
complement=[float(Decimal(100)-Decimal(str(y))) for y in md["failure"]]
egu=ranks(ha["ordinal_gu"]); egi=ranks(ha["ordinal_gi"])
a={
    "dutch_n_source_fingerprint":{
        "published_domestic_minus_dutch":pan["dutch"]["n"]-dr["n"],
        "UK_randomized":sum(rt["randomized_escalated_standard"]),
        "UK_registered_minus_randomized":rt["registered"]-sum(rt["randomized_escalated_standard"]),
        "EAU_table_two_trial_n":[ea["dutch_n"],ea["rt01_n"]],
        "follow_up_and_10y_dutch_match":all(pan["dutch"][k]==dr[k] for k in ("median_months","failure_free_pct","p")),
    },
    "PROG_and_MD":{
        "risk_total":sum(pr["risk_counts_low_intermediate_high_unknown"]),
        "joint_low_risk_pct":round(100*pr["risk_counts_low_intermediate_high_unknown"][0]/pan["prog"]["n"],8),
        "domestic_percent_minus_joint":round(pan["prog"]["low_risk_pct"]-100*pr["risk_counts_low_intermediate_high_unknown"][0]/pan["prog"]["n"],8),
        "Gleason_only_minus_joint":round(pr["early_gleason_at_most_six_pct"]-100*pr["risk_counts_low_intermediate_high_unknown"][0]/pan["prog"]["n"],8),
        "all_BF_rounded_matches":list(map(round,pr["all_bf_pct"]))==pan["prog"]["overall"],
        "low_risk_BF_rounded_matches":list(map(round,pr["low_risk_bf_pct"]))==pan["prog"]["low_risk"],
        "median_follow_up_years_2011_2019_domestic":[md["kuban_followup_years"],md["pasalic_followup_years"],pan["md"]["followup_median_years"]],
        "complement_of_15y_cumulative_failure":complement,
        "complement_and_DM_and_DSM_same":complement==pan["md"]["fff"] and md["dm"]==pan["md"]["dm"] and md["dsm"]==pan["md"]["dsm"],
        "domestic_EAU_and_2019_disease_death_P":[pan["md"]["dsm_p"],ea["md_dsm_p"],md["dsm_p"]],
        "GETUG_all_3_fields_match":all(pan["getug"][k]==d["getug"][k] for k in ("n","followup_months","bf_pct")),
    },
    "RTOG":
    {
        "randomized_count_confirmed":sum(rr["later_total_assigned_high_standard"])==rr["n_randomized"]==pan["rtog"]["n"],
        "eligible_count_confirmed":sum(rr["later_eligible_high_standard"])==rr["n_analyzed"],
        "abstract_arm_counts_reverse":list(reversed(rr["abstract_high_standard"]))==rr["table_high_standard"]==rr["later_eligible_high_standard"],
        "abstract_matches_four_8y_cells":[rr["abstract_standard"],rr["abstract_high"]]==[[rr["astro_standard_high"]["8"][i],rr["phoenix_standard_high"]["8"][i]] for i in range(2)],
        "domestic_8y_BF_DM_match":pan["rtog"]["bf"]==rr["astro_standard_high"]["8"] and pan["rtog"]["dm"]==rr["dm_eight_standard_high"],
    },
    "PACE_HYPO":
    {
        "PACE_Han_minus_and_original": [diff(pa["han_intro_sb_vs_control"]),diff(pa["published_sb_vs_control"])],
        "PACE_original_gu_cumulative_difference":diff(pa["gu_cumulative_pct"]),
        "PACE_gu_year5_point_difference":between_rates(pa["gu_point_year5"]),
        "PACE_early_final_follow_up_in_months":pa["median_fu_months_early_final"],
        "PACE_total_randomized":sum(pa["randomized_sb_vs_control"]),
        "PACE_noninferiority_upper_HR_under_threshold":pa["hr90ci"][1]<pa["hr_limit"],
        "HYPO_randomized_and_PP":[sum(hy["randomized_ultra_conventional"]),sum(hy["per_protocol_ultra_conventional"])],
        "HYPO_gu_fisher_pp_1y":round(fisher(hy["gu_one_year"]),9),
        "HYPO_gu_1y_difference_pp":between_rates(hy["gu_one_year"]),
        "HYPO_gu_fisher_pp_5y":round(fisher(hy["gu_five_year"]),9)
    },
    "Han_matching_and_positive_controls":{
        "observed_matched_controls_per_treatment":ns/nt,
        "strict_two_controls_minus_reported_controls":ha["target_no_reuse_ratio"]*nt-ns,
        "one_or_two_unique_control_set_counts":[[n,nt-n] for n in range(nt+1) if n+2*(nt-n)==ns],
        "GU":egu,"GI":egi,
    },
}
assert a["dutch_n_source_fingerprint"]["published_domestic_minus_dutch"]==179
assert a["dutch_n_source_fingerprint"]["UK_randomized"]==843
assert a["dutch_n_source_fingerprint"]["follow_up_and_10y_dutch_match"]
assert a["PROG_and_MD"]["risk_total"]==393 and a["PROG_and_MD"]["complement_and_DM_and_DSM_same"]
assert [round(a["PACE_HYPO"]["HYPO_gu_fisher_pp_1y"],4),a["PACE_HYPO"]["HYPO_gu_fisher_pp_5y"]]==[hy["gu_one_year_p"],hy["gu_five_year_p"]]
assert [round(egu["p_two_sided_without_continuity"],3),round(egi["p_two_sided_without_continuity"],3)]==[ha["p_gu"],ha["p_gi"]]
assert all(a["RTOG"].values())
print(json.dumps(a,ensure_ascii=False,sort_keys=True,indent=2))
