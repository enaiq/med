#!/usr/bin/env python3
"""SUPREMO public aggregate checks. All numerical inputs are printed aggregates."""
import argparse, hashlib, json, math, re
from pathlib import Path
from statistics import NormalDist

HERE=Path(__file__).resolve().parent
FIELDS=["mean","lower","upper","n"]


def jread(name):
    return json.loads((HERE/name).read_text(encoding="utf-8"))


def t_survival_abs(x,df):
    logk=(math.lgamma((df+1)/2)-math.lgamma(df/2)-math.log(df*math.pi)/2)
    def pdf(y):
        return math.exp(logk-(df+1)/2*math.log1p(y*y/df))
    n=4096; h=abs(x)/n
    integral=(pdf(0)+pdf(abs(x))+sum((4 if i%2 else 2)*pdf(i*h) for i in range(1,n)))*h/3
    return max(0.,1-2*integral)


def t_975(df):
    lo, hi=0.,5.
    for _ in range(42):
        m=(lo+hi)/2
        if t_survival_abs(m,df)>.05:
            lo=m
        else:
            hi=m
    return (lo+hi)/2


def center_overlap(row, reverse_upper=False):
    m,l,u=row
    if reverse_upper:
        u=-u
    center=(l+u)/2
    # Each displayed input can be within 0.05 of the underlying value.
    c0,c1=center-.05,center+.05
    m0,m1=m-.05,m+.05
    return max(c0,m0)<=min(c1,m1)+1e-12


def percent(n,d):
    return 100*n/d


def compute(v):
    a,b,c,d=v["main"],v["qol2"],v["qol5"],v["cn"]
    assert a["screened"]-a["screened_ineligible"] == sum(a["randomized"]) == 1679
    lost=[sum(i) for i in a["excluded_breakdown"]]
    assert [i-j for i,j in zip(a["randomized"],lost)]==a["analysis_set"]==d["early_article_analysis_count_labeled_as_randomized"]
    assert sum(a["analysis_set"])==1607
    assert sum(a["death_events"])==295 and sum(a["chest_wall_recurrences"])==29
    assert sum(b["randomized"])==a["registered_final_enrolment"]
    assert sum(b["uk_consent"])==sum(c["uk_consent"])==989
    assert sum(b["baseline_returns"])==sum(c["baseline_returns"])==947
    n2=[n-m for n,m in zip(b["uk_consent"],b["baseline_returns"])]
    n5=[n-m for n,m in zip(c["uk_consent"],c["baseline_returns"])]
    num_change_if_only_arm_reassignments=abs(c["baseline_returns"][0]-b["baseline_returns"][0])+abs(n5[0]-n2[0])
    net_loss_global=sum(b["randomized"])-sum(a["randomized"])
    uk_loss=b["uk_eligible"]-c["uk_eligible"]
    rates=[percent(n,m) for n,m in zip(c["year5_returns"],c["year5_eligible"])]
    y5=sum(c["year5_returns"])
    e5=sum(c["year5_eligible"])
    assert y5==620 and e5==832 and round(percent(y5,e5))==c["reported_year5_pct"]
    assert percent(y5,e5)<d["qol_5y_lower_claim_percent"]
    assert round(percent(y5,sum(c["baseline_returns"])))==c["year5_percent_integer_in_report_body"]
    left,right=c["sexual_functioning"],c["sexual_enjoyment"]
    duplicated=[sum(a==b for a,b in zip(j,k)) for j,k in zip(left,right)]
    assert duplicated==[len(FIELDS)]*4
    sexbase=left[0][3]+left[1][3]
    sex5=left[2][3]+left[3][3]
    assert sexbase==c["baseline_report_sexual_item_n"]
    cap=sexbase+sum(c["year1_returns"])+sum(c["year2_returns"])+sex5
    assert cap<c["sex_model_reported_observations"]
    beta,se,df,p=c["year5_sexual_appendix"]
    crit=t_975(df)
    ci=[beta-crit*se,beta+crit*se]
    normal_crit=NormalDist().inv_cdf(.975)
    normal_ci=[beta-normal_crit*se,beta+normal_crit*se]
    assert [round(y,2) for y in normal_ci]==c["year5_sexual_main"][1:3]
    assert [round(y,2) for y in ci]==[-4.0,-.96]
    assert round(t_survival_abs(beta/se,df),4)==p==c["year5_sexual_main"][3]
    assert round(beta,2)==-c["year5_sexual_main"][0]
    u=c["nausea_upper_as_printed"]
    direct=sum(center_overlap(z) for z in u)
    mirror=sum(center_overlap(z,True) for z in u)
    assert (direct,mirror)==(0,6)
    assert all(center_overlap(z) for z in c["nausea_baseline_positive_control"])
    oc=c["chest_wall_scores_by_surgery"][1]
    assert [oc[k] for k in ("effect","lo","hi","p")] == d["qol_surgery_comparison_printed"]
    s,es,ds,ps=c["social_function_control"]
    assert round(t_survival_abs(s/es,ds),4)==ps
    return {
        "flow":{"global_screened_randomized_analyzed":[a["screened"],sum(a["randomized"]),sum(a["analysis_set"])],
                "arm_differences_randomized_to_analyzed":lost,
                "registry_final_prior_report_versus_current_randomized":[a["registered_final_enrolment"],sum(a["randomized"])],
                "control_at_least_and_at_most_in_two_reported_regional_sites":[max(a["control_internal_mammary"],a["control_supraclavicular"]),a["control_internal_mammary"]+a["control_supraclavicular"]],
                "chest_wall_events_pct_by_analysis_arm":[percent(n,m) for n,m in zip(a["chest_wall_recurrences"],a["analysis_set"])]},
        "wave_marginals":{
            "baseline_RT_net_change":c["baseline_returns"][0]-b["baseline_returns"][0],
            "consent_RT_net_change":c["uk_consent"][0]-b["uk_consent"][0],
            "nonresponders_old_new":[n2,n5],
            "min_label_changes_if_same_identities_fixed_baseline_response_and_only_arm_labels_change":num_change_if_only_arm_reassignments,
            "global_randomized_net_loss":net_loss_global,"eligible_uk_net_loss":uk_loss,"difference_in_net_losses":uk_loss-net_loss_global,
            "uk_consent_share_two_publications_percent":[percent(989,b["uk_eligible"]),percent(989,c["uk_eligible"])]},
        "response":{
            "year5_eligible_returns":[y5,e5],
            "year5_percentage_pooled":percent(y5,e5),
            "year5_percentage_by_arm":rates,
            "year5_available_among_initial_qol_responders_pct":percent(y5,sum(c["baseline_returns"])),
            "year5_available_among_UK_eligible_pct":percent(y5,c["uk_eligible"]),
            "year5_available_among_global_randomized_pct":percent(y5,sum(a["randomized"])),
            "year5_at_least_75_percent_requires_count":math.ceil(e5*.75)},
        "forest_contrasts":{
            "axillary_surgery_rows":c["chest_wall_scores_by_surgery"],
            "published_interaction_p":c["chest_wall_surgery_interaction_p"],
            "anc_only_global_qol_and_snb_only_global_qol":[c["global_qol_by_surgery"][i] for i in (0,2)],
            "global_qol_interaction_p":c["qol_surgery_interaction_p"]},
        "appendix":{
            "sexual_summary_matching_fields_per_table_cell":duplicated,
            "sexual_functioning_reported_baseline_year5_n":[sexbase,sex5],
            "observations_if_same_endpoint_all_available_other_visits_cap":cap,
            "printed_model_observations":c["sex_model_reported_observations"],
            "observation_gap_from_cap":c["sex_model_reported_observations"]-cap,
            "year5_vs_year1_signed_estimate_in_author_model":beta,
            "t_df_reconstructed_ci":ci,
            "normal_reconstructed_ci":normal_ci,
            "t_df_reconstructed_p":t_survival_abs(beta/se,df),
            "nausea_centered_printed_and_after_upper_sign_reversal":[direct,mirror],
            "nausea_centered_baseline_controls":sum(center_overlap(z) for z in c["nausea_baseline_positive_control"]),
            "social_function_reconstructed_p_control":t_survival_abs(s/es,ds)}
    }


def compact(s):
    return re.sub(r"\s+","",s).casefold().replace("·",".").replace("−","-")


def verify_pdf(source,b):
    import fitz
    spec=source["pdf_snapshot"]
    if not spec.get("generated_registry_export"):
        assert len(b)==spec["bytes"] and hashlib.sha256(b).hexdigest()==spec["sha256"], source["id"]
    d=fitz.open(stream=b,filetype="pdf")
    checks=spec.get("anchors_by_pdf_page",{})
    for p,aa in checks.items():
        t=compact(d[int(p)-1].get_text())
        for needle in aa:
            assert compact(needle) in t,(source["id"],p,needle)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path,help="Optional independently obtained original public documents; omit for aggregate-only mode")
    a=p.parse_args()
    if a.source_dir:
        for x in jread("sources.json")["sources"]:
            if "pdf_snapshot" in x:
                verify_pdf(x,(a.source_dir/x["pdf_snapshot"]["file"]).read_bytes())
    print(json.dumps(compute(jread("source-values.json")),indent=2,ensure_ascii=False))


if __name__=="__main__":
    main()
