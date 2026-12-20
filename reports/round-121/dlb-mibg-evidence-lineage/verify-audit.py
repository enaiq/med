#!/usr/bin/env python3
"""Audit published study aggregates. Standard library only; offline."""
import json
from fractions import Fraction as F
from math import comb, floor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
X = json.loads((ROOT / "aggregate-inputs.json").read_text(encoding="utf-8"))

def count_grid(printed, n):
    places = len(printed.partition(".")[2])
    center = F(printed)
    half = F(1, 2 * 10**places)
    return [k for k in range(n + 1) if center - half <= F(100*k,n) < center + half]

def integer_percent(printed):
    return floor(F(str(printed)) + F(1,2))

def one(printed, n):
    k, = count_grid(printed, n)
    return k

def pct(a, b):
    return round(float(100 * F(a,b)), 8)

def parse_rates(r, pos, neg):
    tp = one(r["sensitivity"],pos)
    tn = one(r["specificity"],neg)
    return tp, pos - tp, tn, neg - tn

def metrics(cm):
    tp, fn, tn, fp = cm
    return dict(tp=tp, fn=fn, tn=tn, fp=fp, n=sum(cm),
                sensitivity_pct=pct(tp,tp+fn), specificity_pct=pct(tn,tn+fp),
                accuracy_pct=pct(tp+tn,sum(cm)), ppv_pct=pct(tp,tp+fp),
                npv_pct=pct(tn,tn+fn))

def verify_printed(cm, fields):
    tp, fn, tn, fp = cm
    ratios = {"sensitivity":(tp,tp+fn),"specificity":(tn,tn+fp),
              "accuracy":(tp+tn,sum(cm)),"ppv":(tp,tp+fp),"npv":(tn,tn+fn)}
    return {name: ratios[name][0] in count_grid(fields[name],ratios[name][1])
            for name in fields.keys() & ratios.keys()}

def binom_tail(n, lo, hi, p):
    return sum(comb(n,j) * (p**j) * ((1-p)**(n-j)) for j in range(lo,hi+1))

def cp(x, n, alpha=.05):
    def inverse(lo, hi, increasing):
        left, right = 0.0, 1.0
        for _ in range(68):
            midpoint = (left + right)/2
            area = binom_tail(n,lo,hi,midpoint)
            if (area < alpha/2) == increasing:
                left = midpoint
            else:
                right = midpoint
        return (left + right)/2
    bound_lo = 0 if x == 0 else inverse(x,n,True)
    bound_hi = 1 if x == n else inverse(0,x,False)
    return [round(100*bound_lo,8), round(100*bound_hi,8)]

base = X["yoshita_2015"]
a = base["baseline"]
pos, neg = a["probable_dlb"], a["probable_ad"]
assert set(base["severity_groups"]) == {"mild","moderate_severe"}
for col,n in a.items():
    assert sum(group[col] for group in base["severity_groups"].values()) == n
visual = {}
for name, fields in base["visual_table2"].items():
    cm = parse_rates(fields,pos,neg)
    checks = verify_printed(cm,fields)
    assert all(checks.values())
    visual[name] = {"matrix":metrics(cm),"roundtrip_fields":checks}

roi = base["roi_table3_and_results"]
full = parse_rates(roi["all_delayed"],pos,neg)
full_checks = verify_printed(full,roi["all_delayed"])
assert all(full_checks.values()) and roi["all_early"] == roi["all_delayed"]
m = base["severity_groups"]["mild"]
v = base["severity_groups"]["moderate_severe"]
mild = parse_rates(roi["mild_delayed"],m["probable_dlb"],m["probable_ad"])
residual = tuple(x-y for x,y in zip(full,mild))
s = roi["moderate_severe_in_results"]
assert len({f["cutoff"] for f in roi.values()}) == 1
grids_severe = dict(tp=count_grid(s["sensitivity"],v["probable_dlb"]),
                    tn=count_grid(s["specificity"],v["probable_ad"]))
assert grids_severe == {"tp":[],"tn":[25]} and residual == (18,12,26,4)
fig = base["fig4_moderate_severe_delayed"]
word = base["quantitative_wording"]

follow = X["komatsu_2018"]
end = follow["adjudicated_3y"]
assert sum(a.values()) == follow["parent_baseline_n"]
assert sum(end.values()) == follow["complete_3y_n"]
rk = follow["roi_at_baseline_vs_3y"]
end_roc = {k:{"cutoff":rates["cutoff"],
              "matrix":metrics(parse_rates(rates,end["probable_dlb"],end["probable_ad"]))}
           for k,rates in rk.items()}
z = {item["adjudication"]:(item["count"],item["low_HM"]) for item in
     follow["baseline_possible_followup_published_by_yamada_2020"]}
n_prob, low_prob = z["probable_dlb"]
n_poss, low_poss = z["possible_dlb"]
n_other, low_other = z["probable_ad_or_depression"]
subset_n = n_prob+n_poss+n_other
missing = a["possible_dlb"] - subset_n

def follow_control(context):
    return {"matrix":metrics(context),
            "sensitivity_exact95_pct":cp(context[0],context[0]+context[1]),
            "specificity_exact95_pct":cp(context[2],context[2]+context[3])}

comparisons = {
 "probable_at_3y_in_all_followed_possible":follow_control(
        (low_prob,n_prob-low_prob,n_poss+n_other-low_poss-low_other,low_poss+low_other)),
 "probable_at_3y_excluding_still_possible":follow_control(
        (low_prob,n_prob-low_prob,n_other-low_other,low_other)),
 "probable_or_possible_at_3y_vs_other":follow_control(
        (low_prob+low_poss,n_prob+n_poss-low_prob-low_poss,n_other-low_other,low_other))
}
assert comparisons["probable_at_3y_in_all_followed_possible"]["matrix"]["n"] == 10

cite = X["chinese_citations"]
nih = X["nihashi_2020"]
nihashi = {}
for phase, path in nih["modeled_alpha_synuclein_pathology"].items():
    clin = nih["typical_clinical_syndrome"][phase]
    quote = dict(zip(("sensitivity","specificity"),cite["liu_2023_sections_1_3_and_2"]["nihashi"][phase]))
    assert quote == path
    nihashi[phase] = {"quoted_equals_modeled_pathology":quote==path,
                     "modeled_pathology_pct":path,"modeled_typical_syndrome_pct":clin,
                     "syndrome_minus_pathology_percentage_points":{x:clin[x]-path[x] for x in path}}

sh = X["shimizu_2016"]
sh_pos, sh_neg = sh["probable_dlb_n"]+sh["possible_dlb_n"],sh["probable_ad_n"]
sh_rows={}
for k, r in sh["results"].items():
    sh_rows[k]={"tp_candidates_at_printed_n_DLB":count_grid(r["sensitivity"],sh_pos),
                "tn_candidates_at_printed_n_AD":count_grid(r["specificity"],sh_neg)}
sh_grid=[n for n in range(1,sh_neg+1) if all(count_grid(r["specificity"],n) for r in sh["results"].values())]
assert sh_grid == [54]
groups = sh["figure3_results_DLB_groups"]
assert sum(groups.values())==sh_pos
assert groups["both_reduced"]+groups["only_mibg_reduced"]==sh_rows["mibg_delayed"]["tp_candidates_at_printed_n_DLB"][0]
assert groups["both_reduced"]+groups["only_dat_reduced"]==sh_rows["dat_spect"]["tp_candidates_at_printed_n_DLB"][0]
assert all(not row["tn_candidates_at_printed_n_AD"] for row in sh_rows.values())
sh_rebuilt = {k:metrics(parse_rates(r,sh_pos,sh_grid[0])) for k,r in sh["results"].items()}
original_rounded=[integer_percent(sh["results"]["product"][x]) for x in ("sensitivity","specificity")]
short_controls = {
 "2021_guide_69_87_recovers_majority_vote_integer_pct":
      cite["chinese_geriatrics_2021_reference_41"]["all_sensitivity_specificity"]==
      [integer_percent(base["visual_table2"]["majority_vote"][i]) for i in ("sensitivity","specificity")],
 "2021_guide_77_94_recovers_mild_delayed_integer_pct":
      cite["chinese_geriatrics_2021_reference_41"]["mild_sensitivity_specificity"]==
      [integer_percent(roi["mild_delayed"][i]) for i in ("sensitivity","specificity")],
 "2023_review_68_9_89_1_recovers_full_roi_printed_pct":
      cite["liu_2023_sections_1_3_and_2"]["yoshita_all_sensitivity_specificity"]==
      [float(roi["all_delayed"][i]) for i in ("sensitivity","specificity")],
 "2026_guide_10_6_5_recovers_author_aggregate":
      list(cite["chinese_neurology_2026_reference_31"].values())==[subset_n,n_prob,low_prob]
}
assert all(short_controls.values())
out = {
 "source_lineage":{
  "baseline_diagnoses_2015":a,
  "baseline_total":sum(a.values()),
  "baseline_probable_vs_probable_denominator":pos+neg,
  "baseline_possible_share_pct":pct(a["possible_dlb"],sum(a.values())),
  "baseline_possible_stated_in_2023_review":cite["liu_2023_sections_1_3_and_2"]["komatsu_points_described_as_possible_dlb"],
  "difference_2023_label_count":cite["liu_2023_sections_1_3_and_2"]["komatsu_points_described_as_possible_dlb"]-a["possible_dlb"],
  "same_baseline_imaging_3y_complete":follow["complete_3y_n"],
  "same_baseline_imaging_3y_complete_pct":pct(follow["complete_3y_n"],sum(a.values())),
  "final_probable_vs_probable_denominator":end["probable_dlb"]+end["probable_ad"],
  "three_year_roc_by_phase":end_roc,
  "baseline_possible_followed_and_missing":[subset_n,missing],
  "baseline_possible_completion_pct":pct(subset_n,a["possible_dlb"]),
  "known_conversion_among_completed_pct":pct(n_prob,subset_n),
  "full_possible_three_year_conversion_count_bounds":[n_prob,n_prob+missing],
  "full_possible_three_year_conversion_pct_bounds":[pct(n_prob,a["possible_dlb"]),pct(n_prob+missing,a["possible_dlb"])],
  "followed_possible_endpoint_sensitivity":comparisons
 },
 "yoshita_2015":{
  "visual_table2":visual,
  "arithmetic_mean_readers_nonmajority_sensitivity_pct":
      pct(sum(row["matrix"]["tp"] for key,row in visual.items() if key!="majority_vote"),3*pos),
  "table3_early_delayed_rows_match":roi["all_early"]==roi["all_delayed"],
  "table3_all_roi":{"matrix":metrics(full),"roundtrip_fields":full_checks},
  "p9_mild_roi":metrics(mild),
  "p9_moderate_severe_printed_grids":grids_severe,
  "moderate_severe_neighboring_sensitivity_pct":[pct(17,30),pct(18,30)],
  "moderate_severe_if_common_cutpoint":metrics(residual),
  "moderate_severe_printed_minus_conditional_tn":grids_severe["tn"][0]-residual[2],
  "fig4":{"same_printed_auc":fig["auc"],"results_p":fig["results_p"],"caption_p":fig["caption_p"],
          "caption_over_results_p":float(F(fig["caption_p"])/F(fig["results_p"]))},
  "quantitative_p_thresholds":{
   "p_cut":word["declared_alpha"],
   "comparison_under_cut":{name:F(pval)<F(word["declared_alpha"])
       for name,pval in word.items() if name!="declared_alpha"}
  }
 },
 "nihashi_models_and_lius_quote":nihashi,
 "shimizu_2016":{
  "delayed_DAT_and_product_at_printed_denominators":sh_rows,
  "common_n_AD_at_most_print_n":sh_grid,
  "candidate_matrices_under_common_n_AD":sh_rebuilt,
  "CMJ_integer_quote":cite["chinese_medical_journal_2021_reference_8"]["sensitivity_specificity"],
  "primary_product_nearest_integer_pct":original_rounded
 },
 "published_citation_positive_controls":short_controls
}

print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
