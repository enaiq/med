#!/usr/bin/env python3
"""Reproduce published superficial esophageal-cancer aggregate checks offline."""
import json
import math
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
m = d["meta_li_2026"]
a = d["primary_sources"]

def fmt(x):
    return round(x, 10)

def div(n, k):
    return n / k

def logit_pooled(rows):
    # Independent, univariate DL sensitivity check, not the article's model.
    ys = [math.log(r[5] / r[3]) for r in rows]
    variances = [1 / r[5] + 1 / r[3] for r in rows]
    w = [1 / v for v in variances]
    u = sum(x*y for x, y in zip(w, ys)) / sum(w)
    Q = sum(x*(y-u)**2 for x, y in zip(w, ys))
    C = sum(w) - sum(x*x for x in w) / sum(w)
    tau2 = max(0.0, (Q - (len(rows)-1)) / C)
    wr = [1 / (v+tau2) for v in variances]
    z = sum(x*y for x, y in zip(wr, ys))/sum(wr)
    se = 1/math.sqrt(sum(wr))
    lo, hi = z - 1.959963984540054*se, z + 1.959963984540054*se
    spread = lambda x: 1/(1+math.exp(-x))
    FP = sum(r[3] for r in rows)
    TN = sum(r[5] for r in rows)
    return {"FP": FP, "TN": TN, "micro_Sp": fmt(TN/(TN+FP)), "DL_tau2": fmt(tau2),
            "DL_logit_Sp": fmt(spread(z)), "DL_logit_Sp_95": [fmt(spread(lo)), fmt(spread(hi))]}

def one_vs_rest(x, idx):
    p = sum(r[idx] for r in x)
    n = sum(map(sum, x)) - p
    tp = x[idx][idx]
    fp = sum(x[idx]) - tp
    return (tp, fp, p-tp, n-fp)

def rates(x):
    tp, fp, fn, tn = x
    return [fmt(tp/(tp+fn)), fmt(tn/(tn+fp)), fmt((tp+tn)/sum(x))]

def round_grid(k, n, v):
    # v is scale 1000; include both half-place endpoints.
    return n > 0 and abs(2000*k - 2*n*v) <= n

def ebi_matrices(n, se, sp):
    return [[tp, n-p-tn, p-tp, tn] for p in range(1,n)
            for tp in range(p+1) if round_grid(tp,p,se)
            for tn in range(n-p+1) if round_grid(tn,n-p,sp)]

def reverse_class(r):
    tp,fp,fn,tn = r
    return [tn,fn,fp,tp]

def kappa(g):
    n = sum(map(sum,g))
    p0 = sum(g[j][j] for j in range(3))/n
    pe = sum(sum(g[i])*sum(row[i] for row in g) for i in range(3))/n**2
    return fmt((p0-pe)/(1-pe))

rows = m["table_1_eus"]
s = a["suzuki_2023"]
suz = next(r for r in rows if r[0] == "Suzuki[17]")
ref_path_positive = s["path_class_EP_LPM_MM_SM1_SM2_SM3"][0]
ref_path_negative = sum(s["path_class_EP_LPM_MM_SM1_SM2_SM3"][1:])
candidate_FP = s["lesions"] - sum([suz[2], suz[4], suz[5]])
corrected = [r if r[0] != "Suzuki[17]" else [*r[:3],candidate_FP,*r[4:]] for r in rows]
j = a["zeng_2022"]
me, eus = [j[f"table_2_predicted_row_path_column_{x}"] for x in ["me","eus"]]
n = j["n_lesions"]
ME_acc, EUS_acc = (sum(x[i][i] for i in range(3)) for x in [me,eus])
eus_only = j["results_corrected_by_eus_among_me_wrong"]
both_ok, both_wrong = EUS_acc - eus_only, j["results_me_wrong_count"]-eus_only
me_only = ME_acc - both_ok
disc = eus_only + me_only
pr = min(1,2*sum(math.comb(disc,i) for i in range(min(eus_only,me_only)+1))/2**disc)
cont_p = math.erfc(abs(me_only-eus_only-1)/math.sqrt(2*disc))
zeng_me, zeng_eus = [list(one_vs_rest(x,0)) for x in [me,eus]]
ebi_source = a["ebi_2015"]
ebi = ebi_matrices(ebi_source["n_lesions"],*ebi_source["WLI_then_ME_NBI_deep_Se_Sp_tenths_percent"])
oyama_data = a["oyama_2017"]["exact_depth_from_prose_path_row_predict_col"]
oyama = [oyama_data[0][0],sum(r[0] for r in oyama_data[1:]),sum(oyama_data[0][1:]),
         sum(sum(r[1:]) for r in oyama_data[1:])]
cb = {r["ref"]:r for r in m["modality_rows"]}
BLI_n = sum(cb[i]["n"] for i in m["modality_subgroups_table_3"]["BLI"])
mislabel_n = cb[10]["n"]+cb[12]["n"]
assert s["lesions"] == 403 == ref_path_positive+ref_path_negative
assert candidate_FP == ref_path_negative-suz[5] == 26
assert ref_path_positive == suz[2]+suz[4]
assert sum([both_ok, me_only, eus_only, both_wrong]) == n
assert j["results_me_wrong_count"] == n-ME_acc
assert round(pr,2) == j["printed_overall_p"]
assert zeng_me == m["zeng_me_printed"]["TP_FP_FN_TN"]
assert zeng_eus == next(r[2:] for r in rows if r[0]=="Zeng[8]")
assert [reverse_class(r) for r in ebi] == [cb[10]["TP_FP_FN_TN"]]
assert oyama == cb[12]["TP_FP_FN_TN"]

out = {
 "meta_eus": {
    "sum_of_cells_minus_printed_n": {r[0]:sum(r[2:])-r[1] for r in rows},
    "suzuki_published_and_conditional_EUS_Sp": [fmt(suz[5]/(suz[5]+suz[3])),fmt(suz[5]/ref_path_negative)],
    "suzuki_conditional_FP": candidate_FP,
    "suzuki_abstract_path_EP_LPM_vs_other": [ref_path_positive,ref_path_negative],
    "all_8_printed_cells_sensitivity": logit_pooled(rows),
    "all_8_conditional_FP26_sensitivity": logit_pooled(corrected),
    "seven_without_Suzuki_sensitivity": logit_pooled([r for r in rows if r[0] != "Suzuki[17]"])
 },
 "modality": {
    "Ebi_deep_positive_4cells":ebi,
    "Ebi_EP_LPM_positive_4cells":[reverse_class(r) for r in ebi],
    "Oyama_EP_LPM_positive_4cells":oyama,
    "BLI_labelled_subgroup_nominal_lesion_counts":[mislabel_n,BLI_n],
    "nominal_fraction_from_two_NBI_source_protocols":fmt(mislabel_n/BLI_n)
 },
 "zeng": {
    "ME_and_EUS_3class_number_correct":[ME_acc,EUS_acc],
    "ME_and_EUS_kappa":[kappa(x) for x in [me,eus]],
    "overall_3class_correct_classification_2x2_both_MEonly_EUSonly_neither":[both_ok,me_only,eus_only,both_wrong],
    "overall_exact_two_sided_McNemar_p":fmt(pr),
    "overall_yates_McNemar_p":fmt(cont_p),
    "stratified_Se_Sp_Acc_in_order_EP_LPM_MM_SM1_SM2_SM3":{
        k:[rates(one_vs_rest(x,i)) for i in range(3)] for k,x in (("ME",me),("EUS",eus))},
    "discussion_as_specificity_actual_Se":[rates(one_vs_rest(x,2))[0] for x in (eus,me)],
    "actual_specificity_EUS_ME":[rates(one_vs_rest(x,2))[1] for x in (eus,me)]
 }
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
