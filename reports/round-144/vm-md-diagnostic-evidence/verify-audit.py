#!/usr/bin/env python3
"""Recompute tables and bounds offline from the published aggregate transcriptions."""
import itertools
import json
import math
import pathlib
import statistics
import sys
from fractions import Fraction as F


def ratio(x, n):
    return F(x, n) if n else None


def band(s, trunc=False):
    s = str(s)
    q = F(1, 10 ** len(s.partition(".")[2]))
    h = F(s)
    return (h, h+q) if trunc else (h-q/2, h+q/2)


def fits(x, s, trunc=False):
    lo, hi = band(s, trunc)
    return lo <= x < hi


def possibilities(s, n, trunc=False):
    return [i for i in range(n+1) if fits(F(i,n),s,trunc)]


def binary_groups(x, nx, y, ny):
    m = x+y
    n = nx+ny
    a, b, c, d = x, nx-x, y, ny-y
    chi = F(n*(a*d-b*c)**2, nx*ny*m*(n-m))
    obs = math.comb(m,x)*math.comb(n-m,nx-x)
    nums = (math.comb(m,z)*math.comb(n-m,nx-z)
            for z in range(max(0,nx-(n-m)),min(nx,m)+1))
    return {"pearson_chisq": float(chi), "pearson_p_two_sided": math.erfc(math.sqrt(float(chi)/2)),
            "fisher_p_two_sided": float(F(sum(v for v in nums if v <= obs),math.comb(n,nx)))}


def minimum_sd(n, k, threshold, mean, sample):
    if k == n:
        return None if mean < threshold else 0.
    return (threshold-mean)*math.sqrt(n*k/((n-k)*(n-1)) if sample else k/(n-k))


def t_stats(m1,s1,m2,s2,n1,n2):
    diff = abs(m1-m2)
    v = ((n1-1)*s1*s1+(n2-1)*s2*s2)/(n1+n2-2)
    return [diff/math.sqrt(s1*s1/n1+s2*s2/n2), diff/math.sqrt(v*(1/n1+1/n2))]


def t_with_print_band(vals, n1, n2):
    inputs = vals[:4]
    vals = [t_stats(*corner,n1,n2) for corner in itertools.product(*[
        [x-.005,x+.005] for x in inputs])]
    return {"n_VM_MD":[n1,n2], "nominal_Welch_pooled":t_stats(*inputs,n1,n2),
            "minmax_Welch_pooled":[[min(x),max(x)] for x in zip(*vals)]}


def auc_units(n1,n2,print_auc):
    d = 2*n1*n2
    return {"two_rank_units_denominator":d,"possible_numerators":possibilities(print_auc,d)}


def metrics(tp,tn,pos,neg):
    return [ratio(tp,pos),ratio(tn,neg),ratio(tp+tn,pos+neg),
            ratio(tp,tp+neg-tn),ratio(tn,tn+pos-tp)]


def enumerate_cells(prints,pos,neg):
    return [
        {"TP":tp,"FN":pos-tp,"FP":neg-tn,"TN":tn}
        for tp in range(pos+1) if fits(100*F(tp,pos),prints[0])
        for tn in range(neg+1) if fits(100*F(tn,neg),prints[1])
        if all(x is not None and fits(100*x,s) for x,s in zip(metrics(tp,tn,pos,neg),prints))]


def chi_sf(x, k):
    """Upper chi-square tail via the integer/half-integer Gamma recurrence."""
    z = x/2
    if k % 2:
        a, q = .5, math.erfc(math.sqrt(z))
    else:
        a, q = 1., math.exp(-z)
    while a < k/2:
        q += math.exp(a*math.log(z)-z-math.lgamma(a+1))
        a += 1
    return q


def analyze(d):
    c, m = d["chinagp"], d["mdpi"]
    vm, md = c["HST_positive_VM_MD"]
    r1,r2 = c["table4_reduced_VM_MD"]
    k1,k2 = c["table4_TSI_ge60_of_reduced_VM_MD"]
    a,b = c["table4_vertical_VM_MD"]
    h1,h2 = c["table1_2_hearing_loss_VM_MD"]
    cs = {
        "eye_type":binary_groups(a,vm,b,md),
        "hearing_loss_positive_control":binary_groups(h1,vm,h2,md),
        "any_reduction":binary_groups(r1,vm,r2,md),
        "threshold_60_among_reduced_positive_control":binary_groups(k1,r1,k2,r2),
        "HST_selected_counts":[vm+md,sum(c["full_VM_MD"])],
    }
    mu1,mu2 = c["table4_TSI_means_VM_MD"]
    s1,s2 = c["table4_TSI_sd_VM_MD"]
    cut = c["threshold_table_percent"]
    cs["dispersion_bounds"] = [
        {"n":n,"target_k":k1,"min_nominal_sample_sd":minimum_sd(n,k1,cut,mu1,True),
         "min_population_sd_at_rounded_high_mean":minimum_sd(n,k1,cut,mu1+.005,False),
         "at_most_k_at_rounded_high_mean_sd":
             {f:max(k for k in range(n) if minimum_sd(n,k,cut,mu1+.005,f=="sample")<=s1+.005)
                for f in ["sample","population"]}}
        for n in sorted({r1,vm})]
    stages = [["TSI",[mu1,s1,mu2,s2,c["table4_TSI_t"]]],
              ["SPV_before",c["table4_before_mean_sd_t"]],
              ["SPV_after",c["table4_after_mean_sd_t"]]]
    cs["t_comparisons"] = {
        nm:{"published_t":row[4],
            "comparisons":[t_with_print_band(row,n,md) for n in sorted({r1,vm})]}
        for nm,row in stages}
    se,sp,ac = c["roc_printed_ratio_Se_Sp_AUC"]
    cs["ROC_rate_integer_rounding"] = [
        {"positive_class":pos,"n_positive":np,"n_negative":nn,
         "nearest_TP":possibilities(se,np),"nearest_TN":possibilities(sp,nn),
         "truncated_TP":possibilities(se,np,True),"truncated_TN":possibilities(sp,nn,True)}
        for pos,np,nn in [("VM",vm,md),("MD",md,vm)]]
    cs["ROC_alternative_VM_denominator_nearest_TP_TN"] = [
        [n,possibilities(se,n),possibilities(sp,md)] for n in sorted({r1,vm-a})]
    assert c["threshold_roc_proportion"]*100>cut
    cs["ROC_monotonic_conditional_upper_bounds"] = {
        "VM_positive_low_TSI_upper_TN":k2, "VM_positive_high_TSI_upper_TP":k1+vm-r1}
    cs["AUC_half_tied_rank_grid"] = [auc_units(n,md,ac) for n in sorted({r1,vm})]

    vm,md = m["development_VM_MD"]
    ms = {}
    for name in ["attack_frequency","phonophobia","ECochG","HST","o_VEMP","horizontal_gain","diagnostic_model"]:
        ms[name] = enumerate_cells(m[f"table4_{name}_pcts"],md,vm)
    ms["table2_nearest_positive_counts_VM_MD"] = {
        name:[[k for k in range(n+1) if fits(100*F(k,n),s)]
              for n,s in zip([vm,md],m[f"table2_{name}_VM_MD_pct"])]
        for name in ["phonophobia","ECochG","o_VEMP"]}
    ms["table2_horizontal_gain_nearest_possible_cells_VM_MD"] = [
        [[k for k in range(n+1) if fits(100*F(k,n),s)] for s in prints]
        for n,prints in zip([vm,md],m["table2_horizontal_gain_VM_MD_pcts"])]
    cells_md = [(k,n) for n in range(1,md+1) for k in range(n+1)
                if fits(100*F(k,n),m["table2_HST_VM_MD_pct"][1])]
    ms["table2_HST_MD_max_abnormal_count_at_n_at_most_110"] = max(k for k,n in cells_md)
    se,sp,acc,_,_ = list(map(band,m["table4_diagnostic_model_pcts"]))
    ms["model_accuracy_bound_in_pp"] = {
        "minimum_possible_printed_accuracy":float(acc[0]),
        "supremum_from_sensitivity_and_specificity":float(max(se[1],sp[1])),
        "minimum_gap":float(acc[0]-max(se[1],sp[1])),
        "equal_prevalence_nominal_accuracy":(float(m["table4_diagnostic_model_pcts"][0])+float(m["table4_diagnostic_model_pcts"][1]))/2}
    beta,sd,w,p,odds,l,u = m["table3_HST"]
    z = statistics.NormalDist().inv_cdf(.975)
    ms["Wald"] = {"printed_P":p,"P_df1":chi_sf(w,1),
        "exp_beta":math.exp(beta),"CI95_nominal":[math.exp(beta-z*sd),math.exp(beta+z*sd)],
        "CI_upper_rounding_range":[math.exp(beta-.0005+z*(sd-.0005)),math.exp(beta+.0005+z*(sd+.0005))],
        "neighbor_printed_and_expected_P":[[name,p0,chi_sf(w0,1)] for name,w0,p0 in m["table3_adjacent_Wald_p"]]}
    ms["HL_conditional_standard_chi_square"] = []
    for x,p in m["section37_HL_model_and_validation"]:
        brackets = [{"df":k,"nominal":chi_sf(x,k),"min_max":[chi_sf(x+.0005,k),chi_sf(x-.0005,k)]}
                    for k in range(1,30)]
        lo_candidates = [q for q in brackets if q["min_max"][1]<p-.0005]
        hi_candidates = [q for q in brackets if q["min_max"][0]>=p+.0005]
        df_match = [q["df"] for q in brackets if q not in lo_candidates and q not in hi_candidates]
        assert lo_candidates and hi_candidates
        ms["HL_conditional_standard_chi_square"].append(
            {"published_chi_square":x,"published_P":p,"nearest_below":lo_candidates[-1],
             "nearest_above":hi_candidates[0],"df_allowing_rounding":df_match,
             "tail_monotone_in_positive_integer_df":True})
    return {"chinagp":cs,"mdpi":ms}


def stable_precision(x):
    """Retain thirteen significant digits for reproducible JSON across math libraries."""
    if isinstance(x, float):
        return float(format(x, ".13g"))
    if isinstance(x, dict):
        return {k: stable_precision(v) for k,v in x.items()}
    if isinstance(x, list):
        return [stable_precision(v) for v in x]
    return x


def main():
    if "--stdin" in sys.argv:
        data = json.load(sys.stdin)
    else:
        data = json.loads(pathlib.Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    result = analyze(data)
    a,b = result["chinagp"], result["mdpi"]
    assert round(a["eye_type"]["fisher_p_two_sided"],3) == data["chinagp"]["table4_reported_eye_type_chisq_p"][1]
    assert round(a["hearing_loss_positive_control"]["pearson_chisq"],3) == data["chinagp"]["table4_reported_eye_type_chisq_p"][0]
    assert round(a["threshold_60_among_reduced_positive_control"]["pearson_chisq"],3) == data["chinagp"]["table4_reported_near_reduced_chisq"]
    assert b["HST"] == [{"TP":64,"FN":46,"FP":16,"TN":94}]
    assert b["phonophobia"] == [{"TP":95,"FN":15,"FP":25,"TN":85}]
    assert b["ECochG"] == [{"TP":89,"FN":21,"FP":14,"TN":96}]
    assert b["o_VEMP"] == [{"TP":98,"FN":12,"FP":54,"TN":56}]
    assert b["attack_frequency"] == [{"TP":78,"FN":32,"FP":16,"TN":94}]
    assert b["horizontal_gain"] == [{"TP":102,"FN":8,"FP":14,"TN":96}]
    assert b["diagnostic_model"] == []
    print(json.dumps(stable_precision(result),sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
