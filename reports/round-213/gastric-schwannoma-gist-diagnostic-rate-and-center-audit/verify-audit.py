"""Reproduce the text/table audit from published aggregate inputs."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "aggregate-inputs.json").read_text(encoding="utf-8"))

def band(text):
    digits = len(text.partition(".")[2])
    middle, half = F(text) / 100, F(1, 200 * 10**digits)
    return (middle - half, middle + half)

def accept(x, b):
    return x is not None and b[0] <= x <= b[1]

def pct(x):
    return round(float(x)*100, 9)

def interval(x):
    return [pct(v) for v in x]

def ratios(tp, tn, p, n):
    fn, fp = p-tp, n-tn
    return {
        "Acc": F(tp+tn,p+n), "Se": F(tp,p), "Sp": F(tn,n),
        "PPV": F(tp,tp+fp) if tp+fp else None,
        "NPV": F(tn,tn+fn) if tn+fn else None
    }

def fit(group, reverse=False):
    p, n = (group["GST"],group["GS"]) if reverse else (group["GS"],group["GST"])
    assert p+n == group["stated_all"]
    d = {name:band(value) for name, value in group["printed_percent"].items()}
    all5, subset, correct_budget = [], [], []
    for tn in range(n+1):
        for tp in range(p+1):
            if not accept(F(tp+tn,p+n),d["Acc"]):
                continue
            correct_budget.append(tp+tn)
            z = ratios(tp,tn,p,n)
            if not all(accept(z[k],d[k]) for k in ("Acc","PPV","NPV")):
                continue
            record = {
                "TP_FN_TN_FP":[tp,p-tp,tn,n-tn],
                "metrics_percent":{k:pct(v) for k,v in z.items()}
            }
            subset.append(record)
            if accept(z["Se"],d["Se"]) and accept(z["Sp"],d["Sp"]):
                all5.append(record)
    p_lo = [x for x in range(p+1) if accept(F(x,p),d["Se"])]
    n_lo = [y for y in range(n+1) if accept(F(y,n),d["Sp"])]
    fitted_acc_band = [
        (p * d["Se"][i] + n * d["Sp"][i])/(p+n) for i in (0,1)
    ]
    return {
        "class_denominators": [p,n],
        "matching_all_five": all5,
        "matching_acc_ppv_npv": subset,
        "per_rate_integer_sensitivity_numerators":p_lo,
        "per_rate_integer_specificity_numerators":n_lo,
        "correct_count_required_by_published_accuracy_alone":sorted(set(correct_budget)),
        "accuracy_bound_implied_by_published_Se_Sp_at_this_case_mix_percent": interval(fitted_acc_band)
    }

def weighted_identity(group):
    g = {name:band(value) for name,value in group["printed_percent"].items()}
    # Accuracy in any shared (including commonly weighted) two-class table
    # is a convex combination of sensitivity and specificity.
    lower = min(g["Se"][0],g["Sp"][0])
    upper = max(g["Se"][1],g["Sp"][1])
    def pr(odds):
        return odds/(1+odds)
    def pp(se,sp,q):
        return pr(q*(1-sp)/(se*(1-q)))
    def nn(se,sp,r):
        return pr(sp*(1-r)/(r*(1-se)))
    from_ppv = [pp(se,sp,q) for se,sp,q in product(g["Se"],g["Sp"],g["PPV"])]
    from_npv = [nn(se,sp,r) for se,sp,r in product(g["Se"],g["Sp"],g["NPV"])]
    assert max(from_ppv) < min(from_npv)
    return {
        "accuracy_bound_implied_by_Se_Sp_any_case_mix_percent": interval([lower,upper]),
        "printed_accuracy_display_band_percent": interval(g["Acc"]),
        "minimum_gap_percentage_points": pct(lower-g["Acc"][1]),
        "case_fraction_from_PPV_percent": interval([min(from_ppv),max(from_ppv)]),
        "case_fraction_from_NPV_percent": interval([min(from_npv),max(from_npv)])
    }

def site_crosswalk():
    q, z = DATA["mao_centers"], DATA["cited_zhang"]
    meth, res = set(q["methods_labels"]), set(q["results_labels_and_counts"])
    counts = q["results_labels_and_counts"]
    assert sum(counts.values()) == q["reported_total"]
    return {
        "listed_only_in_methods":sorted(meth-res),
        "listed_only_in_results":sorted(res-meth),
        "result_center_sum":sum(counts.values()),
        "result_center_percent":{city:pct(F(n,q["reported_total"])) for city,n in counts.items()},
        "same_printed_approval_number_as_cited_study":q["protocol"]==z["protocol"],
        "date_window_containment":q["period_year_month"][0] <= z["period_year_month"][0] <= z["period_year_month"][1] <= q["period_year_month"][1],
        "maximum_possible_intersection_at_shared_named_center_if_person_as_unit":min(z["centers_n"]["浙江省同德医院"],counts["浙江省同德医院"]),
        "minimum_cited_study_units_outside_180_at_shared_named_center_under_that_unit":max(0,z["centers_n"]["浙江省同德医院"]-counts["浙江省同德医院"])
    }

def adult_crosswalk():
    f=DATA["frontiers_adult"]
    assert all(f[k]["GS"]["n"]+f[k]["GIST"]["n"]==f[k]["n"] for k in ("training","external"))
    age_min=min(f[k][g]["age_range"][0] for k,g in product(("training","external"),("GS","GIST")))
    age_diff=F(f["external"]["GS"]["mean_age"])-F(f["external"]["GIST"]["mean_age"])
    assert age_min==30 and age_diff==F("-8.64")
    assert f["training"]["screening_n"]-sum(f["training"]["printed_exclusion_counts"])==f["training"]["n"]
    return {
        "age_minimum_over_all_four_strata_years":age_min,
        "training_external_patient_counts":[f["training"]["n"],f["external"]["n"]],
        "training_center_screened_and_excluded_and_retained":[f["training"]["screening_n"],sum(f["training"]["printed_exclusion_counts"]),f["training"]["n"]],
        "external_mean_age_first_minus_second_years":float(age_diff),
        "same_first_center_case_count_reported_as_test_in_abstract_and_training_in_text":f["training"]["GS"]["n"]
    }

def main():
    lg, sm = (DATA["diagnostic_groups"][k] for k in ("large","small"))
    l, lr, s, sr = fit(lg),fit(lg,True),fit(sm),fit(sm,True)
    assert [a["TP_FN_TN_FP"] for a in l["matching_all_five"]] == [[12,1,157,7]]
    assert not lr["matching_all_five"]
    assert [a["TP_FN_TN_FP"] for a in s["matching_acc_ppv_npv"]] == [[74,15,251,78]]
    assert not s["matching_all_five"] and not sr["matching_acc_ppv_npv"]
    assert not s["per_rate_integer_sensitivity_numerators"] and not s["per_rate_integer_specificity_numerators"]
    print(json.dumps({
      "small_GS_positive":s,"small_GST_positive":sr,
      "large_GS_positive":l,"large_GST_positive":lr,
      "same_point_small_group_without_fixed_sizes":weighted_identity(sm),
      "published_site_labels_and_direct_citation":site_crosswalk(),
      "adult_frontiers_checks":adult_crosswalk()
    },ensure_ascii=False,indent=2,sort_keys=True))

if __name__ == "__main__":
    main()
