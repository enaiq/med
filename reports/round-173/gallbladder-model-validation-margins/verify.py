#!/usr/bin/env python3
"""Rebuild public aggregate checks without network packages or patient data."""
from fractions import Fraction as Q
from itertools import product
from json import dumps
from math import erfc, log, sqrt
from pathlib import Path
from statistics import NormalDist
from sys import argv

def dec(v):
    return Q(str(v))

def rounded(q, quantum):
    """Nearest display unit, half upward."""
    return (q / quantum + Q(1, 2)).__floor__()

def close(q, printed, quantum):
    return rounded(q, quantum) == rounded(dec(printed), quantum)

def numeric(q):
    return round(float(q), 12)

prob1 = Q(1, 1000)
prob2 = Q(1, 10000)
z95 = NormalDist().inv_cdf(.975)

# Liu et al., Table 4: arm, model, pathologic margins, two correct counts,
# literal accuracy fraction/percent, and full AUC with its limits.
rows = [
    ("train", "ct", 98, 111, 57, 84, 141, 209, "67.5", "0.669", "0.595", "0.743"),
    ("train", "rad", 98, 111, 80, 67, 147, 209, "70.3", "0.774", "0.712", "0.836"),
    ("train", "clinical", 98, 111, 75, 76, 151, 209, "72.2", "0.779", "0.715", "0.842"),
    ("train", "combined", 98, 111, 85, 75, 160, 209, "78.0", "0.851", "0.801", "0.901"),
    ("internal", "ct", 15, 32, 6, 23, 29, 47, "61.7", "0.559", "0.379", "0.739"),
    ("internal", "rad", 15, 32, 12, 30, 42, 47, "89.4", "0.763", "0.668", "0.857"),
    ("internal", "clinical", 15, 32, 12, 18, 30, 47, "68.1", "0.731", "0.631", "0.832"),
    ("internal", "combined", 15, 32, 11, 32, 77, 97, "91.5", "0.819", "0.645", "0.993"),
    ("external", "ct", 47, 50, 26, 42, 68, 97, "70.1", "0.697", "0.590", "0.803"),
    ("external", "rad", 47, 50, 27, 42, 69, 97, "71.1", "0.763", "0.668", "0.857"),
    ("external", "clinical", 47, 50, 37, 31, 68, 97, "70.1", "0.731", "0.631", "0.832"),
    ("external", "combined", 47, 50, 37, 40, 77, 97, "79.4", "0.824", "0.741", "0.908"),
]

def auc_variance_bound(m, n, tp, tn, n2wins):
    # Pos/neg threshold partitions. x = high positive vs high negative wins;
    # y = low positive vs low negative wins. Relax both to real counts.
    fn, fp = m - tp, n - tn
    assert min(fn, fp, tp, tn) > 0
    w = Q(n2wins, 2)
    k = w - tp * tn
    xlo, xhi = max(Q(0), k-fn*tn), min(Q(tp*fp), k)
    if xlo > xhi:
        return None
    # Unnormalized placement-mean differences: rows e+fx, columns g+hx.
    e, f = tn-k/fn, Q(1, tp)+Q(1, fn)
    g, h = tp+k/tn, -Q(1, tn)-Q(1, fp)
    c = Q(tp*fn, m*m*(m-1)*n*n)
    d = Q(tn*fp, n*n*(n-1)*m*m)
    xstar = min(xhi, max(xlo, -(c*e*f+d*g*h)/(c*f*f+d*h*h)))
    return c*(e+f*xstar)**2+d*(g+h*xstar)**2, xstar

def delong(arm, model):
    _, _, m, n, tp, tn, _, _, _, a, l, u = next(r for r in rows if r[:2] == (arm, model))
    feasible = []
    for j in range(2*m*n+1):
        if close(Q(j, 2*m*n), a, prob1):
            result = auc_variance_bound(m, n, tp, tn, j)
            if result is not None:
                v, x = result
                feasible.append({"twice_pair_wins": j, "minimum_variance": numeric(v),
                    "minimum_SE": numeric(sqrt(v)), "min_at_relaxed_high_wins": numeric(x)})
    se_max = (dec(u)-dec(l)+prob1)/(2*z95)
    return {"cohort":arm,"model":model,"pair_count":m*n,
        "cross_threshold_wins":tp*tn,"grid_and_bound":feasible,
        "SE_lower":min(x["minimum_SE"] for x in feasible),
        "SE_max_from_rounded_full_width":numeric(se_max)}

def ngrid(n, value, quantum=prob2):
    return [i for i in range(n+1) if close(Q(i,n), value, quantum)]

def xi_given(total, ses, sps):
    out = []
    for pos in range(1,total):
        neg = total-pos
        grids_sens = [ngrid(pos,s) for s in ses]
        grids_spec = [(ngrid(neg,s) if s is not None else [None]) for s in sps]
        for z in product(*grids_sens,*grids_spec):
            out.append({"n_positive":pos,"n_negative":neg,
                "rad_correct_pos_neg":[z[0],z[2]],"clinical_correct_pos_neg":[z[1],z[3]]})
    return out

def he_values(show):
    se, sp, ppv, npv = list(map(dec,show))
    return [
        ppv*(1-sp)/(se*(1-ppv)+ppv*(1-sp)),
        sp*(1-npv)/(sp*(1-npv)+npv*(1-se)),
        se*sp*(1-ppv)/(se*sp*(1-ppv)+(1-se)*(1-sp)*ppv),
        se*sp*(1-npv)/(se*sp*(1-npv)+(1-se)*(1-sp)*npv),
    ]

def log_wald(or_,lower,upper):
    return erfc(abs(log(or_))/(sqrt(2)*(log(upper)-log(lower))/(2*z95)))

def main():
    out_rows=[]
    by_model={}
    for arm,meth,m,n,tp,tn,pc,pn,pct,a,l,u in rows:
        acc=Q(tp+tn,m+n)
        z={"arm":arm,"model":meth,"positive":m,"negative":n,"true_positive":tp,
            "true_negative":tn,"printed_accuracy_fraction":[pc,pn],"printed_accuracy_percent":pct,
            "accuracy_from_components":[tp+tn,m+n],"accuracy_percent_recomputed":numeric(100*acc),
            "fraction_matches":(pc,pn)==(tp+tn,m+n),
            "rounded_percent_matches":close(acc,dec(pct)/100,prob1),
            "n_correct_for_printed_percent_on_cohort":ngrid(m+n,dec(pct)/100,prob1),
            "AUC_and_CI":[a,l,u]}
        if meth=="ct":
            z["predicted_positive_from_components"] = tp+(n-tn)
            z["AUC_for_binary_score"] = numeric((Q(tp,m)+Q(tn,n))/2)
        out_rows.append(z)
        by_model.setdefault(meth,{})[arm]=[a,l,u]
    controls={
        "CT_predicted_positives_in_Table1":[84,15,34],
        "correct_printed_fraction_count":sum(x["fraction_matches"] for x in out_rows),
        "correct_printed_percent_count":sum(x["rounded_percent_matches"] for x in out_rows),
        "same_AUC_triplets_validation": [m for m,v in by_model.items() if v["internal"]==v["external"]],
        "combined_Abstract_internal_external":["0.819","0.824"],
        "combined_Results_AUC_ordered_like_internal_external_sentence":[["0.824","0.741","0.908"],["0.819","0.645","0.993"]],
        "Table1_cholecystitis_internal_yes":[35,47,"37.1"],
        "Table1_cholecystitis_internal_percent_recomputed":numeric(Q(3500,47)),
        "Table1_cholecystitis_external_no":[36,97,"37.1"],
        "Table1_cholecystitis_external_no_percent_recomputed":numeric(Q(3600,97)),
        "Table2_Table3_ordinary_log_Wald_P_clinical_CA199":numeric(log_wald(3.597,1.921,6.733)),
        "Table2_Table3_ordinary_log_Wald_P_CT_report":numeric(log_wald(2.962,1.557,5.635)),
    }
    assert controls["correct_printed_fraction_count"]==11
    assert controls["correct_printed_percent_count"]==10
    wald = [delong(arm,meth) for arm in ("internal","external") for meth in ("rad","clinical")]
    assert all(x["SE_lower"]>x["SE_max_from_rounded_full_width"] for x in wald[:2])
    continuous_positive_only=(Q(30)-(Q(1527,2000)*480-360)/3)*sqrt(Q(12*3,15*15*14*32*32))
    rad_bound = {"internal_Radscore_positive_only_SE_lower_without_auc_grid":numeric(continuous_positive_only),
                 "bounds_for_each":wald}
    show = list(map(dec,("0.902","0.662","0.625","0.918")))
    names=["prevalence_from_PPV","prevalence_from_NPV","NPV_from_other_three","PPV_from_other_three"]
    grid=list(zip(*(he_values(v) for v in product(*[(z-prob1/2,z+prob1/2) for z in show]))))
    he={}
    for key,point,lim in zip(names,he_values(show),grid):
        he[key]={"center":numeric(point),"closed_directional_rounding_envelope":
            [numeric(min(lim)),numeric(max(lim))]}
    assert max(grid[1]) < min(grid[0])
    he["gap_between_prevalence_ranges"]=numeric(min(grid[0])-max(grid[1]))
    he["minimum_distance_NPV_promised_range_to_range_from_other_three"]=numeric(show[3]-prob1/2-max(grid[2]))
    he["overall_study_count_only_not_assigned_to_cutoff"]=[178,521]
    train = xi_given(156,("0.6429","0.5179"),("0.7300","0.8000"))
    test = xi_given(38,("0.7500","0.5000"),("0.5909",None))
    test_satisfying_all = xi_given(38,("0.7500","0.5000"),("0.5909","0.7227"))
    first_7227 = next((i,n) for n in range(1,300) for i in ngrid(n,"0.7227"))
    assert len(train)==len(test)==1 and not test_satisfying_all
    assert not any(ngrid(n,"0.7227") for n in range(1,39))
    xi={"train":train,"test_except_clinical_specificity":test,"test_all4":test_satisfying_all,
        "smallest_positive_denominator_for_72_27_percent":{"fraction":first_7227,
        "percent":numeric(100*Q(*first_7227))},
        "point_C_index":.73,"CI_C_index":[.68,.72],
        "shared_precision_boundary_not_joint_under_same_half_up":.725}
    p1,p3,p5=list(map(dec,(".394",".760",".751")))
    deng={"cohorts":[102,100,85],"point_score":257,"example_risks":[float(p1),float(p3),float(p5)],
        "five_year_minus_three_year":numeric(p5-p3),
        "smallest_absolute_decrease_allowing_printed_rounding":numeric(p3-p5-prob1),
        "abstract_horizons_years":[1,3,5],"external_text_ROC_horizons_years":[1,2,3],
        "external_text_ROC_AUC":[.8281,.8557,.7882]}
    return {"liu2021_table4":out_rows,"liu2021_positive_and_repetition_controls":controls,
        "liu2021_conditional_DeLong":rad_bound,
        "deng2024_fixed_score":deng,"he2026_fixed_threshold":he,"li2022_journal_abstract":xi}

if __name__ == "__main__":
    result = dumps(main(),ensure_ascii=False,indent=2,sort_keys=True)+"\n"
    if "--check" in argv:
        expected=Path(__file__).with_name("results.json").read_bytes()
        if expected != result.encode("utf-8"):
            raise SystemExit("results.json differs")
    else:
        print(result,end="")
