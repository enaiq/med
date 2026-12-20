#!/usr/bin/env python3
"""Offline arithmetic using only transcribed published counts and displayed scalars."""
from fractions import Fraction as F
from itertools import product
from math import comb, erfc, exp, sqrt
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S = json.loads((ROOT / "aggregate-inputs.json").read_text(encoding="utf-8"))

def display_window(s):
    scale = 10 ** len(s.split(".")[-1]) if "." in s else 1
    center, half = F(s) / 100, F(1, 200 * scale)
    return center - half, center + half

def nround(frac, s):
    a,b=display_window(s)
    return a <= frac < b

def fractions(n,label):
    return [a for a in range(n+1) if nround(F(a,n),label)]

def r(x, p=10):
    return round(float(x),p)

def rates(a,b,c,d):
    return {"se":F(a,a+c), "sp":F(d,b+d), "accuracy":F(a+d,a+b+c+d), "ppv":F(a,a+b), "npv":F(d,c+d)}

def metrics(a,b,c,d):
    return {k:r(100*v) for k,v in rates(a,b,c,d).items()}

def table_rows(a,b,c,d):
    return {"se":(a,c),"sp":(d,b),"accuracy":(a+d,b+c),"ppv":(a,b),"npv":(d,c)}

def chisq(rows):
    n = sum(a+b for a,b in rows)
    p = F(sum(a for a,_ in rows), n)
    return sum((a-(a+b)*p)**2 / ((a+b)*p) + (b-(a+b)*(1-p))**2 / ((a+b)*(1-p)) for a,b in rows)

def normal_p(z):
    return erfc(abs(z)/sqrt(2))

def mcnemar_exact(a,b):
    if a+b==0:
        return F(1)
    return min(F(1), F(2*sum(comb(a+b,k) for k in range(min(a,b)+1)), 2**(a+b)))

def or_bounds(n,a,b):
    return [max(a,b),min(n,a+b)]

def chen():
    x=S["chen_2024"]
    pairs=[]
    for idx,n in enumerate([x["node_path_positive"],x["node_path_negative"]]):
        a,b,u=[row[idx] for row in x["cells_tp_fp_fn_tn"].values()]
        # Enumerate only degree-of-overlap counts, never records.
        poss=[i for i in range(max(0,a+b-n),min(a,b)+1) if a+b-i==u]
        pair={"truth_stratum":"positive" if not idx else "negative","n":n,
              "ultrasound_positive":a,"fna_tg_positive":b,"combined_positive":u,
              "possible_combined_positives":or_bounds(n,a,b),"number_of_feasible_intersections":len(poss),
              "inferred_intersection_if_using_published_numbers":a+b-u}
        if poss:
            i=poss[0]
            counts=[i,a-i,b-i,n-u]
            csum=[a,b,u]; t=sum(csum)
            squares=counts[0]*9+(counts[1]+counts[2])*4
            q=F(2*(3*sum(v*v for v in csum)-t*t),3*t-squares)
            pair.update({"pattern_counts_both_us_only_tg_only_neither":counts,
                "exact_pairwise_mcnemar":{ "ultrasound_vs_fna_tg":r(mcnemar_exact(counts[1],counts[2])),
                "ultrasound_vs_combined":r(mcnemar_exact(0,counts[2])),
                "fna_tg_vs_combined":r(mcnemar_exact(0,counts[1]))},
                "cochran_q":r(q),"cochran_q_asymptotic_p":r(exp(-float(q)/2))})
        else:
            lo,hi=pair["possible_combined_positives"]
            tp=x["cells_tp_fp_fn_tn"]["or_combined"][0]
            fn=x["cells_tp_fp_fn_tn"]["or_combined"][2]
            pair["sensitivity_fixed_or_ranges_from_margins"]={
                k:sorted([metrics(tp,lo,fn,n-lo)[k],metrics(tp,hi,fn,n-hi)[k]])
                for k in ("sp","accuracy","ppv","npv")}
        pairs.append(pair)
    stats={}
    for k,printed in x["printed_table3_chi2"].items():
        s=chisq([table_rows(*row)[k] for row in x["cells_tp_fp_fn_tn"].values()])
        stats[k]={"independent_pearson_chi2":r(s),"df2_p":r(exp(-float(s)/2)),"published_chi2":printed}
    aucs={}
    for k,v in x["cells_tp_fp_fn_tn"].items():
        rr=rates(*v); aucs[k]={"binary_auc":r((rr["se"]+rr["sp"])/2),"published_comparison_auc":x["printed_section_2_3_auc"][k]}
    assert all(round(v["independent_pearson_chi2"],3)==v["published_chi2"] for v in stats.values())
    assert all(round(v["binary_auc"],3)==v["published_comparison_auc"] for v in aucs.values())
    return {"node_metrics":{k:metrics(*v) for k,v in x["cells_tp_fp_fn_tn"].items()},
            "paired_or_constraints":pairs,"independent_pearson_fingerprint":stats,"binary_aucs":aucs,
            "separate_published_continuous_value_roc_auc":x["section_2_2_auc"]}

def fixed_margins(npos,nneg,printed):
    res=[]
    for a,d in product(fractions(npos,printed["se"]),fractions(nneg,printed["sp"])):
        row=(a,nneg-d,npos-a,d)
        rs=rates(*row)
        res.append({"cells_tp_fp_fn_tn":row,"metrics_percent":metrics(*row),
                    "matches_by_column":{k:nround(rs[k],v) for k,v in printed.items()}})
    return res

def implied_npv(s,t,v):
    return 1/(1+((1-s)/s)*((1-t)/t)*(v/(1-v)))

def cui():
    x=S["cui_2023"]; a,n=x["node_path_positive"],x["node_path_negative"]
    ratio=x["printed_percent_lines"]["ratio_tg"]
    sb,tb,vb,nb=(display_window(ratio[k]) for k in ["se","sp","ppv","npv"])
    # NPV is increasing in sensitivity/specificity and decreasing in PPV.
    lower=implied_npv(sb[0],tb[0],vb[1])
    upper=implied_npv(sb[1],tb[1],vb[0])
    assert lower > nb[1]
    subgroups=[]
    for s in x["serum_tg_strata"]:
        opts=[]
        for k in range(1,s["n"]):
            for tp,tn in product(fractions(k,s["se"]),fractions(s["n"]-k,s["sp"])):
                opts.append({"n_positive":k,"n_negative":s["n"]-k,"tp":tp,"tn":tn})
        subgroups.append(opts)
    compatible=[x for x in product(*subgroups) if sum(g["n_positive"] for g in x)==a]
    assert len(compatible)==1
    chis={}
    for i,(key,(negative_exposed,positive_exposed)) in enumerate(x["table1_count_rows_neg_pos"].items()):
        c=chisq([(negative_exposed,n-negative_exposed),(positive_exposed,a-positive_exposed)])
        chis[key]={"implied_pearson_chi2":r(c),"published":x["table1_chi2"][i]}
    assert all(round(z["implied_pearson_chi2"],3)==z["published"] for z in chis.values())
    q=x["table1_tgab_positive_group_q1_med_q3"]
    assert q[1] > q[2] + .01
    return {"count_constrained_tables":{k:fixed_margins(a,n,v) for k,v in x["printed_percent_lines"].items()},
            "ratio_npv_for_any_base_rate_closure_percent":[r(lower*100),r(upper*100)],
            "ratio_published_npv_window_percent":[r(nb[0]*100),r(nb[1]*100)],
            "serum_strata_compatible_partition_count":len(compatible),
            "serum_strata_qualified_group_pairs":compatible[0],
            "table1_chi2_control_matches":chis,
            "table1_us_negative_group_recalculated_percent":r(F(x["table1_count_rows_neg_pos"]["abnormal_us"][0],n)*100),
            "table1_z_pair_rechecks":[dict(obj,normal_reference_p=normal_p(obj["z"])) for obj in x["table1_selected_z_p"]],
            "table1_tgab_median_minus_q3":r(q[1]-q[2])}

def zhao():
    x=S["zhao_2021"]; a,n=x["path_positive"],x["path_negative"]
    methods={k:fixed_margins(a,n,v) for k,v in x["published_percent"].items()}
    patterns={k:{"sensitivity_compatible_numerators":fractions(a,v["se"]),
                 "specificity_compatible_numerators":fractions(n,v["sp"])} for k,v in x["published_percent"].items()}
    coeff=[]
    for v in x["table3"]:
        assert v["tg_in_exposed"][1]==0
        w=(v["coefficient"]/v["se"])**2
        coeff.append(dict(v, wald_chi2=r(w), two_sided_wald_p=r(normal_p(sqrt(w))), exponentiated_coefficient=exp(v["coefficient"])))
    return {"threshold_tables":methods,"published_sensitivity_specificity_numerator_sets":patterns,
            "table2_preserved_feature_margins":{k:v["path"]==v["tg"] for k,v in x["table2_trait_rows"].items()},
            "if_path_positive_subset_of_tg_positive_shape_regular_increase":
              x["table2_trait_rows"]["shape"]["trait_first_tgpos"]-x["table2_trait_rows"]["shape"]["trait_first_pathpos"],
            "table3_wald_recheck":coeff,
            "intercept_only_largest_class_rate_percent":r(F(max(x["fna_tg_positive"],x["fna_tg_negative"]),a+n)*100),
            "same_sample_training_agreement_possible_integer_numerators":fractions(a+n,x["classification_agreement_printed_percent"])}

def liu():
    x=S["liu_2023"]
    t=x["table1_metastatic_no_prior_thyroidectomy"]
    vals={}
    for k,line in x["table4"].items():
        g=x["group_margins"][line["margin"]]
        vals[k]=fixed_margins(g["positive"],g["negative"],line["displayed_percent"])
    assert all(len(v)==1 for v in vals.values())
    assert all(j==v for j,v in zip(vals["all_fna_tg"][0]["cells_tp_fp_fn_tn"],(
        a+b for a,b in zip(vals["no_prior_thyroidectomy"][0]["cells_tp_fp_fn_tn"],vals["prior_thyroidectomy"][0]["cells_tp_fp_fn_tn"]))))
    group=x["group_margins"]["no_prior_thyroidectomy"]
    med,cut=t["fna_tg_median"],x["table4"]["no_prior_thyroidectomy"]["cutoff"]
    assert med+.005<cut-.005
    m=group["positive"]//2
    tp,_,fn,_=vals["no_prior_thyroidectomy"][0]["cells_tp_fp_fn_tn"]
    assert tp > m
    match=(med,t["fna_tg_range"])==(t["serum_tg_median"],t["serum_tg_range"])
    assert match
    assert [k for k,v in vals["all_fna_tg"][0]["matches_by_column"].items() if not v]==["accuracy"]
    control_matches={k:sum(v[0]["matches_by_column"].values()) for k,v in vals.items()}
    return {"same_printed_median_and_range_in_adjacent_serum_and_washout_cells":match,
            "group_sizes":x["group_margins"],"table4_recomputed":vals,"table4_number_of_matching_metrics":control_matches,
            "median_and_threshold_if_same_complete_positive_stratum":{
              "n_positive":group["positive"],"median":med,"threshold":cut,
              "max_tp_allowed_by_reported_median":m,"max_sensitivity_percent":r(F(m,group["positive"])*100),
              "tp_required_by_printed_threshold_sensitivity":tp,"difference_at_least":tp-m,
              "min_number_below_threshold_under_median":m+1,"implied_number_below_threshold_from_sensitivity":fn,
              "maximum_possible_n_for_any_unstated_subset_with_same_subthreshold_count":2*fn},
            "all_fna_tg_correct_count_required_to_round_as_printed":fractions(x["nodes_total"],x["table4"]["all_fna_tg"]["displayed_percent"]["accuracy"])}

print(json.dumps({"chen_2024":chen(),"cui_2023":cui(),"zhao_2021":zhao(),"liu_2023":liu()},ensure_ascii=False,indent=2,sort_keys=True))

