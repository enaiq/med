#!/usr/bin/env python3
"""R61: Evaluate published summary data; optionally verify original source anchors."""
import argparse
import hashlib
import itertools
import json
import re
import subprocess
from html import unescape
from math import comb, erfc, sqrt
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
V = json.loads((HERE / "source-values.json").read_text())
D, Z, Q, Y, M = (V[k] for k in ("dong_2022", "zhang_2019", "dissrm", "ykst", "mihara"))
def r(x):
    return round(x, 12)
def close(x, y, d):
    return abs(x-y) < 0.5 * 10 ** (-d) + 1e-13
def rates(a):
    tp, fp, fn, tn = a
    return ((tp+tn)/sum(a), tp/(tp+fn), tn/(fp+tn), tp/(tp+fp), tn/(tn+fn))
def chi_p(x):
    return erfc(sqrt(x/2))
def chi2(ct):
    a,b,c,d = ct
    return (a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
def fisher_greater(ct):
    # Conditional on row and column margins; CEUS compared to CECT.
    a,b,c,d=ct
    row, positive, size=a+b,a+c,a+b+c+d
    return sum(comb(positive,k)*comb(size-positive,row-k)
               for k in range(a,min(row,positive)+1))/comb(size,row)
def diagnostic_fractions(ct):
    tp,fp,fn,tn=ct
    return ((tp+tn,sum(ct)),(tp,tp+fn),(tn,tn+fp),(tp,tp+fp),(tn,tn+fn))
def overlaps(n,x,y):
    return tuple(range(max(0,x+y-n), min(x,y)+1))
def exact_mcnemar(b,c):
    return min(1,2*sum(comb(b+c,i) for i in range(min(b,c)+1)) / 2**(b+c))
def paired(n,x,y):
    return [dict(both=i, only_CEUS=x-i, only_CECT=y-i, exact_p=r(exact_mcnemar(x-i,y-i)))
            for i in overlaps(n,x,y)]
def source_render(p):
    if p.suffix == ".pdf":
        return subprocess.check_output(["pdftotext","-layout",str(p),"-"], text=True)
    if p.suffix == ".xml":
        return " ".join(ET.parse(p).getroot().itertext())
    raw = p.read_text(errors="replace")
    if p.suffix == ".html":
        return unescape(re.sub(r"<[^>]+>", " ", raw))
    return raw
def norm(x):
    return " ".join(x.casefold().split())

dtab2_rates = {case:[r(100*x) for x in rates(ct)] for case,ct in D["table2"].items()}
assert all(close(x,y,2) for case,actual in dtab2_rates.items() for x,y in zip(actual,D["table2_rates_pct"][case]))
dtab2_tests = []
first3_inputs = [(48,46,45),(38,37,37),(10,9,8)]
for i,(x,printed) in enumerate(zip(D["table2_chi"],D["table2_p"])):
    a,n1=diagnostic_fractions(D["table2"]["CEUS"])[i]
    b,n2=diagnostic_fractions(D["table2"]["CECT"])[i]
    independent=[a,n1-a,b,n2-b]
    pearson,fisher=chi2(independent),fisher_greater(independent)
    assert close(pearson,x,3) and close(fisher,printed,3)
    lo, hi = chi_p(x+0.0005), chi_p(max(0,x-0.0005))
    compatible = (printed+0.0005>=lo and printed-0.0005<=hi)
    dtab2_tests.append({"metric":D["table2_rate_order"][i],"printed_chi":x,"printed_p":printed,
                        "one_df_tail":r(chi_p(x)),"one_df_tail_interval_from_rounded_chi":[r(lo),r(hi)],
                        "matches_nearest_print_intervals":compatible,
                        "independent_2x2_ceus_yes_no_cect_yes_no":independent,
                        "independent_pearson_chi2":r(pearson),
                        "independent_fisher_one_sided_CEUS_greater":r(fisher),
                        "exact_p_values_all_pairings":sorted(set(d["exact_p"] for d in paired(*first3_inputs[i]))) if i<3 else None})
assert not any(d["matches_nearest_print_intervals"] for d in dtab2_tests)
assert [d["exact_p_values_all_pairings"] for d in dtab2_tests[:3]] == [[1],[1],[1]]
features = []
for i,(a,b,nm) in enumerate(zip(D["table3"]["CEUS"],D["table3"]["CECT"],D["table3_feature_order"])):
    n=D["malignant"]
    statistic=chi2([a,n-a,b,n-b]); p=chi_p(statistic)
    assert close(statistic,D["table3_chi"][i],3) and close(p,D["table3_p"][i],3)
    ps=paired(n,a,b)
    features.append({"feature":nm,"n_each":n,"CEUS_positive":a,"CECT_positive":b,
                     "ordinary_pearson_chi":r(statistic),"ordinary_pearson_p":r(p),
                     "paired_exact_mcnemar_all_overlaps":ps,
                     "number_possible_exact_p_below_005":sum(c["exact_p"]<0.05 for c in ps)})
assert features[0]["number_possible_exact_p_below_005"] == 2
za = {}
m,n = Z["malignant_lesions"],Z["benign_lesions"]
for label,pr in Z["printed_rates_pct"].items():
    solutions = []
    for tp,tn in itertools.product(range(m+1),range(n+1)):
        if not tp+n-tn or not tn+m-tp:
            continue
        ct=[tp,n-tn,m-tp,tn]
        rv=rates(ct)
        if all(close(100*x,y,1) for x,y in zip(rv,pr)):
            solutions.append((ct,rv))
    assert len(solutions)==1
    ct, rv=solutions[0]
    auc=(rv[1]+rv[2])/2
    assert close(auc,Z["printed_auc"][label],3)
    za[label]={"matrix_tp_fp_fn_tn":ct,"five_percentages":[r(100*x) for x in rv],"binary_auc":r(auc)}
delta_auc=za["CEUS"]["binary_auc"]-za["SMI"]["binary_auc"]
def variance_rate_difference(n,x,y,h):
    b,c=x-h,y-h
    return ((b+c)-(b-c)**2/n)/(n*(n-1))
delong=[]
for i,j in itertools.product(overlaps(m,70,68),overlaps(n,7,6)):
    z=delta_auc/(0.5*sqrt(variance_rate_difference(m,70,68,i)+variance_rate_difference(n,7,6,j)))
    delong.append({"both_correct_malignant":i,"both_correct_benign":j,"z":r(z),"p":r(erfc(z/sqrt(2)))})
assert len(delong)==28 and not any(close(d["p"],0.288,3) for d in delong)
ring = Z["printed_ring_flow_test"]
ring_chi=chi2([ring["malignant"],m-ring["malignant"],ring["benign"],n-ring["benign"]])
assert close(ring_chi,ring["chi"],3) and close(chi_p(ring_chi),ring["p"],3)
assert sum(Q["PI_AS_counts"])==497
assert Q["five_year_original_PI_AS_css_pct"]==Q["guideline_first_PI_AS_css_5yr"]
assert Q["guideline_second_AS_PI_css_5yr"]==Q["guideline_first_PI_AS_css_5yr"]
k=Y["abdominal_scanned"]
assert Y["fig1_any_source_normal_letters"]+Y["fig1_any_source_reviewed"]==k
assert Y["fig1_any_source_reviewed"]-Y["fig1_any_source_review_no_action"]-Y["fig1_any_source_already_existing_clinic"]==Y["fig1_abstract_followup"]
assert sum(Y[z] for z in ("fig3_solid_or_bosniak_3_4","fig3_aml","fig3_bosniak_2f"))==Y["fig3_suspicious_lesions"]
assert round(k/Y["fig3_suspicious_lesions"])==93
assert round(k/Y["histologically_confirmed_rcc_new_abdomen_only"])==402
tm=D["body_enhancement_time"]
n1,x1,s1=tm["malignant_n_mean_sd"]
n2,x2,s2=tm["benign_n_mean_sd"]
t_print,t_p_claim=tm["printed_abs_t_and_p"]
normal_lower_bound=erfc((t_print+0.0005)/sqrt(2))
assert normal_lower_bound>0.50 and t_p_claim<0.09
pooled_abs=abs(x1-x2)/sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2)/(n1+n2-2)*(1/n1+1/n2))
welch_abs=abs(x1-x2)/sqrt(s1*s1/n1+s2*s2/n2)
md = {
    "dong_table2_rates_pct": dtab2_rates,
    "dong_table2_tests": dtab2_tests,
    "dong_table3_tests": features,
    "dong_enhancement_time_t_test":{"normal_lower_bound_on_two_sided_student_p_including_t_rounding":r(normal_lower_bound),
                                   "printed_abs_t":t_print,"printed_p":t_p_claim,
                                   "pooled_abs_t_direct_at_printed_moments":r(pooled_abs),
                                   "welch_abs_t_direct_at_printed_moments":r(welch_abs)},
    "dong_bilingual_hyper_enhancement_p": {"english":D["abstract_english_hyper_p"],"chinese":D["abstract_chinese_hyper_p"],"table3":D["table3_p"][0]},
    "zhang_diagnostic": za,
    "zhang_risk_flag": {"CEUS_minus_SMI_pp":[r(v-u) for u,v in zip(za["SMI"]["five_percentages"],za["CEUS"]["five_percentages"])],
        "binary_pairing_assumption_only": {"n_feasible_tables":len(delong),"z_range":list(map(r,(min(d["z"] for d in delong),max(d["z"] for d in delong)))),
                                           "p_range":list(map(r,(min(d["p"] for d in delong),max(d["p"] for d in delong)))),
                                           "closest_to_printed_p":min(delong,key=lambda d:abs(d["p"]-.288)),
                                           "all_pairings":delong},
        "ring_flow_positive_control":{"chi2":r(ring_chi),"p":r(chi_p(ring_chi))}},
    "dissrm_five_year_active_surveillance_primary_intervention":{"original":[100,99],"guideline_second_sentence":[99,100],"difference_guideline_minus_original_pp":[-1,1],"n":497},
    "ykst": {"eligible_of_attendees_pct":r(100*Y["eligible"]/Y["lung_T2_attendees"]),
         "tested_of_eligible_pct":r(100*k/Y["eligible"]),"tested_of_attendees_pct":r(100*k/Y["lung_T2_attendees"]),
         "abstract_workload_residual_matched_to_figure1_existing_clinic":k-Y["fig1_any_source_normal_letters"]-Y["fig1_any_source_review_no_action"]-Y["fig1_abstract_followup"],
         "table2_minus_fig1_for_any_source_new_and_known":[Y["table2_serious_people_both_new_known"]-Y["fig1_serious_people_both_new_known"],
                                                         Y["table2_nonserious_people_both_new_known"]-Y["fig1_nonserious_people_both_new_known"]],
         "per_detected_unit":{j:r(k/Y[j]) for j in ("table2_serious_people_new_abdomen_only","table2_serious_people_new_either","fig3_suspicious_lesions","fig3_suspicious_people","fig3_solid_or_bosniak_3_4","abstract_solid_or_complex_people","histologically_confirmed_rcc_new_abdomen_only")},
         "eligible_integer_numerators_for_18_at_same_denominator_and_ordinary_nearest_rounding":[v for v in range(1,k+1) if 17.5<=k/v<18.5]},
    "mihara_screening_positive_control":{"all_detected_malignancy_pct":r(100*M["all_detected_malignancy"]/M["screened_people"]),
                                         "rcc_detected_pct":r(100*M["detected_rcc"]/M["screened_people"]),
                                         "rcc_resected_pct":r(100*M["resected_rcc"]/M["screened_people"])}
}
def verify_raw(raw):
    entries = json.loads((HERE / "sources.json").read_text())["verify_files"]
    output={}
    for e in entries:
        p=raw/e["file"]
        if "dimensions" in e:
            got=subprocess.check_output(["identify","-format","%wx%h",str(p)],text=True)
            assert got==e["dimensions"],(p,got,e["dimensions"])
        if e.get("tokens"):
            doc=norm(source_render(p))
            for a in e["tokens"]:
                if isinstance(a,str):
                    assert norm(a) in doc,(p,a)
                else:
                    assert any(norm(t) in doc for t in a),(p,a)
        got=hashlib.sha256(p.read_bytes()).hexdigest()
        if "exact" in e:
            assert got==e["exact"],(p,got,e["exact"])
        output[e["file"]]={"anchors":len(e.get("tokens",[])),"pinned_sha256":e.get("exact"),"dimensions":e.get("dimensions")}
    return output
if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--raw-dir",type=Path)
    args=ap.parse_args()
    if args.raw_dir:
        md["raw_checks"]=verify_raw(args.raw_dir)
    print(json.dumps(md,ensure_ascii=False,indent=2))
