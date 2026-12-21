"""Clinical aggregate consistency checks, fully offline."""
from fractions import Fraction as F
from math import ceil, comb, erfc, floor, sqrt
from pathlib import Path
import json

D=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))


def limits(s):
    half=F(1,2*10**(len(s.split(".")[1]) if "." in s else 0))
    return F(s)-half, F(s)+half


def within(x,s):
    a,b=limits(s)
    return a<=x<=b


def counts(s,n):
    a,b=limits(s)
    return list(range(max(0,ceil(a*n/100)),min(n,floor(b*n/100))+1))


def fraction_and_value(k,n):
    return [k,n,float(F(100*k,n))]


def first(s,upper):
    for n in range(1,upper+1):
        val=counts(s,n)
        if val:
            return [n,val]
    return None


def exact(a,b):
    return min(F(1),F(2*sum(comb(a+b,k) for k in range(min(a,b)+1)),2**(a+b)))


z=D["zhang"]
n=z["patient_n_printed"]
upper=z["search_integer_denominator_up_to"]
z_out={}
can_search={}
for label,(se,sp,ac) in z["printed_working_point_percent"].items():
    vals=(se,sp,ac)
    a=limits(se);b=limits(sp);c=limits(ac)
    gap=max(c[0]-max(a[1],b[1]),min(a[0],b[0])-c[1],F(0))
    raw_gap=max(F(ac)-max(F(se),F(sp)),min(F(se),F(sp))-F(ac),F(0))
    can_search[label]=(gap==0)
    z_out[label]={"nominal_gap_percentage_points":float(raw_gap),
                  "gap_after_closed_rounding_window_percentage_points":float(gap),
                  "smallest_individual_denominator_Se_Sp_Acc":[first(s,upper) for s in vals],
                  "possible_n_at_most_100_for_accuracy":[[i,counts(ac,i)] for i in range(1,n+1) if counts(ac,i)],
                  "single_unweighted_4_cell_possible_ignoring_integer_constraint":gap==0,
                  "all_three_counts_as_direct_percent_of_enrolment_n":[counts(s,n) for s in vals]}
assert list(can_search.values())==[False,False,False,True]


def smallest_common_matrix(se,sp,acc,max_total):
    # For each total N, Acc restricts the number correct. Each positive-pool
    # size plus its complementary negative-pool size is searched using exact fractions.
    for ni in range(2,max_total+1):
        correct=counts(acc,ni)
        if not correct:
            continue
        feasible=[]
        for pos in range(1,ni):
            neg=ni-pos
            for tp in counts(se,pos):
                for tn in counts(sp,neg):
                    if tp+tn in correct:
                        feasible.append({"TP":tp,"FN":pos-tp,"FP":neg-tn,"TN":tn,"n":ni,
                                         "Se_Sp_Acc_percent":[float(F(100*tp,pos)),float(F(100*tn,neg)),float(F(100*(tp+tn),ni))]})
        if feasible:
            return feasible
    return []


m=smallest_common_matrix(*z["printed_working_point_percent"]["resectability"],upper)
assert len(m)==1 and m[0]["n"]==935 and (m[0]["TP"],m[0]["FN"],m[0]["FP"],m[0]["TN"])==(639,38,35,223)
zb=[[i,counts(z["bismuth_accuracy_percent"],i)] for i in range(1,n+1) if counts(z["bismuth_accuracy_percent"],i)]
assert zb==[[34,[31]],[68,[62]]]
zr={"printed_enrolment_n":n,"by_endpoint":z_out,
    "resectability_smallest_common_rounded_unweighted_matrix":m,
    "bismuth_accuracy_integer_witnesses_up_to_printed_cohort_n":zb}


f=D["franken"]
fs=f["published_selection"]
assert fs["patients_suspected"]-fs["different_final_diagnosis"]==fs["confirmed"]
assert fs["confirmed"]-fs["excluded_confirmed"]==fs["patients_analysed"]
assert fs["planned_vessels"]-fs["not_correlated_vessels"]==fs["vessels_analysed"]
assert sum(f[k]["all_vessels"] for k in ("portal","hepatic_artery"))==fs["vessels_analysed"]
fr={}
for k in ("portal","hepatic_artery"):
    x=f[k];p,q=x["positive"],x["negative"]
    tp,fp=x["criteria_true_positive"],x["criteria_false_positive"]
    fn,tn=p-tp,q-fp
    assert p+q==x["all_vessels"] and tp+fp==x["criteria_positive"]
    fpos,fneg=x["B_no_contact_intraop_pos_neg"]
    occl_a,occl_b=x["occlusion_true_and_false_positive"]
    assert within(F(100*occl_a,p),x["printed_occlusion_sensitivity"])
    assert within(F(100*tp,tp+fp),x["printed_PPV"])
    fr[k]={"combined_four_cells_if_full_reported_pool":[tp,fn,fp,tn],
           "true_positive_reported_denominator_percent":fraction_and_value(tp,p),
           "true_negative_reported_denominator_percent":fraction_and_value(tn,q),
           "positive_predictive_both_counts_and_percent":fraction_and_value(tp,tp+fp),
           "negative_predictive_both_counts_and_percent":fraction_and_value(tn,tn+fn),
           "ascertainable_positive_subset_denominators_for_printed_sensitivity_keeping_TP":[j for j in range(tp,p+1) if tp in counts(x["printed_sensitivity"],j)],
           "intraoperative_negative_for_no_contact_both_counts_and_percent":fraction_and_value(fneg,fpos+fneg),
           "occlusion_reference_positive_counts_and_sensitivity":fraction_and_value(occl_a,p),
           "occlusion_PPV_percent":float(F(100*occl_a,occl_a+occl_b))}
    if k=="hepatic_artery":
        fr[k]["specificity_upper_keeping_all_7_FP_if_subsetting_negatives"]=float(F(100*tn,q))
        for role in ("abstract","results_text"):
            sp=x[role+"_specificity"]
            fr[k][role+"_Sp_possible_negative_subset_n_with_fixed_FP"]=[j for j in range(fp,q+1) if j-fp in counts(sp,j)]
assert fr["hepatic_artery"]["abstract_Sp_possible_negative_subset_n_with_fixed_FP"]==[28]
assert fr["hepatic_artery"]["results_text_Sp_possible_negative_subset_n_with_fixed_FP"]==[]
assert fr["portal"]["ascertainable_positive_subset_denominators_for_printed_sensitivity_keeping_TP"]==[]


def pearson_equal_n(n,a,b):
    return F(2*n*(a-b)**2,(a+b)*(2*n-a-b))


p=D["zhou"];pn=p["both_preoperative_tests_n"];pr={}
for name, x in p["table_abstract_endpoints"].items():
    a,b=x["success_CEUS_and_conventional"]
    assert all(within(F(100*k,pn),s) for k,s in zip((a,b),x["published_percent"]))
    chi=pearson_equal_n(pn,a,b)
    assert within(chi,x["published_chi_square"])
    possible=[]
    for both in range(max(0,a+b-pn),min(a,b)+1):
        ca=a-both;cb=b-both;tot=ca+cb;diff=abs(ca-cb)
        possible.append({"CEUS_only":ca,"conventional_only":cb,
                         "ordinary_McNemar_chi_square":float(F(diff*diff,tot)),
                         "corrected_McNemar_chi_square":float(F((diff-1)**2,tot)),
                         "exact_two_sided_P":float(exact(ca,cb)),
                         "printed_P_matches_exact_to_printed_precision":within(exact(ca,cb),x["published_p"])})
    pr[name]={"ordinary_independent_Pearson_chi_square":float(chi),
              "independent_Pearson_p_df1":erfc(sqrt(float(chi)/2)),
              "compatible_paired_disagreements":possible,
              "ordinary_exact_paired_p_range":[min(k["exact_two_sided_P"] for k in possible),
                                               max(k["exact_two_sided_P"] for k in possible)]}
assert all(not k["printed_P_matches_exact_to_printed_precision"] for x in pr.values() for k in x["compatible_paired_disagreements"])

ta=D["tang_and_review"]
tr={"case_only_detection_matches_published_percent":ta["enrolled_known_HCCA"] in counts(ta["published_detection_accuracy_percent"],ta["enrolled_known_HCCA"]),
    "citation_reference_number":ta["citation_index_in_review"]}

print(json.dumps({"zhang_2026":zr,"franken_2021":fr,"zhou_2022":pr,
                  "tang_2020_direct_book_entry_in_2025_review":tr},indent=2,sort_keys=True,ensure_ascii=False))
