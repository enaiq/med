"""Recompute published aggregate checks; Python stdlib, offline."""
from fractions import Fraction as F
from itertools import product
import json
from math import comb, erfc, sqrt
from pathlib import Path

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))


def rounded(x, s):
    digits = len(s.split(".")[1]) if "." in s else 0
    return abs(F(x) - F(s)) <= F(1, 2 * 10**digits)


def values(rates, n):
    return [k for k in range(n + 1) if rounded(F(100*k, n), rates)]


def pct(k, n):
    return float(F(100*k, n))


def rsum(m):
    return [sum(r) for r in m]


def csum(m):
    return [sum(c) for c in zip(*m)]


def diagonal(m):
    return sum(m[i][i] for i in range(len(m)))


def as2(m, i):
    tp = m[i][i]
    fn = rsum(m)[i] - tp
    fp = csum(m)[i] - tp
    tn = sum(rsum(m)) - tp - fn - fp
    return [tp, fn, fp, tn]


def rates(m):
    tp, fn, fp, tn = m
    n = sum(m)
    return [F(100*tp, tp+fn), F(100*tn, fp+tn), F(100*(tp+tn), n)]


def pearson(m, yates=False):
    a,b,c,d = [v for row in m for v in row]
    n = a+b+c+d
    residual = max(F(0), abs(a*d-b*c)-F(n,2)) if yates else abs(a*d-b*c)
    return F(n*residual**2,(a+b)*(c+d)*(a+c)*(b+d))


def kappa(ra, co, agree):
    n = sum(ra)
    assert n == sum(co)
    chance = F(sum(x*y for x,y in zip(ra,co)), n*n)
    return (F(agree,n)-chance)/(1-chance)


def agreements(ra, co, printed):
    return [k for k in range(sum(ra)+1) if rounded(kappa(ra,co,k),printed)]


def exact_pair(a,b):
    n = a+b
    return min(F(1), F(2*sum(comb(n,k) for k in range(min(a,b)+1)),2**n))


def cross_totals(success_a,success_b,n):
    return [(success_a-both, success_b-both)
            for both in range(max(0,success_a+success_b-n),min(success_a,success_b)+1)]


def pair_desc(a,b):
    d = abs(a-b)
    m = a+b
    return {"first_only":a,"second_only":b,"discordant_total":m,
            "chi_square_uncorrected":float(F(d*d,m)) if m else 0,
            "chi_square_corrected":float(F(max(0,d-1)**2,m)) if m else 0,
            "exact_two_sided_p":float(exact_pair(a,b))}


def stratum_sum_pairs(m1,m2,correctness):
    by_truth = []
    for j,(r1,r2) in enumerate(zip(m1,m2)):
        # In a positive truth stratum, want both to predict positive; in negative
        # truth either count correct labels (negative) or count raw positives.
        i = j if correctness else 1
        by_truth.append(cross_totals(r1[i],r2[i],sum(r1)))
    return {(sum(p[0] for p in pair),sum(p[1] for p in pair)) for pair in product(*by_truth)}


def allocate(total, caps):
    if len(caps)==1:
        if 0 <= total <= caps[0]:
            yield (total,)
        return
    for a in range(max(0,total-sum(caps[1:])),min(caps[0],total)+1):
        for tail in allocate(total-a,caps[1:]):
            yield (a,)+tail


def category_states(row_a,row_b,truth):
    states = set()
    def rec(row, left, agree=0, both_correct=0):
        if row==len(row_a):
            states.add((agree,both_correct))
            return
        for assign in allocate(row_a[row],left):
            rec(row+1,tuple(x-y for x,y in zip(left,assign)),
                agree+assign[row],both_correct+(assign[row] if row==truth else 0))
    rec(0,tuple(row_b))
    return states


w = data["wang2013"]
t = w["T"]
nref = rsum(t["eus"])
n = w["observed_n"]
assert nref == rsum(t["ct"]) and sum(nref) == n
t_correct = [diagonal(t["eus"]),diagonal(t["ct"])]
t_ag = agreements(csum(t["eus"]),csum(t["ct"]),t["reported_between_modality_kappa"])
assert t_ag == [65]
poss = {(0,0)}
for j,(ea,ca) in enumerate(zip(t["eus"],t["ct"])):
    poss = {(a+b,c+d) for (a,c),(b,d) in product(poss,category_states(ea,ca,j))
            if a+b <= max(t_ag)}
t_pair = [pair_desc(t_correct[0]-both,t_correct[1]-both)
          for both in sorted({b for a,b in poss if a in t_ag})]
t_single = {
    key:{stage:{"matrix":as2(t[key],i),"percent_list":[float(z) for z in rates(as2(t[key],i))],
                "rounded_match":[rounded(z,s) for z,s in zip(rates(as2(t[key],i)),t[key+"_reported_percent"][i])]}
         for i,stage in enumerate(t["labels"])}
    for key in ("eus","ct")
}
assert all(all(stage["rounded_match"]) for modality in t_single.values() for stage in modality.values())
t_combined=[]
for i,p in enumerate(nref):
    se,sp,ac=t["combined_reported_percent"][i]
    assert len(values(se,p))==len(values(sp,n-p))==1
    tp=values(se,p)[0]
    tn=values(sp,n-p)[0]
    fp=n-p-tn
    e,c=as2(t["eus"],i),as2(t["ct"],i)
    t_combined.append({
        "stage":t["labels"][i],"reference_n":p,"matrix_from_reports_Se_Sp":[tp,p-tp,fp,tn],
        "computed_accuracy_percent":pct(tp+tn,n),
        "accuracy_rounded_match":rounded(F(100*(tp+tn),n),ac),
        "individual_false_positives":[e[2],c[2]],"or_false_positive_upper":min(n-p,e[2]+c[2]),
        "minimum_possible_or_specificity_percent":pct(n-p-min(n-p,e[2]+c[2]),n-p),
        "same_true_positive_as_eus":tp==e[0],
    })
t_tot_from_joint = [sum(z["matrix_from_reports_Se_Sp"][i] for z in t_combined) for i in range(4)]
assert t_tot_from_joint == [74,17,222,51]
assert all(z["matrix_from_reports_Se_Sp"][2]>z["or_false_positive_upper"] for z in t_combined)

wn=w["N"]
n_ag=agreements(csum(wn["eus"]),csum(wn["ct"]),wn["reported_between_modality_kappa"])
assert rsum(wn["eus"])==rsum(wn["ct"])==[23,68] and n_ag==[65]
n_correct = [diagonal(wn["eus"]),diagonal(wn["ct"])]
n_pos = [as2(wn[mod],1) for mod in ("eus","ct")]
n_match=sorted(p for p in stratum_sum_pairs(wn["eus"],wn["ct"],True) if 91-sum(p) in n_ag)
n_raw=sorted(p for p in stratum_sum_pairs(wn["eus"],wn["ct"],False) if 91-sum(p) in n_ag)
assert n_match==[(26,0)] and n_raw==[(22,4)]
# With precisely the minimum within-truth disagreement (22 + 4), positive
# predictions must nest within each truth stratum. Use aggregate union only.
true_positive_union=max(x[0] for x in n_pos)
false_positive_union=max(x[2] for x in n_pos)
n_or=[true_positive_union,68-true_positive_union,false_positive_union,23-false_positive_union]
assert all(rounded(x,s) for x,s in zip(rates(n_or),wn["combined_reported_percent"]))
d=data["ding2016"]
low,other,all_=(d["table4_cross_tus_by_ct"][i] for i in ("lower","other","all"))
assert [[low[i][j]+other[i][j] for j in range(2)] for i in range(2)] == all_
d_assoc={}
for k,m in zip(("lower","other","all"),(low,other,all_)):
    q=pearson(m,True)
    d_assoc[k]={"pearson":float(pearson(m)),"pearson_yates":float(q),
                "pearson_yates_p":erfc(sqrt(float(q)/2)),
                "rounded_yates_matches_printed":rounded(q,d["table4_reported_chisq"][k]),
                "prediction_T4_pair":pair_desc(m[1][0],m[0][1])}
    assert d_assoc[k]["rounded_yates_matches_printed"]
dp = d["pathology_by_T1to3_and_T4"]
d_tp = d["table3_correct_T4_tus_ct"]
nd = sum(dp)
d_tn=[dp[0]-(positives-tp) for positives,tp in zip((rsum(all_)[1],csum(all_)[1]),d_tp)]
d_correct=[x+y for x,y in zip(d_tp,d_tn)]
d_m=all_[0][1]+all_[1][0]
d_ct_only=(d_m+(d_correct[1]-d_correct[0]))//2
d_tus_only=d_m-d_ct_only
assert (d_tus_only,d_ct_only)==(2,18)
# Distribute the known total number of pathological T4 outcomes into the four
# aggregate prediction cells and the two published strata. Enumerate counts, not patients.
ca = sum(all_,[])
cl = sum(low,[])
co = sum(other,[])
d_stratum=set()
d_all_amount=0
for both_pos_t4 in range(ca[3]+1):
    bh=d_tp[1]-both_pos_t4
    ch=d_tp[0]-both_pos_t4
    ah=dp[1]-bh-ch-both_pos_t4
    global_T4=[ah,bh,ch,both_pos_t4]
    if any(v<0 or v>cap for v,cap in zip(global_T4,ca)):
        continue
    split_ranges=[range(max(0,v-o),min(v,l)+1) for v,l,o in zip(global_T4,cl,co)]
    for h in product(*split_ranges):
        hb,hc=h[1],h[2]
        cb,cc=global_T4[1]-hb,global_T4[2]-hc
        correct_ct_low=hb+cl[2]-hc
        correct_ct_other=cb+co[2]-cc
        d_stratum.add((cl[1]+cl[2]-correct_ct_low,correct_ct_low,
                       co[1]+co[2]-correct_ct_other,correct_ct_other))
        d_all_amount+=1
assert d_stratum=={(2,12,0,6),(1,13,1,5),(0,14,2,4)}
d_siewert=rates(as2(d["siewert_I_vs_non_I"],0))
assert all(rounded(x,s) for x,s in zip(d_siewert,d["siewert_reported_percent"]))

l=data["li2021"]
l_ref=lambda i:l[i]["reference"]
l_merge=[a+b-c for a,b,c in zip(l_ref("ct_all"),l_ref("mri_all"),l_ref("ct_both"))]
assert l_ref("ct_both")==l_ref("mri_both")
assert sum(l_merge)==l["cohort_n"]
l_sets={}
for name in ("ct_all","mri_all","ct_both","mri_both"):
    row=l[name]
    ra,co=row["reference"],row["predicted"]
    ag=agreements(ra,co,row["reported_kappa"])
    assert len(ag)==1
    n0=sum(ra)
    tp=(ag[0]+co[0]-ra[1])//2
    fn=ra[0]-tp
    fp=co[0]-tp
    tn=ra[1]-fp
    assert tp+tn==ag[0] and min(tp,fn,fp,tn)>=0
    if "correct" in row:
        assert row["correct"]==ag[0] and row["correct_type_II_III"]==[tp,tn]
    l_sets[name]={"type_II_positive_matrix":[tp,fn,fp,tn],"correct":ag[0],
                  "kappa":float(kappa(ra,co,ag[0])),"acc_percent":pct(ag[0],n0)}
l_par = [pair_desc(*p) for p in cross_totals(l_sets["ct_both"]["correct"],l_sets["mri_both"]["correct"],l["both_n"])]

z=data["zheng2018"]
nz=z["abstract_n"]
def unpaired_scores(k,j,n0):
    return pearson([[k,n0-k],[j,n0-j]])

def independent_candidates(r1,r2,chisq,nmax):
    return [[n0,k,j,float(unpaired_scores(k,j,n0))]
            for n0 in range(1,nmax+1)
            for k,j in product(values(r1,n0),values(r2,n0))
            if 0<k+j<2*n0 and rounded(unpaired_scores(k,j,n0),chisq)]
z_rows={name:independent_candidates(*xs,nz) for name,xs in z["reported_staging_sensitivity_EUS_CT_chisq"].items()}
z_pairs={name:[pair_desc(a,b) for a,b in cross_totals(k,j,n0)]
         for name,rows in z_rows.items() if len(rows)==1
         for n0,k,j,_ in rows}
z_total_T_ct = [k for k in range(1,nz) if rounded(unpaired_scores(131,k,nz),z["overall_T_chisq"])]
assert values(z["overall_T_percent"][0],nz)==[131] and z_total_T_ct==[92]
z_total_N=[values(r,nz)[0] for r in z["overall_N_percent"]]

out={
    "wang_2013":{
        "n_observed_and_table_caption":[n,w["table_caption_n"]],
        "N_published_total_and_cell_total":[w["table3_printed_total_n"],sum(rsum(wn["eus"]))],
        "T_exact_correct_counts":t_correct,"T_exact_correct_pct":[pct(a,n) for a in t_correct],
        "T_modality_agreement_count_unique_at_printed_kappa":t_ag[0],
        "T_modality_agreement_kappa":float(kappa(csum(t["eus"]),csum(t["ct"]),t_ag[0])),
        "T_paired_correctness_chisq_upper_from_marginal_difference":abs(t_correct[0]-t_correct[1]),
        "T_possible_correctness_comparisons_at_printed_kappa":t_pair,
        "T_individual_binary_controls":t_single,
        "T_joint_point_from_pair_of_rates":t_combined,
        "T_joint_one_vs_rest_TP_FN_FP_TN_sums":t_tot_from_joint,
        "N_correct_counts":n_correct,"N_correct_pct":[pct(k,n) for k in n_correct],
        "N_agreement_count_unique_at_printed_kappa":n_ag[0],
        "N_agreement_kappa":float(kappa(csum(wn["eus"]),csum(wn["ct"]),65)),
        "N_paired_by_correctness":pair_desc(*n_match[0]),
        "N_paired_by_raw_positive_call":pair_desc(*n_raw[0]),
        "N_agreement_implied_ordinary_OR_matrix":n_or,
        "N_agreement_implied_OR_percent":[float(v) for v in rates(n_or)]
    },
    "ding_2016":{
        "cross_table_tests":d_assoc,"overall_binary_correctness_tus_ct":d_correct,
        "overall_T4_binary_TN_tus_ct":d_tn,"overall_exact_T_stage_correct_tus_ct":d["table3_exact_T_correct_tus_ct"],
        "overall_binary_correctness_pair":pair_desc(d_tus_only,d_ct_only),
        "stratum_possible_aggregate_truth_splits":d_all_amount,
        "stratum_paired_correctness_scenarios":[{"lower":pair_desc(a,b),"other":pair_desc(c,g)}
                                                for a,b,c,g in sorted(d_stratum)],
        "siewert_I_vs_non_I_control_percent":[float(v) for v in d_siewert]
    },
    "li_2021":{
        "n_stated":l["cohort_n"],
        "n_by_imaging_intersection":l["ct_only_n"]+l["mri_only_n"]+l["both_n"],
        "printed_pathological_type_II_III":l["overall_pathological_type_II_III"],
        "type_II_III_union_under_one_stable_class_per_patient":l_merge,
        "printed_pathological_subtypes_added":sum(l["overall_pathological_type_II_III"]),
        "modal_agreement_positive_controls":l_sets,
        "same_40_possible_exact_McNemar_correctness_p_range":sorted([min(x["exact_two_sided_p"] for x in l_par),max(x["exact_two_sided_p"] for x in l_par)])
    },
    "zheng_2018_abstract":{
        "overall_T_EUS_CT_one_step_rounding_candidates":[values(s,nz) for s in z["overall_T_percent"]],
        "T_CT_numerator_matching_chisq_when_using_131_for_EUS_and_independent_Pearson":z_total_T_ct,
        "T_total_witness_pearson":float(unpaired_scores(131,92,nz)),
        "T_total_witness_CT_accuracy_percent":pct(92,nz),
        "N_all_witness_pearson":float(unpaired_scores(*z_total_N,nz)),
        "N_all_witness_correct_counts":z_total_N,
        "per_stage_independent_Pearson_integer_candidates":z_rows,
        "conditional_paired_p_ranges_per_unique_margins":{name:[min(p["exact_two_sided_p"] for p in lists),max(p["exact_two_sided_p"] for p in lists)]
                                                           for name,lists in z_pairs.items()},
        "N2_chinese_instead_of_english_independent_candidates":independent_candidates(z["N2_chinese_sensitivity"],*z["reported_staging_sensitivity_EUS_CT_chisq"]["N2_en"][1:],nz),
    }
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
