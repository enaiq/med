#!/usr/bin/env python3
"""Recompute patient-group aggregates and exact published summary constraints."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import statistics


def source_check(dir_):
    expected = {
        "bakr.pdf":"341ed96fcee3951212625351eda7e4bcbb2525d9dccef2cca22c02845f05e87d",
        "dong.native.pdf":"a0498755cb628d925c8e3d7baf5ee0388f46065a0bed3540e206ed4d152f2625",
        "jiang.native.pdf":"9fe269368805bb4ea788a10ceb994cd56b0f1432be9806859a25ef65f9530e93"
    }
    for name, h in expected.items():
        if hashlib.sha256((dir_/name).read_bytes()).hexdigest()!=h:
            raise ValueError(name + " digest changed")


def source_counts(path, x):
    # Never retain an individual case key, only its already documented cohort prefix.
    if hashlib.sha256(path.read_bytes()).hexdigest()!="0a1f7cdf02cef58450db17f116a3fb0ecfd4d737ca6843bb1939dbe421071476":
        raise ValueError("Official V4 clinical file digest changed")
    allowed=("Patient affiliation","Gender","Smoking status","Histology ","EGFR mutation status",
             "KRAS mutation status","ALK translocation status","Age at Histological Diagnosis")
    e,k,a=allowed[4:7]
    with path.open(encoding="utf-8-sig",newline="") as f:
        rows= [(r["Case ID"].split("-",1)[0],{col:r[col] for col in allowed}) for r in csv.DictReader(f)]
    assert Counter(group for group,_ in rows)=={"R01":162,"AMC":49}

    def heads(z):
        sex=Counter(r["Gender"] for r in z)
        return {"n":len(z),"male":sex["Male"],"female":sex["Female"]}

    def bio(z):
        h=heads(z)
        types=Counter(r["Histology "] for r in z)
        for key, source in (("adenocarcinoma","Adenocarcinoma"),("squamous_cell_carcinoma","Squamous cell carcinoma"),
                           ("nsclc_nos","NSCLC NOS (not otherwise specified)")):
            h[key]=types[source]
        for key, col in (("egfr",e),("kras",k),("alk",a)):
            h[key]=dict(Counter(r[col] for r in z))
        return h

    z=[r for group,r in rows if group=="R01"]
    r01=bio(z)
    sex=Counter(r["Patient affiliation"] for r in z)
    smoke=Counter(r["Smoking status"] for r in z)
    age=[int(r["Age at Histological Diagnosis"]) for r in z]
    joint=Counter((r[e],r[k])for r in z)
    fixed=sum(n for (x,y),n in joint.items() if {x,y}<={"Mutant","Wildtype"})
    wt=sum(n for (x,y),n in joint.items() if "Wildtype" in (x,y))
    r01.update(source_VA_Stanford=[sex["VA"],sex["Stanford"]],
        ever_never_smoking=[smoke["Former"]+smoke["Current"],smoke["Nonsmoker"]],
        published_range_and_median_age_match=[min(age),max(age),statistics.median(age)]==x["dong"]["validation_min_max_median_age"],
        two_genes_jointly_definitive=fixed,both_mutations=joint["Mutant","Mutant"],
        both_wildtype=joint["Wildtype","Wildtype"],single_mutant_other_wt=joint["Mutant","Wildtype"]+joint["Wildtype","Mutant"],
        any_wildtype_proves_nondouble=wt,ambiguous_for_double_mutant=len(z)-wt-joint["Mutant","Mutant"])
    return {"all":bio([v for _,v in rows]),"R01":r01,"AMC":heads([r for g,r in rows if g=="AMC"])}


def interval(x,scale=1):
    y=F(x)/scale
    d=F(1,200)/scale
    return max(F(0),y-d),min(F(1),y+d)


def apply_le(lo,hi,b,m):
    # Intersect [lo,hi] with m*x <= b.
    if m==0:
        return (lo,hi) if b>=0 else (F(1),F(0))
    if m>0:return lo,min(hi,b/m)
    return max(lo,b/m),hi


def plausible_prevalence(a,s,c):
    lo,hi=apply_le(F(0),F(1),a[1]-c[0],s[0]-c[0])
    lo,hi=apply_le(lo,hi,c[1]-a[0],c[1]-s[1])
    return None if lo>hi else (lo,hi)


def outp(x):
    return [round(float(q),8) for q in x]


def evaluate_scales(row, scale=1):
    # row ACC, F1, SEN, SPE. Rounding is a closed interval; conservative.
    a,f,s,c=[interval(v,scale) for v in row]
    p=plausible_prevalence(a,s,c)
    result={"printed":outp([F(v)/scale for v in row]),
            "acc_sens_spec_mixture_possible":p is not None,
            "prevalence_range":None if p is None else outp(p)}
    if p is None:
        result["minimum_metric_mixture_mismatch"] = round(float(max(min(s[0],c[0])-a[1],a[0]-max(s[1],c[1]))),8)
        return result

    def f1(w,e):
        return F(2)*w/(2*w+e) if w or e else F(0)

    pl,ph=p
    err_lo,err_hi=1-a[1],1-a[0]
    fp=(f1(pl*s[0],err_hi),f1(ph*s[1],err_lo))
    fn=(f1((1-ph)*c[0],err_hi),f1((1-pl)*c[1],err_lo))
    fm=((fp[0]+fn[0])/2,(fp[1]+fn[1])/2)
    fw=(min(i*fp[0]+(1-i)*fn[0]for i in p),max(i*fp[1]+(1-i)*fn[1]for i in p))
    compatible={}
    for key,x in (("binary_positive",fp),("binary_negative",fn),("macro",fm),("micro",a),("support_weighted",fw)):
        compatible[key]={"conservative_range":outp(x),"intersects_reported_f1":f[0]<=x[1] and x[0]<=f[1]}
    result["f1_compatible_types"]=compatible
    return result


def success_counts(n, frac,scale=100):
    lo,hi=interval(frac,scale)
    return range(math.ceil(n*lo),math.floor(n*hi)+1)


def split_matrices(n,p,row):
    a,f,s,c=row
    q=n-p
    count=0
    for tp in success_counts(p,s,1):
        for tn in success_counts(q,c,1):
            if tp+tn in success_counts(n,a,1):count+=1
    return count


def sex_pearson3(table):
    assert len(table)==3 and all(len(r)==2 for r in table)
    cols=[sum(r[c] for r in table) for c in (0,1)]
    n=sum(cols)
    stat=sum((F(r[c])-F(sum(r)*cols[c],n))**2/F(sum(r)*cols[c],n)
             for r in table for c in (0,1))
    # Chi-square with 2 degrees of freedom.
    prob=math.exp(-float(stat)/2)
    return {"chi_square":round(float(stat),10),"two_sided_association_p":round(prob,12)}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--source-dir",type=Path,help="optional directory of three published PDFs")
    ap.add_argument("--clinical-csv",type=Path,help="optional local official V4 CSV; outputs aggregate only")
    args=ap.parse_args()
    src=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    if args.source_dir:source_check(args.source_dir)
    s=src["tc_v4"]
    if args.clinical_csv:
        new=source_counts(args.clinical_csv,src)
        if new!=s:
            raise ValueError("Official aggregate mismatch; check the chosen dataset version.")
    d,j,b=src["dong"],src["jiang"],src["bakr"]
    a,r=s["all"],s["R01"]
    de,dv=d["validation_egfr_mutant_wt_unknown_table1"],d["validation_kras_mutant_wt_unknown_table1"]
    r01_checks={
        "n":r["n"]==d["validation_n"],"sex":[r["male"],r["female"]]==d["validation_m_f"],
        "smoking":r["ever_never_smoking"]==d["validation_ever_never_smoking"],
        "age_range_and_median":r["published_range_and_median_age_match"],
        "egfr":de==[r["egfr"]["Mutant"],r["egfr"]["Wildtype"],r["egfr"]["Unknown"]+r["egfr"]["Not collected"]],
        "kras":dv==[r["kras"]["Mutant"],r["kras"]["Wildtype"],r["kras"]["Unknown"]+r["kras"]["Not collected"]]
    }
    focus=d["table3_auc_acc_sen_spe_f1"]
    out={}
    for name in ("table2_auc_acc_sen_spe_f1","table3_auc_acc_sen_spe_f1"):
        out[name]={}
        for model,(auc,acc,sen,spe,f1)in d[name].items():
            out[name][model]=evaluate_scales([acc,f1,sen,spe],100)
    interval_result={}
    for task,k,cols in (("EGFR","figure1_egfr_n_pos_neg_train_val",(26,27)),
                        ("subtype","figure1_subtype_n_adeno_squamous_train_val",(116,117))):
        n=j[k][-1]
        interval_result[task]={str(p):split_matrices(n,p,j["table4_acc_f1_sen_spe"]["g4 "+task])
                               for p in sorted(set(cols+(n-cols[0],n-cols[1])))}
    full=b["paper_R01_m_f"][1]+b["paper_AMC_m_f"][1]
    gt=[j["table1_"+g+"_m_f"] for g in ("gd","nr","lpcd")]
    jsp=sex_pearson3(gt)
    g_min,g_max=interval(j["table1_gender_p"])
    js={
        "printed_nr_females":j["table1_nr_m_f"][1],
        "v4_full_females":a["female"],"excess_vs_all_v4_females":j["table1_nr_m_f"][1]-a["female"],
        "bakr_methods_group_sum_females":full,"excess_vs_bakr_methods_group_sum_females":j["table1_nr_m_f"][1]-full,
        "bakr_table1_full_females":b["paper_full_table1_m_f"][1],
        "bakr_table1_excess_vs_full_females":j["table1_nr_m_f"][1]-b["paper_full_table1_m_f"][1],
        "table1_sex_pearson":{
            "reported_p":j["table1_gender_p"],
            "as_printed":jsp,"printed_rounding_matches":float(g_min)<=jsp["two_sided_association_p"]<=float(g_max),
            "swap_all_category_labels":sex_pearson3([r[::-1] for r in gt]),
            "swap_nr_only":sex_pearson3([gt[0],gt[1][::-1],gt[2]])},
        "minimum_dual_label_intersection_in_published_pool":j["figure1_egfr_n_pos_neg_train_val"][0]+j["figure1_subtype_n_adeno_squamous_train_val"][0]-j["total"],
        "figure1_conditioned_same_split_acc_sen_spe_integer_matrices":interval_result,
        "table4_binary_constraints":{k:evaluate_scales(v)for k,v in j["table4_acc_f1_sen_spe"].items()},
        "table5_binary_constraints":{k:evaluate_scales(v)for k,v in j["table5_acc_f1_sen_spe"].items()},
        "table2_vs_table5_stacking_egfr":{k:j[k]for k in ["table2_same_stacking_egfr_auc_acc_f1_sen_spe","table5_same_stacking_egfr_auc_acc_f1_sen_spe"]}
    }
    print(json.dumps({
       "tc_v4":s, "dong":{
         "r01_table1_aggregate_matches":r01_checks, "validation_mutation_definitive_n":[sum(de[:2]),sum(dv[:2])],
         "strict_both_wildtype_training_from_margins":d["training_n"]-d["training_egfr_mutant_wt"][0]-d["training_kras_mutant_wt"][0]+d["training_joint_mutant_reported_wt"][0],
         "strict_both_wildtype_r01":r["both_wildtype"],
         "known_both_non_double_positive_r01":r["two_genes_jointly_definitive"]-r["both_mutations"],
         "validated_krAS_radiomics_minus_mmDL_auc_acc_sen_spe_f1_pp":[round(float(F(x)-F(y)),4)for x,y in zip(focus["KRAS radiomics"],focus["KRAS MMDL"])],
         "mmDL_validate_matching_accuracy_denominator_candidates_to_162":{
            gene:[n for n in range(1,d["validation_n"]+1)if success_counts(n,focus[gene+" MMDL"][1])]
            for gene in ("EGFR","KRAS")},
         "known_label_majority_class_accuracy_baseline_percent":[round(100*v[1]/sum(v[:2]),8)for v in (de,dv)],
         "fixed_prevalence_and_f1_constraints":out},
       "jiang":js},sort_keys=True,ensure_ascii=False,indent=2))


if __name__=="__main__":
    main()
