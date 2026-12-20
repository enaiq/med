#!/usr/bin/env python3
"""Offline aggregate audit. python3 -I verify-audit.py [aggregate-inputs.json|-]."""
from fractions import Fraction
from itertools import product
import json
import math
from pathlib import Path
import sys

def fits(a,n,q):
    return n>0 and (2*q-1)*n<=2000*a<(2*q+1)*n

def hits(n,q):
    lo=max(0, ((2*q-1)*n+1999)//2000)
    hi=min(n, ((2*q+1)*n-1)//2000)
    return range(lo,hi+1)

def fraction(a,b):
    return Fraction(a,b) if b else None

def fmt(a,b,c,d):
    return {"positive":a+c,"negative":b+d,"TP":a,"FP":b,"FN":c,"TN":d}

def metrics(a,b,c,d):
    out={}
    nums={"Se":(a,a+c),"Sp":(d,b+d),"PPV":(a,a+b),"NPV":(d,c+d),
          "Acc":(a+d,a+b+c+d),"F1":(2*a,2*a+b+c)}
    for k,(p,n) in nums.items():
        out[k]=float(fraction(p,n)) if n else None
    return out

def exact_compartment(maxp,maxn,r,fields,cap=None):
    cases=[]
    cap=cap if cap is not None else maxp+maxn
    for p in range(1,maxp+1):
        for a in hits(p,r["Se"]):
            c=p-a
            for n in range(1,min(cap-p,maxn)+1):
                for d in hits(n,r["Sp"]) if "Sp" in fields else range(n+1):
                    b=n-d
                    truth={"PPV":(a,a+b),"NPV":(d,d+c),"Acc":(a+d,p+n),"F1":(2*a,2*a+b+c)}
                    if any(k in truth and not fits(*truth[k],r[k]) for k in fields):
                        continue
                    cases.append(fmt(a,b,c,d))
    return cases

def bayes_intervals(vector, mode):
    bounds = lambda x: tuple(Fraction(2*x+i,2000) for i in ((-1,1) if mode=="nearest" else (0,2)))
    s,t,q,r=map(bounds,vector)
    pp=[u*(1-b)/(a*(1-u)+u*(1-b)) for a,b,u in product(s,t,q)]
    np=[b*(1-v)/(v*(1-a)+b*(1-v)) for a,b,v in product(s,t,r)]
    return {"from_PPV":[float(min(pp)),float(max(pp))],
            "from_NPV":[float(min(np)),float(max(np))],
            "separation_pp":float((min(np)-max(pp))*100)}

def validate_two_compartments(x):
    fieldnames=["Se","Sp","PPV","NPV"]
    options={}
    for name,co in x["ordered_rates_by_section"].items():
        n=co["nodes"]; p=co["node_positive"]; q=n-p
        options[name]={}
        for side in ("internal_iliac","obturator"):
            v=co[side]["se_sp_ppv_npv_pct10"]
            r=dict(zip(fieldnames,v))
            options[name][side]=exact_compartment(p,q,r,fieldnames)
    target=x["abstract_index_by_compartment"]["internal_iliac"]
    r=x["ordered_rates_by_section"]["after"]["obturator"]["se_sp_ppv_npv_pct10"]
    assert r==x["ordered_rates_by_section"]["without"]["obturator"]["se_sp_ppv_npv_pct10"]
    possible=[]
    for rr in product(options["after"]["internal_iliac"],options["without"]["internal_iliac"]):
        if sum(u["positive"]+u["negative"] for u in rr)==target:
            possible.append(rr)
    assert len(possible)==1
    inferred={}
    for name,I in zip(("after","without"),possible[0]):
        co=x["ordered_rates_by_section"][name]
        p=co["node_positive"]-I["positive"]
        n=co["nodes"]-co["node_positive"]-I["negative"]
        tps=list(hits(p,r[0])); tns=list(hits(n,r[1]))
        inferred[name]={"obturator_positive":p,"obturator_negative":n,"TP_matches_Se":tps,"TN_matches_Sp":tns,
                       "SeSp_candidates":[{"cells":fmt(a,n-d,p-a,d),"rates":metrics(a,n-d,p-a,d)}
                                         for a,d in product(tps,tns)]}
    d=x["discussion_outcome_triplets"]
    rr=[(a,b) for key in ("DM","CSS","OS") for a,b in zip(
       d["obturator_vs_internal_iliac"][key],d["pN1_2_of_all_nodal_regions"][key])]
    return {"printed_bayes_both_conventions":{k:bayes_intervals(r,k) for k in ("nearest","truncated")},
            "within_group_integer_solutions":options,
            "internal_iliac_partition_by_cross_summary":possible,
            "obturator_edges_given_that_partition":inferred,
            "all_sites_by_sides_not_persons":x["patient_counts"]["single_side"]+2*x["patient_counts"]["two_sides"],
            "all_sites_by_abstract_regions":sum(x["abstract_index_by_compartment"].values()),
            "all_sites_by_analysed_subgroups":sum(a["nodes"] for a in x["ordered_rates_by_section"].values()),
            "pathology_positive_index_units":sum(a["node_positive"] for a in x["ordered_rates_by_section"].values()),
            "matched_reported_numeric_HR_CI_P_fields":[sum(a==b for a,b in rr),len(rr)]}

def fix_xiao(x):
    ans={}
    for name,cf in x["table2_values_times1000"].items():
        c=x["counts"]["external" if name=="external" else "development_test_combined"]
        cap=c["n"] if name=="external" else x["test_size_cap_for_near_quarter_demonstration"]
        specs={}
        union=[]
        for k,(acc,f1,se,sp) in cf.items():
            rs={"PPV":acc,"Acc":acc,"F1":f1,"Se":se,"Sp":sp}
            find=lambda fields: exact_compartment(c["positive"],c["negative"],rs,fields,cap)
            original=find(("PPV","F1","Se","Sp"))
            alternative=find(("Acc","F1","Se","Sp"))
            triple=find(("Acc","F1","Se"))
            q=[{(v["positive"],v["negative"]) for v in alternative}][0]
            if k!="SVM":
                union.append(q)
            harm=lambda p,s: 2*p*s/(p+s)
            lo=harm(Fraction(2*acc-1,2000),Fraction(2*se-1,2000))
            hi=harm(Fraction(2*acc+1,2000),Fraction(2*se+1,2000))
            specs[k]={"as_PPV":original,"as_Acc_all_four":alternative,"as_Acc_other_three":[
                 {"cells":i,"rates":metrics(*(i[k] for k in ("TP","FP","FN","TN")))} for i in triple],
                "F1_bounds_if_first_column_is_same_positive_class_PPV":[float(lo),float(hi)]}
        ans[name]={"model_options":specs,"common_denominators_for_non_SVM":sorted(set.intersection(*union))}
    q=x["participant_counts"]
    ans["unilateral_bilateral_if_one_per_side"]=q["unilateral"]+2*q["bilateral"]
    ans["difference_vs_sample_count"]=q["samples"]-ans["unilateral_bilateral_if_one_per_side"]
    return ans

def wald(x,l,u):
    return math.erfc(abs(math.log(x))/(math.log(u/l)/(2*1.959963984540054))/math.sqrt(2))

def audit(z):
    o=z["ogura_restaging_public_abstract"]
    a=z["zhou_2022"]; b=z["xie_2024"]
    excluded=sum(a["exclusion_breakdown"])
    return {
      "huang":validate_two_compartments(z["huang_2024"]),
      "xiao":fix_xiao(z["xiao_2025"]),
      "zhou_xie":
         {"conditional_overlap_bounds_if_same_485_parent":[max(0,a["analysed"]+b["analysed"]-a["start_pool"]),min(a["analysed"],b["analysed"])],
          "zhou_exclusion_labels_sum":excluded,
          "zhou_exclusion_extra_memberships_if_98_unique":excluded-a["declared_excluded"],
          "zhou_total_analysed_from_unique_excluded":a["start_pool"]-a["declared_excluded"],
          "zhou_hr_wald_check":{"by_row":{k:{"printed_p":p,"P_using_HR_and_CI_width":wald(x,l,u),
                     "approximately_compatible_P_interval_allowing_2decimal_rounding":[wald(x+.005,l+.005,u-.005),wald(x-.005,l-.005,u+.005)]}
                        for k,x,l,u,p in a["local_recurrence_free_survival_univariate"]}}},
      "ogura_restaging":{"parent_minus_two_exclusions":o["parent_cohort"]-o["no_neoadjuvant_excluded"]-o["missing_restaging_excluded"],
                   "fraction_of_parent":float(Fraction(o["restaging"],o["parent_cohort"])),
                   "sum_treatment_groups":o["tme"]+o["tme_llnd"]}
    }

def main():
    arg=sys.argv[1] if len(sys.argv)>1 else str(Path(__file__).with_name("aggregate-inputs.json"))
    q=json.load(sys.stdin) if arg=="-" else json.loads(Path(arg).read_text(encoding="utf-8"))
    print(json.dumps(audit(q),indent=2,sort_keys=True,ensure_ascii=False))

if __name__=="__main__":
    main()
