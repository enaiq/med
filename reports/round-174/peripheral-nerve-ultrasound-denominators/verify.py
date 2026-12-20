#!/usr/bin/env python3
"""Reproduce aggregate-only checks; stdlib, no network."""
from fractions import Fraction as F
from itertools import product
from json import dumps
from math import comb
from pathlib import Path
from sys import argv

def r12(x):
    return round(float(x),12)

def ceil(x):
    return (x.numerator+x.denominator-1)//x.denominator

def grids(n, s, z=None):
    if z is None:
        if s == "1":
            return [n]
        z = F(1,10**len(s.split(".")[1]))
    p = F(s)
    return list(range(max(0,ceil(n*(p-z/2))),min(n,ceil(n*(p+z/2))-1)+1))

def fish(a,b,c,d):
    n1,n2 = a+b,c+d
    pos,neg = a+c,b+d
    def w(k):
        return comb(pos,k)*comb(neg,n1-k)
    anchor=w(a)
    return F(sum(w(k) for k in range(max(0,n1-neg),min(n1,pos)+1) if w(k) <= anchor),comb(n1+n2,n1))

def two_sided_fisher():
    rows = [("sex",12,3,10,2,"1.000"),
        ("aggravating_or_remission",10,5,5,7,"0.099"),
        ("relapsing_or_progressive",6,8,6,6,"0.781"),
        ("steroid_response",6,1,9,3,"0.684"),
        ("IVIG_response",7,0,3,4,"0.002")]
    out=[]
    for pivot,a,b,c,d,label in rows:
        cells=(a,b,c,d)
        all_probs={str(k):fish(*(x*k for x in cells)) for k in range(1,21)}
        def hits(k):
            a0=F(label)
            x=all_probs[str(k)]
            return a0-F(1,2000)<=x<a0+F(1,2000)
        out.append({"row":pivot,"printed_cells":cells,"printed_P":label,
                    "P_original":r12(all_probs["1"]),"P_original_exact":str(all_probs["1"]),
                    "P_scale2":r12(all_probs["2"]),"P_scale2_exact":str(all_probs["2"]),
                    "scale1_matches":hits(1),"scale2_matches":hits(2),
                    "uniform_multipliers_matching_this_row_1_to_20":[k for k in range(1,21) if hits(k)]})
    match_counts_original=sum(x["scale1_matches"] for x in out)
    match_counts_scale2=sum(x["scale2_matches"] for x in out)
    common=[k for k in range(1,21) if all(k in x["uniform_multipliers_matching_this_row_1_to_20"] for x in out)]
    assert (match_counts_original,match_counts_scale2,common)==(1,5,[2])
    assert fish(12,3,10,2)==fish(3,12,2,10) and fish(7,0,3,4)==fish(3,4,7,0)
    return {"rows":out,"matching_counts_at_scale1_and_2":[match_counts_original,match_counts_scale2],
            "all_rows_matching_common_multipliers_1_to_20":common}

points = [["m1","0.8","0.7","0.782","3.326"] ,
["m2","0.846","0.78","0.885","4.215"] ,
["m3","0.8","0.882","0.886","4.566"] ,
["m4","0.933","0.792","0.896","4.690"] ,
["m5","1","0.88","0.935","5.114"] ,
["m6","1","0.827","0.928","4.769"] ,
["m7","1","0.83","0.953","5.336"] ,
["m8","1","0.827","0.939","5.021"] ,
["m9","1","0.745","0.913","4.718"] ,
["m10","0.727","0.821","0.845","3.482"] ,
["u1","0.867","0.827","0.922","5.056"] ,
["u2","1","0.788","0.924","5.048"] ,
["u3","1","0.86","0.933","5.100"] ,
["u4","1","0.923","0.946","5.282"] ,
["u5","1","0.848","0.895","3.783"] ,
["u6","0.933","0.857","0.933","5.101"] ,
["u7","0.8","0.846","0.849","4.127"] ,
["u8","0.933","0.923","0.963","5.485"] ,
["u9","1","0.84","0.923","4.830"] ,
["u10","1","0.9","0.922","4.692"]]
def threshold(m,n,se,sp,auc):
    out=[]
    for tp,tn,w2 in product(grids(m,se),grids(n,sp),grids(2*m*n,auc)):
        if 2*tp*tn <= w2 <= 2*(m*n-(m-tp)*(n-tn)):
            out.append([m,n,tp,tn,w2])
    return out

def niu_points():
    out=[]
    for i,se,sp,auc,z in points:
        # Complete unweighted ROC by CMT-positive side, rank ties count half.
        full=threshold(15,53,se,sp,auc)
        point={"site":i,"Se":se,"Sp":sp,"AUC":auc,
               "CMT_positive_full_person_n9_Se_candidates":grids(9,se),
               "CMT_positive_full_side_n15_Se_candidates":grids(15,se),
               "CIDP_negative_full_side_n53_Sp_candidates":grids(53,sp),
               "compatible_sequences_side15_53":full}
        if i in ("m2","m10","u1","u5"):
            # Only integer and crossing-pair requirements, not reconstructing observations.
            any_set=[x for m,n in product(range(1,16),range(1,54)) for x in threshold(m,n,se,sp,auc)]
            point["positive_denominators_if_only_Se_m_at_most15"]=[m for m in range(1,16) if grids(m,se)]
            point["negative_denominators_if_only_Sp_n_at_most53"]=[n for n in range(1,54) if grids(n,sp)]
            point["feasible_sequences_under_side_cap"]=any_set
        out.append(point)
    full=[d["site"] for d in out if d["compatible_sequences_side15_53"]]
    m10=next(x for x in out if x["site"]=="m10")
    assert full==["m1","m4","m7","u10"]
    assert m10["feasible_sequences_under_side_cap"]==[[11,39,8,32,725]]
    return {"output_order_for_sequences":["n_CMT_positive","n_CIDP_negative","TP","TN","twice_pair_wins"],
            "sites_full_side_margins_compatible":full,
            "A10_median_empirical_AUC_of_sole_candidate":r12(F(725,858)),
            "A10_median_reverse_CMT_negative_Sp_denominators_up_to15":
                [n for n in range(1,16) if grids(n,m10["Sp"])],
            "participants_CMT_CIDP_HC":[9,28,14],"right_only_by_group":[3,3,10],
            "side_caps_CMT_CIDP_HC":[15,53,18],"sites":out}

def prevalences(s,t,q,v):
    return q*(1-t)/(s*(1-q)+q*(1-t)),t*(1-v)/(t*(1-v)+v*(1-s))

def ddec_yu():
    r={}
    decimal_quantum=F(1,10000)
    settings=[("thickness",("0.8421","0.7381","0.6960","0.8240")),
              ("area",("0.9474","0.8571","0.8180","0.9440"))]
    for label,v in settings:
        p=list(map(F,v))
        center=prevalences(*p)
        limits=list(zip(*(prevalences(*a) for a in product(*[(e-decimal_quantum/2,e+decimal_quantum/2) for e in p]))))
        r[label]={"printed_Se_Sp_PPV_NPV":v,
            "p_from_PPV_center":r12(center[0]),"p_from_NPV_center":r12(center[1]),
            "p_from_PPV_outer":[r12(min(limits[0])),r12(max(limits[0]))],
            "p_from_NPV_outer":[r12(min(limits[1])),r12(max(limits[1]))],
            "minimum_distance_between_rounded_prevalence_intervals":r12(min(limits[1])-max(limits[0]))}
        assert max(limits[0]) < min(limits[1])
    pos=[n for n in range(1,61) if all(grids(n,z[0],decimal_quantum) for _,z in settings)]
    neg=[n for n in range(1,61) if all(grids(n,z[1],decimal_quantum) for _,z in settings)]
    assert pos==[19,38,57] and neg==[42]
    r.update({"printed_total_patients":60,"possible_positive_margins_both_rows_up_to60":pos,
              "possible_negative_margins_both_rows_up_to60":neg,"minimal_joint_margins_within_search":min(pos)+min(neg),
              "available_splits_of_total60":[[m,n] for m,n in product(pos,neg) if m+n==60]})
    return r

def dcec_huang():
    # Main article Results threshold order. Table 5 heading explicitly pools the two positive groups.
    thresholds=[12.5,8.5,4.5,10.5,2.5]
    sens=["0.697","0.434","0.789","0.534","0.729"]
    spes=["0.711","0.868","0.658","0.895","0.474"]
    detailed=[{"cutoff_as_printed":t,"Se":s,"Se_in_203":grids(203,s),"Se_in_251":grids(251,s),
               "Sp":p,"Sp_in_38":grids(38,p)} for t,s,p in zip(thresholds,sens,spes)]
    assert [d["Se_in_251"] for d in detailed]==[[175],[109],[198],[134],[183]]
    assert [d["Sp_in_38"] for d in detailed]==[[27],[33],[25],[34],[18]]
    return {"groups_DPN_subclinical_neither":[203,48,38],"table5_heading_pools_203_and48":True,"rows":detailed}

def tan():
    tp,fn,fp,tn=25,3,(5+4),(15+16+30)-(5+4)
    assert [tp+fn,tn+fp]==[28,61]
    return {"table1_all_CIDP":34,"reported_typical_CIDP":28,
        "table2_positive_group": [tp,tp+fn],"table2_comparison_group_positives":[5,4,0],
        "published_Se_Sp_PPV_in_table4":[.893,.852,.735],
        "Se_Sp_PPV_from_table2":[r12(F(tp,tp+fn)),r12(F(tn,tn+fp)),r12(F(tp,tp+fp))],
        "positive_counts_matching_Se_89_3_percent_on_all34":grids(34,"0.893"),
        "sensitivity_range_if_unknown6_all_enter":[r12(F(tp,34)),r12(F(tp+6,34))]}

def main():
    return {"niu2017_table3_fisher":two_sided_fisher(),"niu2017_table2_ROC":niu_points(),
        "yu2021_abstract_counts":ddec_yu(),"huang2022_thresholds":dcec_huang(),"tan2023_subgroup":tan()}

if __name__=="__main__":
    result=dumps(main(),sort_keys=True,ensure_ascii=False,indent=2)+"\n"
    if "--check" in argv:
        if Path(__file__).with_name("results.json").read_bytes()!=result.encode():
            raise SystemExit("results.json differs")
    else:
        print(result,end="")
