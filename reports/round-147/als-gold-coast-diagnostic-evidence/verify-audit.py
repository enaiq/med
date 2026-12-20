#!/usr/bin/env python3
"""Aggregate-only bounds and independent reproduction of published diagnostic tables."""
import json
import math
import pathlib
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations


def band(s):
    e=F(1,2*10**len(s.partition(".")[2]))
    f=F(s)
    return f-e,f+e


def compatible_numerator(s,n):
    lo,hi=band(s)
    return [x for x in range(n+1) if lo<=F(100*x,n)<hi]


def bin_exact(x,y):
    n=x+y
    return min(1,F(2*sum(math.comb(n,i) for i in range(min(x,y)+1)),2**n))


def mcnemar_from_two_margins(x,y,n):
    intersects=range(max(0,x+y-n),min(x,y)+1)
    outcomes=[]
    for k in intersects:
        a,b=x-k,y-k
        sq=(a-b)**2/(a+b) if a+b else 0.
        outcomes.append([bin_exact(a,b),math.erfc(math.sqrt(sq/2))])
    return {"unique_aggregate_overlap_count":len(outcomes),
            "two_sided_exact_p_bounds":[min(a for a,b in outcomes),max(a for a,b in outcomes)],
            "asymptotic_without_correction_p_bounds":[min(b for a,b in outcomes),max(b for a,b in outcomes)]}


def sqrt_chi2_unpaired(marg,n):
    k=len(marg)
    a=F(sum(marg),k)
    b=n-a
    chis=float(sum((x-a)**2*(1/a+1/b) for x in marg)) if a and b else 0
    return {"X2":chis,"df":k-1,"p":math.erfc(math.sqrt(chis/2)) if k==2 else math.exp(-chis/2)}


def profiles_three_margins(marg,n):
    """Enumerate only synthetic joint-pattern profiles allowed by the three margins."""
    a,b,c=marg
    ans=Counter()
    for abc in range(min(marg)+1):
        for ab in range(min(a-abc,b-abc)+1):
            for ac in range(min(a-abc-ab,c-abc)+1):
                for bc in range(min(b-abc-ab,c-abc-ac)+1):
                    sa=a-abc-ab-ac
                    sb=b-abc-ab-bc
                    sc=c-abc-ac-bc
                    r1=sa+sb+sc
                    r2=ab+ac+bc
                    if r1+r2+abc<=n:
                        ans[(r1,r2)]+=1
    return ans


def exact_cochran_conditional(r1,r2,marg):
    """Finite exchangeability test conditional on each row total, using integer weights."""
    dd=Counter({(0,0,0):1})
    for caps,mask in [(r1,[(1,0,0),(0,1,0),(0,0,1)]),(r2,[(0,1,1),(1,0,1),(1,1,0)])]:
        for _ in range(caps):
            cc=Counter()
            for row,wt in dd.items():
                for e in mask:
                    cc[tuple(u+v for u,v in zip(row,e))]+=wt
            dd=cc
    obs=sum(i*i for i in marg)
    shift=(sum(marg)-r1-2*r2)//3
    return F(sum(w for x,w in dd.items() if sum((v+shift)**2 for v in x)>=obs),3**(r1+r2))


def q_three(marg,n):
    tot=sum(marg)
    top=2*(3*sum(x*x for x in marg)-tot*tot)
    ps=profiles_three_margins(marg,n)
    vals=[]
    for a,b in ps:
        abc=(tot-a-2*b)//3
        denom=3*tot-(a+4*b+9*abc)
        q=F(top,denom) if denom else 0.
        vals.append([q,math.exp(-q/2),exact_cochran_conditional(a,b,marg)])
    return {"tested_joint_histograms":sum(ps.values()),"distinct_row_total_profiles":len(ps),
            "Q_range":[min(x[0] for x in vals),max(x[0] for x in vals)],
            "Q_diff_df2_P_range":[min(x[1] for x in vals),max(x[1] for x in vals)],
            "conditional_exchangeability_exact_P_range":[min(x[2] for x in vals),max(x[2] for x in vals)]}


def shen_a(s):
    pos,neg=s["n_reference_ALS_nonALS"]
    rows={}
    for r in s["table3_rows_specificity"]:
        n=r["ref_negative_n"]
        g=[compatible_numerator(p,n) for p in r["vals"]]
        assert all(len(x)==1 for x in g)
        g=[x[0] for x in g]
        rows[r["label"]]={"true_negatives":g,"printed_P":r["print_P"],"n_nonALS":n,
                           "pairwise":{
                            str(i)+"_"+str(j):{**mcnemar_from_two_margins(g[i],g[j],n),"independent_pearson_reference":sqrt_chi2_unpaired([g[i],g[j]],n)}
                            for i,j in combinations(range(len(g)),2)},
                           "unpaired_pearson_reference":sqrt_chi2_unpaired(g,n)}
        if len(g)==3:
            rows[r["label"]]["three_paired_Cochran_Q_reference"]=q_three(g,n)
    X=s["table2_rEEC_strata_Awaji"]
    G=s["table2_rEEC_strata_GCC"]
    a=s["table2_rEEC_total"]
    assert a==[sum(x) for x in X]==[sum(x) for x in G]
    assert len(X)==len(G)==5
    assert s["table2_Awaji_total"]==[sum(x) for x in zip(*X)]
    assert s["table2_GCC_total"]==[sum(x) for x in zip(*G)]
    assert all(sum(x[2:])==0 for x in X[:2])
    strict_pred=[sum(a[:2]),sum(s["table2_Awaji_total"][:2])]
    broad_pred=[sum(a[:4]),sum(s["table2_Awaji_total"][:3]),s["table2_GCC_total"][0]]
    audit={}
    for label,ip,tn,pcts in [
        ("strict_R_A",strict_pred,rows["total_strict_R_A"]["true_negatives"],s["table3_total_sensitivity_a_R_A_pct"]),
        ("broad_R_A_G",broad_pred,rows["total_broad_R_A_G"]["true_negatives"],s["table3_total_sensitivity_b_R_A_G_pct"])]:
        it=[]
        for n_call,t,pct in zip(ip,tn,pcts):
            fp=neg-t
            tp=n_call-fp
            it.append({"index_positive":n_call,"TP_FN_FP_TN":[tp,pos-tp,fp,t],"implied_se_pct":F(100*tp,pos),
                       "printed_se_pct":pct,"tp_compatible_with_print":compatible_numerator(pct,pos)})
        audit[label]=it
    otp=a[-1]-rows["total_broad_R_A_G"]["true_negatives"][0]
    other_gc=compatible_numerator(s["section_results_no_rEEC_category_GCC_sensitivity_pct"],otp)
    assert len(other_gc)==1
    gg_in_others=G[-1][0]
    neg_gc_others=gg_in_others-other_gc[0]
    tn_both=rows["total_broad_R_A_G"]["true_negatives"][0]-neg_gc_others
    assert tn_both==rows["total_broad_R_A_G"]["true_negatives"][2]
    lhs=[sum(x) for x in zip(*s["table2_without_EMG_rEEC_strata_Awaji_printed"])]
    rhs=s["table2_without_EMG_Awaji_margins"]
    gc_als_specificity_diff=[neg_gc_others,0]
    return {
      "specificity_comparison_bounds":rows,
      "TP_FN_FP_TN_audit_by_threshold":audit,
      "strict_rEEC_positive_is_nested_in_Awaji_in_table2":True,
      "strict_R_A_sensitivity_McNemar_control":bin_exact(0,audit["strict_R_A"][1]["TP_FN_FP_TN"][0]-audit["strict_R_A"][0]["TP_FN_FP_TN"][0]),
      "other_rEEC_group_conditional_deductions":{
       "reference_ALS_n":otp,"GCC_TP_unique_if_printed_sensitivity_same_set":other_gc[0],
       "GCC_positive_total":gg_in_others,"GCC_FP_in_other_group":neg_gc_others,
       "rEEC_and_GCC_negative_agreement_among_nonALS":tn_both,
       "true_negative_exact_mcnemar_P_given_same_other_set":bin_exact(*gc_als_specificity_diff),
       "true_positive_exact_mcnemar_P_given_same_other_set":bin_exact(G[-2][1],other_gc[0])},
      "without_EMG_table2_Awaji_row_vs_column":{
       "sum_subrows":lhs,"printed_total_line":rhs,"difference_marginal_minus_row_sum":[x-y for x,y in zip(rhs,lhs)],
       "printed_definite_subrow_size":s["table2_without_EMG_rEEC_definite_n"]}
    }


def stable(x):
    if isinstance(x,(float,F)):
        return float(format(float(x),".13g"))
    if isinstance(x,dict):
        return {k:stable(v) for k,v in x.items()}
    if isinstance(x,list):
        return [stable(v) for v in x]
    return x


def main():
    d=json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(pathlib.Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    o=shen_a(d["shen_2021"])
    assert o["TP_FN_FP_TN_audit_by_threshold"]["broad_R_A_G"][1]["tp_compatible_with_print"]==[991]
    assert o["TP_FN_FP_TN_audit_by_threshold"]["broad_R_A_G"][1]["TP_FN_FP_TN"][0]==992
    assert o["specificity_comparison_bounds"]["total_broad_R_A_G"]["pairwise"]["1_2"]["two_sided_exact_p_bounds"][0]==F(1,4)
    assert o["specificity_comparison_bounds"]["total_strict_R_A"]["true_negatives"]==[16,15]
    o["external_publication_context_transcribed"]=d["external_summary"]
    print(json.dumps(stable(o),ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
