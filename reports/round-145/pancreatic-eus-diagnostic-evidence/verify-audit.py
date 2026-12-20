#!/usr/bin/env python3
"""Aggregate-only, dependency-free diagnostic audit."""
import json
import math
import pathlib
import sys
from fractions import Fraction as F
from math import comb


def print_matches(x, s):
    s = str(s)
    h = F(1, 2 * 10**len(s.partition(".")[2]))
    return F(s)-h <= x < F(s)+h


def binary_metrics(tp, fn, fp, tn):
    def pct(a, b):
        return F(100*a, b) if b else None
    return [pct(tp+tn,tp+tn+fp+fn),pct(tp,tp+fn),pct(tn,tn+fp),pct(tp,tp+fp),pct(tn,tn+fn)]


def fisher(a,b,c,d):
    n = a+b+c+d
    r = a+b
    k = a+c
    point = comb(k,a)*comb(n-k,r-a)
    nums = [comb(k,z)*comb(n-k,r-z) for z in range(max(0,r-(n-k)),min(r,k)+1)]
    return float(F(sum(x for x in nums if x <= point),comb(n,r)))


def mc_exact(a,b):
    n=a+b
    return min(1,float(F(2*sum(comb(n,i) for i in range(min(a,b)+1)),2**n)))


def matched_range(ra,rb,n):
    pts = [mc_exact(ra-x,rb-x) for x in range(max(0,ra+rb-n),min(ra,rb)+1)]
    return {"min_max_exact_P":[min(pts),max(pts)],"compatible_paired_tables":len(pts)}


def root(f,target,increase):
    a,b=0.,1.
    for _ in range(60):
        m=(a+b)/2
        if (f(m)<target)==increase:
            a=m
        else:
            b=m
    return (a+b)/2


def exact_ci95(k,n):
    def prob(p,i):
        return comb(n,i)*p**i*(1-p)**(n-i)
    lo=root(lambda p:sum(prob(p,i) for i in range(k,n+1)),.025,True) if k else 0.
    hi=root(lambda p:sum(prob(p,i) for i in range(k+1)),.025,False) if k<n else 1.
    return [100*lo,100*hi]


def breslow_day(tt):
    theta=sum(a*d/sum(t) for t in tt for a,b,c,d in [t])/sum(b*c/sum(t) for t in tt for a,b,c,d in [t])
    y=[]
    for a,b,c,d in tt:
        r=a+b
        c1,c2=a+c,b+d
        lo,hi=max(0,r-c2),min(r,c1)
        for _ in range(60):
            x=(lo+hi)/2
            if x*(c2-r+x)<theta*(r-x)*(c1-x):
                lo=x
            else:
                hi=x
        x=(lo+hi)/2
        var=1/sum(1/u for u in [x,r-x,c1-x,c2-r+x])
        y.append((a-x,var))
    u=sum(e*e/v for e,v in y)
    tarone=u-(sum(e for e,v in y)**2/sum(v for e,v in y))
    return {"common_MH_OR_FNA_vs_FNB":theta,"standard_chi_square_df1":u,
            "standard_P":math.erfc(math.sqrt(u/2)),
            "Tarone_chi_square_df1":tarone,"Tarone_P":math.erfc(math.sqrt(tarone/2))}


def exact_heterogeneity_two_strata(tt):
    """Condition on both stratum margins and on the sum of FNA correct counts."""
    b=[(a,a+z,a+c,z+d) for a,z,c,d in tt]
    total=sum(a for a,r,c1,c2 in b)
    pp=[]
    for x in range(max(0,b[0][1]-b[0][3]),min(b[0][1],b[0][2])+1):
        xs=[x,total-x]
        if all(max(0,r-c2)<=y<=min(r,c1) for y,(a,r,c1,c2) in zip(xs,b)):
            pp.append((x,math.prod(comb(c1,y)*comb(c2,r-y) for y,(a,r,c1,c2) in zip(xs,b))))
    z=sum(w for _,w in pp)
    x=b[0][0]
    w=dict(pp)[x]
    upper=F(sum(k for y,k in pp if y>=x),z)
    lower=F(sum(k for y,k in pp if y<=x),z)
    return {"possible_aggregate_tables":len(pp),"two_sided_probability_order":float(F(sum(t for _,t in pp if t<=w),z)),
            "two_times_smaller_one_sided":float(min(1,2*min(upper,lower)))}


def a_ruijin(s):
    ci={"nonboundary_intervals_checked":0,"nonboundary_intervals_matched":0,"boundary":[],
        "all_recomputed":{}}
    for m in s["path"]:
        name=m["name"]
        ci["all_recomputed"][name]=[]
        two=[]
        for i,(n,mp,r) in enumerate(zip(s["final_n_FNA_FNB"],s["reference_malignant_FNA_FNB"],m["num_correct"])):
            tn=n-mp
            tp=r-tn
            fn=mp-tp
            p=[(r,n),(tp,mp),(tn,tn),(tp,tp),(tn,tn+fn)]
            assert print_matches(F(100*tp,mp),str(m["se_pct"][i]))
            two.append(p)
            q=[]
            for j,((k,den),printed) in enumerate(zip(p,m["ci95_pct"][i])):
                lim=exact_ci95(k,den)
                observed=[round(x,1) for x in lim]
                q.append({"metric":["accuracy","sensitivity","specificity","PPV","NPV"][j],
                          "numerator":k,"denominator":den,"point_pct":float(F(100*k,den)),
                          "printed_95CI_pct":printed,"exact_95CI_pct":lim,
                          "matches_print_1decimal":observed==printed})
                if k==den:
                    ci["boundary"].append([name,["FNA","FNB"][i],q[-1]["metric"],den,lim[0]])
                else:
                    ci["nonboundary_intervals_checked"]+=1
                    ci["nonboundary_intervals_matched"]+=observed==printed
            ci["all_recomputed"][name].append({"TP_FN_FP_TN":[tp,fn,0,tn],"metrics":q})
        for (x,n),(y,o),expected in zip(*two,m["between_FNA_FNB_fisher_P"]):
            assert round(fisher(x,n-x,y,o-y),3)==expected
    paired=[]
    for i in range(2):
        cy,hi,u=[x["num_correct"][i] for x in s["path"]]
        # The publication uses OR positivity. No index strategy has a false positive.
        inter=cy+hi-u
        pairs=[[u-cy,0],[u-hi,0],[hi-inter,cy-inter]]
        result=[mc_exact(*p) for p in pairs]
        assert [round(x,3) for x in result]==s["paired_P_in_group_order_OR_vs_cyto_OR_vs_hist_hist_vs_cyto"][i]
        paired.append({"pairs_only_A_only_B":pairs,"exact_P":result})
    by_modifier={}
    table3_fisher={}
    for label,rows in s["table4_FNA_then_FNB_pair_correct_and_n"].items():
        tt=[]
        for (a,n),(c,m) in rows:
            tt.append([a,n-a,c,m-c])
        assert [[a+c,a+b+c+d] for a,b,c,d in tt]==s["table3_effects_aggregate_correct_and_n"][label]
        (x,n),(y,m)=s["table3_effects_aggregate_correct_and_n"][label]
        table3_fisher[label]=fisher(x,n-x,y,m-y)
        assert round(table3_fisher[label],3)==(1 if label=="passes" else .774)
        bd=breslow_day(tt)
        assert round(bd["standard_P"],3)==s["table4_reported_homogeneity_P"][label]
        by_modifier[label]={"Breslow_Day":bd,"exact_conditional":exact_heterogeneity_two_strata(tt),
                         "per_stratum_Fisher":[fisher(*t) for t in tt],
                         "cross_product_OR_FNA_FNB":[float(F(a*d,b*c)) if b*c else None for a,b,c,d in tt]}
        if label=="location":
            perturb=[tt[0],tt[1][:2]+[tt[1][2]-1,tt[1][3]+1]]
            by_modifier[label]["perturb_one_aggregate_tail_correct_as_wrong"]=breslow_day(perturb)
    return {"intervals":ci,"within_needle_paired_controls":paired,"effect_modifier_comparisons":by_modifier,"table3_unstratified_Fisher":table3_fisher,
            "minimum_size_vs_site_membership_disagreements_by_group":[abs(sum_at_size[1]-sum_at_loc[1]) 
                 for sum_at_size,sum_at_loc in zip(s["table4_FNA_then_FNB_pair_correct_and_n"]["size"][0],
                                                   s["table4_FNA_then_FNB_pair_correct_and_n"]["location"][0])]}


def b_tang(s):
    hi,lo=s["surgical_reference_positive_negative"]
    n=hi+lo
    assert n-s["FNA_completed"]==s["FNA_incomplete"]
    poss={}
    ret_n=s["FNA_completed"]
    for key,sz,possible_prediction in [
        ("FNA",ret_n,s["FNA_result_positive_negative"]),("EG",n,s["EG_result_positive_negative"]),("combined",n,None)]:
        vals=[]
        for p in range(max(1,sz-lo),min(hi,sz-1)+1):
            neg=sz-p
            for tp in range(p+1):
                for tn in range(neg+1):
                    row=[tp,p-tp,neg-tn,tn]
                    if possible_prediction and possible_prediction!=[row[0]+row[2],row[1]+row[3]]:
                        continue
                    if all(x is not None and print_matches(x,y) for x,y in zip(
                         binary_metrics(*row),s["accuracy_sens_spec_pct"][key])):
                        vals.append(row)
        poss[key]=vals
    assert all(len(v)==1 for v in poss.values())
    f,e,u=[poss[v][0] for v in ["FNA","EG","combined"]]
    true_pos_in_ret=f[0]+f[1]
    true_neg_in_ret=f[2]+f[3]
    assert true_pos_in_ret==hi and true_neg_in_ret<=lo
    tn_u_ret=[max(0,u[3]-(lo-true_neg_in_ret)),min(true_neg_in_ret,u[3])]
    correct_vals=[u[0]+y for y in range(tn_u_ret[0],tn_u_ret[1]+1)]
    return {"TP_FN_FP_TN":poss,
            "reference_positive_negative_outside_FNA_completers":[hi-true_pos_in_ret,lo-true_neg_in_ret],
            "FNA_result_coverage_pct":100*ret_n/n,
            "FNA_intent_to_diagnose_confirmed_correct_if_all_incomplete_are_unsuccessful":f[0]+f[3],
            "combined_correct_on_same_FNA_completers":correct_vals,
            "combined_vs_FNA_only_mcnemar_by_possible_combined_correct":
                {x:matched_range(f[0]+f[3],x,ret_n) for x in correct_vals},
            "combined_vs_EG_exact_pair_bounds":{
                "accuracy":matched_range(e[0]+e[3],u[0]+u[3],n),
                "sensitivity":matched_range(e[0],u[0],hi),
                "specificity":matched_range(e[3],u[3],lo)},
            "two_test_rules_compatible_with_public_counts":{
                "OR":u[2]>=e[2] and u[0]>=e[0],
                "AND":u[0]<=e[0] and u[0]<=f[0],
                "keep_FNA_when_available_rescue_only_incomplete_using_EG":u[0]==f[0]},
            }


def c_liu(s):
    n=s["reference_n"]
    acc,se,sp,ppv=s["abstract_Acc_Se_Sp_PPV_pct"]
    ncorrect=[k for k in range(n+1) if print_matches(F(100*k,n),acc)]
    poss=[]
    for p in range(1,n):
        for tp in range(p+1):
            for tn in range(n-p+1):
                row=binary_metrics(tp,p-tp,n-p-tn,tn)
                if all(x is not None and print_matches(x,y) for x,y in zip(row,[acc,se,sp,ppv])):
                    poss.append([tp,p-tp,n-p-tn,tn])
    grid=[[k,p,n-p+k] for p in range(1,n) for k in range(p+1) if print_matches(F(100*k,p),se)]
    return {"correct_counts_matching_accuracy_only":ncorrect,
            "TP_positive_n_correct_if_specificity_100_and_printed_Se":grid,"full_compatible_tables":poss}


def d_shandong(s):
    rows=[]
    for q in s["groups"]:
        tp,p=q["se"];tn,ng=q["sp"]
        fp,fn=ng-tn,p-tp
        assert p+ng==q["consecutive_n"]
        assert q["ppv"]==[tp,tp+fp] and q["npv"]==[tn,tn+fn] and q["acc"]==[tp+tn,q["consecutive_n"]]
        rows.append({"group":q["name"],"TP_FN_FP_TN":[tp,fn,fp,tn],"printed_abstract_malignant_count":q["abstract_appears_benign_malignant"][1],
                    "reference_positive":p,"index_positive":tp+fp})
    return rows


def stable(x):
    if isinstance(x,float):
        return float(format(x,".13g"))
    if isinstance(x,dict):
        return {k:stable(v) for k,v in x.items()}
    if isinstance(x,list):
        return [stable(v) for v in x]
    return x


def main():
    d=json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(pathlib.Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    a,b,c,e=[f(d[k]) for f,k in [(a_ruijin,"study_A_ruijin"),(b_tang,"study_B_tang"),(c_liu,"study_C_liu"),(d_shandong,"study_D_shandong")]]
    assert a["intervals"]["nonboundary_intervals_checked"]==a["intervals"]["nonboundary_intervals_matched"]==18
    assert len(a["intervals"]["boundary"])==12
    assert b["combined_correct_on_same_FNA_completers"]==[63,64,65]
    assert c["full_compatible_tables"]==[]
    print(json.dumps(stable({"ruijin":a,"tang":b,"liu":c,"shandong":e,"citation_path_transcribed":d["citation_path"]}),ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
