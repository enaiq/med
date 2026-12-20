#!/usr/bin/env python3
"""Offline checks on published aggregate prediction and margin tables."""
import itertools
import json
import math
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from statistics import NormalDist

D=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
Z=NormalDist().inv_cdf(.975)


def pct(num,den):
    return 100*num/den


def good(x,string):
    v=Decimal(string)
    half=Decimal(5).scaleb(v.as_tuple().exponent-1)
    return Fraction(v-half)<=x<=Fraction(v+half)


def fracpass(num,den,p):
    return good(Fraction(100*num,den),p)


def pairs(p,n):
    return [[a,b] for b in range(1,n+1) for a in range(b+1) if fracpass(a,b,p)]


def records(seq,k):
    return [[a,b,c,d] for [a,b],[c,d] in itertools.product(*seq) if b+d<=k]


def p_pearson(a,b,c,d):
    n=a+b+c+d
    num=n*(a*d-b*c)**2
    den=(a+b)*(c+d)*(a+c)*(b+d)
    if not den:
        return None
    x=num/den
    return {"chi2":r8(x),"two_sided_p":r8(math.erfc(math.sqrt(x/2)))}


def p_fisher(a,b,c,d):
    n=a+b+c+d;m=a+b;k=a+c
    if n==0:return None
    w=[math.comb(k,x)*math.comb(n-k,m-x) for x in range(max(0,m+k-n),min(m,k)+1)]
    target=math.comb(k,a)*math.comb(n-k,b)
    return r10(sum(x for x in w if x<=target)/math.comb(n,m))


def r8(x):return round(x,8)
def r10(x):return round(x,10)


def cat_metrics(tp,fn,tn,fp):
    sens=tp/(tp+fn); spec=tn/(tn+fp)
    return {"sensitivity_pct":r8(100*sens),"specificity_pct":r8(100*spec),
            "youden":r8(sens+spec-1),"binary_score_auc":r8((sens+spec)/2)}


def tabtests(a,n,m,j):
    return {"Pearson":p_pearson(a,n-a,m,j-m),"Fisher_two_sided":p_fisher(a,n-a,m,j-m)}


def conf_limits(lo,hi,n):
    se=math.log(hi/lo)/(2*Z)
    se_limit=math.log((hi+.005)/(lo-.005))/(2*Z)
    return {"log_CI_implied_se":r8(se),"max_se_allowing_2_decimal_endpoint_rounding":r8(se_limit),
            "geometric_center":r8(math.sqrt(lo*hi)),
            "binary_predictor_unweighted_Wald_minimum_se":r8(4/math.sqrt(n)),
            "minimum_n_under_this_bound_using_max_compatible_se":math.ceil((4/se_limit)**2)}


def paired(a,b,n):
    out=[]
    for both in range(max(0,a+b-n),min(a,b)+1):
        c=a-both; d=b-both; k=c+d
        point=(c-d)**2/k if k else 0.
        exact=min(1.,2*sum(math.comb(k,i) for i in range(min(c,d)+1))/(2**k)) if k else 1.
        out.append({"discordant_total":k,"McNemar_chi2_uncorrected":r8(point),
                   "McNemar_asymptotic_p":r8(math.erfc(math.sqrt(point/2))),
                   "McNemar_conditional_exact_two_tail_p":r8(exact)})
    return out


def t_bounds(diff,sd,allowed):
    m={"welch":0.,"pooled":0.}
    for a,b in allowed:
        sd1,sd2=sd
        t1=diff/math.sqrt(sd1**2/a+sd2**2/b)
        t2=diff/math.sqrt(((a-1)*sd1**2+(b-1)*sd2**2)/(a+b-2)*(1/a+1/b))
        m["welch"]=max(m["welch"],t1);m["pooled"]=max(m["pooled"],t2)
    return {k:r8(v) for k,v in m.items()}


def auc_from_rank(strata,rank):
    np=sum(p for p,n in strata);nn=sum(n for p,n in strata)
    twice=0
    for i,(p,n) in enumerate(strata):
        for j,(_,q) in enumerate(strata):
            twice+=p*q*(2 if rank[i]>rank[j] else int(rank[i]==rank[j]))
    return Fraction(twice,2*np*nn)


def fang(ZF):
    n,k,m=ZF["n"],ZF["function_improved"],ZF["rout_n"]
    improved=ZF["rout_function_improved"]
    candidates=[x for x in records([pairs(ZF["tap_positive_function_rate"],m),pairs(ZF["tap_negative_function_rate"],m)],m) if x[0]+x[2]==improved and x[1]+x[3]==m]
    assert len(candidates)==1
    a,b,c,d=candidates[0]
    assert d==n-ZF["tap_positive"]
    rout_high=[(p,q) for p,q in pairs(ZF["rout_high_function_rate"],m) if p==improved]
    assert len(rout_high)==1
    e,f=rout_high[0]
    tp=[x for x in range(improved+1) if fracpass(x,improved,ZF["joint_sensitivity"])]
    tn=[x for x in range(m-improved+1) if fracpass(x,m-improved,ZF["joint_specificity"])]
    assert len(tp)==len(tn)==1
    total_controls=m-improved
    a_tap_pos=b-a
    a_rout_high=f-e
    aucs=set(); candidates_match_auc=set(); candidates_match_all=set()
    possible_cross=0
    for x in range(max(0,a_tap_pos+a_rout_high-total_controls),min(a_tap_pos,a_rout_high)+1):
        # Complete-case margins only. The unreported joint-count cells are not output.
        groups=[(a,x),(c,a_rout_high-x),(0,a_tap_pos-x),(0,total_controls-a_rout_high-a_tap_pos+x)]
        possible_cross+=1
        for rank in ([3,2,1,0],[3,1,2,0],[2,1,1,0]):
            au=auc_from_rank(groups,rank)
            aucs.add(au)
            if good(au,ZF["joint_auc"]):
                candidates_match_auc.add(au)
                for cut in set(rank):
                    xTP=sum(p for (p,q),level in zip(groups,rank) if level>=cut)
                    xTN=sum(q for (p,q),level in zip(groups,rank) if level<cut)
                    if xTP==tp[0] and xTN==tn[0]:
                        candidates_match_all.add(au)
    unc=n-m;out=k-improved
    return {"rout_complete_Tap_positive_rate_fraction":[a,b],
            "rout_complete_Tap_negative_rate_fraction":[c,d],
            "Rout_high_improvement_fraction":[e,f],
            "Rout_low_improvement_fraction":[0,m-f],
            "conditional_Tap_full_positive_fraction":[k-c,ZF["tap_positive"]],
            "conditional_Tap_full_negative_fraction":[c,d],
            "conditional_Rout_unmeasured_Tap_positive_count":ZF["tap_positive"]-b,
            "conditional_Rout_unmeasured_count":unc,"conditional_Rout_unmeasured_improved_count":out,
            "conditional_Rout_unmeasured_not_improved_count":unc-out,
            "complete_Tap_binary_metrics":cat_metrics(a,improved-a,m-improved-a_tap_pos,a_tap_pos),
            "complete_Rout_binary_metrics":cat_metrics(e,improved-e,m-improved-a_rout_high,a_rout_high),
            "joint_mathematically_compatible_sens_sp_working_point":cat_metrics(tp[0],improved-tp[0],tn[0],m-improved-tn[0]),
            "gain_TN_vs_Tap_given_same_complete_analysis":tn[0]-(m-improved-a_tap_pos),
            "joint_aggregate_cross_tabulations_count":possible_cross,
            "joint_monotone_binary_score_auc_range":[r8(float(min(aucs))),r8(float(max(aucs)))],
            "joint_auc_reproducing_all_three_print_metrics":[r8(float(a)) for a in sorted(candidates_match_all)],
            "joint_auc_reproducing_printed_auc_only":[r8(float(a)) for a in sorted(candidates_match_auc)],
            "full_group_Tap_plus_count_matching_printed_90": [i for i in range(ZF["tap_positive"]+1) if fracpass(i,ZF["tap_positive"],ZF["tap_positive_function_rate"])],
            "Rout_high_vs_low_tests":tabtests(e,f,0,m-f)}


def main():
    y=D["ye"];n=y["n"]
    tab2=[]
    signs={"objective":set(range(1,y["nominal_groups"]["objective"]+1)),
           "subjective":set(range(1,y["nominal_groups"]["subjective"]+1))}
    for group,listed in y["table1_percentage_fingerprints"].items():
        for p in listed.values(): signs[group]&={d for _,d in pairs(p,y["nominal_groups"][group])}
    rowset=lambda p: {b for a,b in pairs(p,n)}
    common_3=sorted(set.intersection(*[rowset(r[1]) for r in y["prose_3m_rates"]]))
    audit_groups={g:sorted(v) for g,v in signs.items()}
    hypothesis_subgroup_only=[r for r in y["table2_rates"] if r["row"] not in ("cognition_improvement_3m","cognition_improvement_12m")]
    for g in signs:
        for row in hypothesis_subgroup_only:
            k=row[g]
            if len(k)==3: signs[g]&={d for _,d in pairs(k[0],y["nominal_groups"][g])}
    for row in y["table2_rates"]:
        out={"row":row["row"],"printed_p":row["p"]}
        for g in ("objective","subjective"):
            vals=row[g]
            if len(vals)==1:out[g]={"printed_non_numeric":vals[0]};continue
            p,c,m=vals
            out[g]={"printed_pct":p,"printed_fraction":[c,m],"pct_recomputed":r8(pct(c,m)),
                    "printed_fraction_compatible":fracpass(c,m,p),
                    "candidate_fractions_using_latent_denominators":[q for q in pairs(p,n) if q[1] in signs[g]]}
        if all(len(row[k])==3 for k in ["objective","subjective"]):
            _,a,b=row["objective"];_,c,d=row["subjective"]
            out["unadjusted_2x2_using_printed_counts"]=tabtests(a,b,c,d)
        tab2.append(out)
    ROC=[]
    for lab,auc,p1,p2,j in y["table5_ROC"]:
        seq=pairs(p1,150),pairs(p2,150)
        possible=records([pairs(p1,n),pairs(p2,n)],n)
        ROC.append({"label":lab,"printed_AUC":auc,"sensitivity_pct":p1,"specificity_pct":p2,
                    "bound_min_total":min(x[1] for x in seq[0])+min(x[1] for x in seq[1]),
                    "pairs_with_total_lte_32":possible,
                    "pairs_with_exact_total_32":[x for x in possible if x[1]+x[3]==32],
                    "youden_from_printed_percentages":r8((float(p1)+float(p2))/100-1),
                    "printed_youden":j})
    rpa=records([pairs(p,n) for p in y["reported_clinical_group_test_rates"]],n)
    assert len(rpa)==1
    f=D["fang"]
    def row_check(form):
        return [{"row":name,"printed_pct":p,"printed_fraction":[a,b],"actual_pct":r8(pct(a,b)),
                 "pct_compatible":fracpass(a,b,p),"possible_fractions_n_lte_32":pairs(p,n)} for name,p,a,b in form]
    out={"Ye":{
            "latent_table1_n_by_group":audit_groups,
            "latent_table1_and_first_table2_n_by_group":{g:sorted(v) for g,v in signs.items()},
            "same_D_3m_percentages":common_3,"3m_disclosed_counts":row_check(y["prose_3m_rates"]),
            "12m_disclosed_topline":row_check(y["prose_12m_rates"]),
            "table3_two_positive_controls":row_check(y["table3_controls"]),
            "table2_checks":tab2, "paired_3m_12m_possible_discordance_models":paired(23,26,n),
            "unpaired_3m_12m_tests_for_comparison_only":tabtests(23,n,26,n),
            "text_89_3_33_3_joint_candidates":rpa,"text_89_3_33_3_from_unique_counts":tabtests(rpa[0][0],rpa[0][1],rpa[0][2],rpa[0][3]),
            "abstract_Tap_inactive_effect_13_7_fractions_n_lte_32":pairs(y["reported_negative_positive_tap_postoperative_rates"][0],n),
            "table4_log_Wald_check":{lab:conf_limits(lo,hi,n) for lab,oo,lo,hi,p in y["table4_ORs"]},
            "table5_integer_ROC":ROC,
            "table6_t_bound_given_printed_rounding":{d[0]:t_bounds(abs(d[1]-d[3])+.1,[d[2]-.05,d[4]-.05],[tuple(y["table6_n"])]) for d in y["table6_mean_sd"]},
            "ADL_t_bound_n_lte_32":t_bounds(abs(y["reported_ADL_effective_vs_ineffective"]["means"][0]-y["reported_ADL_effective_vs_ineffective"]["means"][1])+.1,
                      [s-.05 for s in y["reported_ADL_effective_vs_ineffective"]["std_devs"]],[(a,b) for a in range(2,n-1) for b in range(2,n-1) if a+b<=n]),
            "complication_4_of_32_pct":r8(pct(4,32)),"complication_4_of_28_pct":r8(pct(4,28)),
        },"Fang":fang(f),
        "SINPHONI":{q[0]:{"metrics":cat_metrics(*q[1:5]),"original_rates":q[5:]} for q in D["ishi"]["table2"]},
        "EU_Feletti_source_counts":{"recruited":D["europe"]["initial_recruited"],"12m_followup":D["europe"]["n_at_12_month"],"revision_rate_reported":D["europe"]["one_year_additional_surgery_reported_pct"]}}
    assert out["Ye"]["latent_table1_n_by_group"]=={"objective":[16],"subjective":[12]}
    assert out["Ye"]["same_D_3m_percentages"]==[28]
    assert not out["Ye"]["table5_integer_ROC"][0]["pairs_with_total_lte_32"]
    print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))


if __name__=="__main__":
    main()
