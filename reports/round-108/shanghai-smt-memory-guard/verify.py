#!/usr/bin/env python3
"""Reproduce printed-aggregate arithmetic; no person-level records or third-party deps."""
from decimal import Decimal as D, ROUND_HALF_EVEN
from itertools import product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
E=lambda x: D(str(x))
def fmt(x, places=8):
    return str(x.quantize(D(1).scaleb(-places), rounding=ROUND_HALF_EVEN))
def rchoices(p, n):
    """Given a percentage printed to nearest .01 percentage point, inclusive ties."""
    p=int(D(p)*100)
    lo=max(0,((2*p-1)*n+19999)//20000)
    hi=min(n,((2*p+1)*n)//20000)
    return list(range(lo,hi+1))
def frac_choices(r,n):
    """Given a proportion printed to nearest .01, inclusive ties."""
    r=int(D(r)*100)
    lo=max(0,((2*r-1)*n+199)//200)
    hi=min(n,((2*r+1)*n)//200)
    return list(range(lo,hi+1))
def rounded_pct(k,n,digits=2):
    return fmt(100*D(k)/n,digits)
def pctbox(s):
    p=D(s)/100
    return max(D(0),p-D(".00005")), min(D(1),p+D(".00005"))
def extrema(xs): return [min(xs),max(xs)]
def outbounds(xs): return [fmt(x) for x in xs]


def xiao(z):
    all_values=[p for t in ("table4","table5") for a in z[t].values() for p in a]
    nmax=z["published_n"]
    any_tie=[n for n in range(1,nmax+1) if all(rchoices(s,n) for s in all_values)]
    bank_even=[n for n in any_tie if all(any(rounded_pct(k,n)==s for k in rchoices(s,n)) for s in all_values)]
    assert any_tie==bank_even==[160,320]
    a,se,sp=z["mg_acc_se_sp_pct"]
    cm=[]
    # The diagnostic triplet alone permits 80, then comparison-grid jointly requires n=160 or 320.
    for n in range(2,nmax+1):
        allowed_a=rchoices(a,n)
        if allowed_a:
            for pos in range(max(1,n-z["moca_normal_n"]),min(n-1,z["moca_high_risk_n"])+1):
                neg=n-pos
                for tp,tn in product(rchoices(se,pos),rchoices(sp,neg)):
                    if tp+tn in allowed_a:
                        n_d=D(n)
                        pe=(D(pos)*(tp+neg-tn)+D(neg)*(tn+pos-tp))/n_d**2
                        kap=((tp+tn)/n_d-pe)/(1-pe)
                        cm.append({"n":n,"TP":tp,"FN":pos-tp,"TN":tn,"FP":neg-tn,"kappa":fmt(kap),
                                   "in_common_accuracy_grid":n in any_tie})
    assert [(x["n"],x["TP"],x["FN"],x["TN"],x["FP"]) for x in cm]==[
        (80,33,3,42,2),(160,66,6,84,4),(240,99,9,126,6),(320,132,12,168,8)]
    good_counts={name:{
        k:[rchoices(s,160)[0] for s in row] for k,row in z[name].items()
    } for name in ("table4","table5")}
    exact_response= [n for n in range(nmax,500) if nmax in rchoices(z["recruitment_fraction_pct"],n)]
    assert not exact_response
    return {"printed_accuracy_cells":len(all_values),"unique_accuracy_values":len(set(all_values)),
            "common_n_even_and_any_nearest_tie":[160,320],
            "correct_count_at_n160":good_counts,"benchmark_test_n_at_exact_30_percent":str(nmax*D(".3")),
            "implied_test_share_pct_if_all_unique_people":{str(n):rounded_pct(n,nmax,4) for n in any_tie},
            "compatible_triplet_confusion_matrices":cm,
            "response_with_333_adjacent_denominators":[[n,rounded_pct(nmax,n,4)] for n in (368,369)],
            "pool_label_count_matches":z["moca_high_risk_n"]+z["moca_normal_n"]==nmax}


def quartile_lower_rank(n,p):
    # Lower participating 1-based order statistic in each of the nine common
    # Hyndman--Fan sample-quantile types. Here ranks are strictly interior.
    from decimal import ROUND_FLOOR, ROUND_CEILING
    np=D(n)*p
    floor=lambda h:int(h.to_integral_value(rounding=ROUND_FLOOR))
    ceil=lambda h:int(h.to_integral_value(rounding=ROUND_CEILING))
    return min(ceil(np),ceil(np),int(np.to_integral_value(rounding=ROUND_HALF_EVEN)),
               floor(np),floor(np+D(".5")),floor((n+1)*p),floor((n-1)*p+1),
               floor((D(n)+D(1)/3)*p+D(1)/3),floor((D(n)+D(".25"))*p+D(".375")))


def wang_marginal_quantiles(z):
    n=z["counts"]["MCI"]
    n_below_q3=quartile_lower_rank(n,D(".75"))
    assert n_below_q3==104
    # Integer score: if the printed P75 is r, the lower contributing order
    # statistic is <= r even if P75 might have been rounded up/down to r.
    assert z["table1_moca_median_q1_q3"]["MCI"][-1] <= 24
    assert z["table1_mci_smt_median_q1_q3"][-1] <= 8
    assert all(x[0]<=25 and x[1]<=24 for k,x in z["table1_moca_median_q1_q3"].items()
               if k in ("NC","SCD"))
    ncontrol=z["counts"]["NC"]+z["counts"]["SCD"]
    median_floor=sum(quartile_lower_rank(z["counts"][g],D(".5")) for g in ("NC","SCD"))
    q1_floor=sum(quartile_lower_rank(z["counts"][g],D(".25")) for g in ("NC","SCD"))
    assert (median_floor,q1_floor,ncontrol)==(138,69,276)
    empirical={}
    for label in ("MoCA_le_25","MoCA_le_24","SMT_le_8"):
        p=z["table2"][label][0]
        allpairs=[(k,i) for i in range(1,n+1) for k in rchoices(p,i)]
        validpairs=[(k,i) for k,i in allpairs if i-k<=n-n_below_q3]
        empirical[label]={"TP_n_over_any_MCI_subsets":allpairs,
                          "TP_n_compatible_with_quartile_FN_cap":validpairs}
    assert empirical["MoCA_le_25"]["TP_n_over_any_MCI_subsets"]==[]
    assert empirical["MoCA_le_24"]["TP_n_compatible_with_quartile_FN_cap"]==[(25,48)]
    assert empirical["SMT_le_8"]["TP_n_compatible_with_quartile_FN_cap"]==[(59,90)]
    whole=[(k,i) for i in range(1,sum(z["counts"].values())+1)
           for k in rchoices(z["table2"]["MoCA_le_25"][0],i)]
    assert whole[0]==(100,223)
    return {"MCI_min_TP_from_P75":n_below_q3,
            "MCI_max_FN_from_P75":n-n_below_q3,
            "MCI_min_sensitivity_pct_from_Table1_P75":rounded_pct(n_below_q3,n,4),
            "NC_SCD_max_specificity_pct_from_median_at_MoCA_le_25":rounded_pct(ncontrol-median_floor,ncontrol,4),
            "NC_SCD_max_specificity_pct_from_P25_at_MoCA_le_24":rounded_pct(ncontrol-q1_floor,ncontrol,4),
            "empirical_subsets":empirical,"first_44_84_percent_pair_TP_n":whole[0]}


def wang(z):
    fixed={}
    for name,(s,c,p,q,a) in z["table2"].items():
        sb,cb,pb,qb,ab=map(pctbox,(s,c,p,q,a))
        vals=[(acc-sp)/(se-sp) for se,sp,acc in product(sb,cb,ab)]
        li,hi=extrema(vals)
        assert 0<li<hi<1
        def npv(sp,se,prev):
            return sp*(1-prev)/(sp*(1-prev)+(1-se)*prev)
        def ppv(sp,se,prev):
            return se*prev/(se*prev+(1-sp)*(1-prev))
        nqlo,nqhi=npv(cb[0],sb[0],hi),npv(cb[1],sb[1],li)
        pqlo,pqhi=ppv(cb[0],sb[0],li),ppv(cb[1],sb[1],hi)
        fixed[name]={"implied_prevalence":outbounds((li,hi)),
                     "reported_npv_interval":outbounds(qb),
                     "generous_implied_npv_bounds":outbounds((nqlo,nqhi)),
                     "generous_implied_ppv_bounds":outbounds((pqlo,pqhi)),
                     "npv_compatible":min(nqhi,qb[1])>=max(nqlo,qb[0]),
                     "ppv_compatible":min(pqhi,pb[1])>=max(pqlo,pb[0]),
                     "baseline_candidate_prevalences":{
                       k:fmt(D(z["counts"]["MCI"])/(D(z["counts"]["MCI"])+n))
                       for k,n in {"NC":z["counts"]["NC"],"SCD":z["counts"]["SCD"],
                         "NC_and_SCD":z["counts"]["NC"]+z["counts"]["SCD"]}.items()}}
    assert not fixed["MoCA_le_25"]["npv_compatible"]
    # Fixed cut-off nesting (same score, set and weights).
    colder=z["table2"]["MoCA_le_24"]; broader=z["table2"]["MoCA_le_25"]
    sens_c_min=pctbox(colder[0])[0]; sens_b_max=pctbox(broader[0])[1]
    spec_b_min=pctbox(broader[1])[0]; spec_c_max=pctbox(colder[1])[1]
    assert sens_c_min>sens_b_max and spec_b_min>spec_c_max
    assert D(fixed["MoCA_le_25"]["implied_prevalence"][0])>D(fixed["MoCA_le_24"]["implied_prevalence"][1])
    candidate26=[139,0,210,66]  # 139 MCI and 276 controls, illustrative lower-precision comparison
    tp,fn,fp,tn=candidate26
    control26=[rounded_pct(k,n,1) for k,n in ((tp,tp+fn),(tn,tn+fp),(tp,tp+fp),
                                              (tn,tn+fn),(tp+tn,tp+fn+tn+fp))]
    assert control26==["100.0","23.9","39.8","100.0","49.4"]
    matched=[]
    ints=[]
    for group,g in z["table3_groups"].items():
        for tool in ("MoCA","SMT"):
            nc,scd=g[tool]
            for comp,row in zip(("NC","SCD"),(nc,scd)):
                tpr=frac_choices(row[1],g["MCI"]); tnr=frac_choices(row[2],g[comp])
                ints.append({"group":group,"tool":tool,"control":comp,
                             "TP_if_MCI_positive":tpr,"TN_if_MCI_positive":tnr})
            if D(nc[0])==D(scd[0]):
                assert scd[1]!=nc[1] and scd[2]==nc[1]
                matched.append({"group":group,"tool":tool,"cutoff":nc[0],"MCI_n":g["MCI"],
                                "NC_comparison_sensitivity":nc[1],"SCD_comparison_sensitivity":scd[1],
                                "SCD_comparison_specificity":scd[2]})
    assert len(matched)==5
    assert frac_choices(".92",24)==[22] and frac_choices(".08",14)==[]
    missing_candidates=[(n,frac_choices(".08",n)) for n in range(1,15) if frac_choices(".08",n)]
    assert missing_candidates==[(12,[1]),(13,[1])]
    age=z["age_ge75_scd_vs_mci_auc"]
    assert D(age["abstract"][0])<D(age["abstract"][1]) and D(age["abstract"][2])>D(".05")
    assert D(age["results_2_5"][0])>D(age["results_2_5"][1]) and D(age["results_2_5"][2])<D(".05")
    return {"table2_continuous":fixed,"table1_rank_bounds":wang_marginal_quantiles(z),
            "nested_fixed_threshold_min_wrong_direction_gap_in_percentage_points":{
                "sensitivity":fmt(100*(sens_c_min-sens_b_max),2),"specificity":fmt(100*(spec_b_min-spec_c_max),2)},
            "moca26_control_from_139_and_276_at_one_decimal":control26,
            "moca26_control_counts_TP_FN_FP_TN":candidate26,
            "table3_same_case_same_threshold_matches":matched,
            "table3_integer_by_cell":ints,"table3_special_008_candidates_n_le14":missing_candidates,
            "age_ge75_scd_vs_mci":age}


if __name__=="__main__":
    inputs=json.loads((ROOT/"inputs.json").read_text())
    res={"xiao":xiao(inputs["xiao"]),"wang":wang(inputs["wang"])}
    print(json.dumps(res,ensure_ascii=False,indent=2,sort_keys=True))
