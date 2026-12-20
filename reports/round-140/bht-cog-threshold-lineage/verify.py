#!/usr/bin/env python3
"""Reproduce reported anonymous aggregates. Standard library, offline."""
import json
import math
from fractions import Fraction as F
from pathlib import Path

def window(v):
    d=len(v.partition(".")[2])
    h=F(1,2*10**d)
    return F(v)-h,F(v)+h

def integers(a,b):
    return range(math.ceil(a),math.floor(b)+1)

def rate(k,n):
    return F(k,n) if n else None

def in_print_window(v,target,scale):
    if v is None:
        return False
    lo,hi=window(target)
    return lo<=scale*v<=hi

def numerators(target,n,scale=1):
    lo,hi=window(target)
    return [v for v in integers(n*lo/scale,n*hi/scale) if 0<=v<=n]

def metrics(m):
    tp,fn,tn,fp=m
    return (rate(tp,tp+fn),rate(tn,tn+fp),rate(tp,tp+fp),rate(tn,tn+fn))

def matrices(np,nn,printed,scale=1):
    answer=[]
    for a in numerators(printed[0],np,scale):
        for b in numerators(printed[1],nn,scale):
            m=[a,np-a,b,nn-b]
            if all(in_print_window(v,k,scale) for v,k in zip(metrics(m),printed)):
                answer.append(m)
    return answer

def pct(a,n):
    return round(float(100*F(a,n)),8)

def main():
    x=json.loads(Path(__file__).with_name("inputs.json").read_text())
    t=x["tsai2018"]; p=x["loi2020"]; g=t["group_n"]; n=p["n"]
    cn,mci,d=(g[k] for k in ("CN","MCI","dementia"))
    total=sum(g.values())
    assert total==t["enrolled"]-t["excluded"]
    dh,dmi,comb=[matrices(d,neg,t[k],100) for neg,k in (
      (cn,"reported_full_dementia_vs_cn_rates_percent"),
      (mci,"reported_full_dementia_vs_mci_rates_percent"),
      (cn,"reported_combined_risk_cog_dementia_vs_cn_pct"))]
    assert dh==[[386,36,145,21]] and dmi==[[386,36,146,79]] and comb==[[383,39,153,13]]
    assert d-t["risk_low_dementia"]>=comb[0][0] and comb[0][0]<=dh[0][0] 
    tmci=t["risk_low_mci"]; td=t["risk_low_dementia"]; hcn=t["risk_high_cn"]
    risk_se=rate(mci+d-tmci-td,mci+d)
    risk_sp=rate(cn-hcn,cn)
    assert in_print_window(risk_se,t["risk_rule_Se_pct"],100)
    assert not in_print_window(risk_sp,t["risk_rule_Sp_pct"],100)
    cdt_k=t["cdt_incomplete_cn"]
    cn_denom_candidates=[k for k in range(cdt_k,cn+1)
        if in_print_window(rate(cdt_k,k),t["cdt_incomplete_cn_pct"],100)]
    assert cn_denom_candidates==[146] and cn-t["low_edu_cn"]==146
    assert in_print_window(rate(t["cdt_incomplete_all"],total),t["cdt_incomplete_all_pct"],100)
    t_result={
      "n_after_exclusions":total,
      "cog_component_sum":sum(t["cog_subscore_max"]),
      "matrices_TP_FN_TN_FP_dementia_vs_CN_and_MCI_and_combined": [dh,dmi,comb],
      "risk_rule_printed_pct":[float(t["risk_rule_Se_pct"]),float(t["risk_rule_Sp_pct"])],
      "risk_rule_recomputed_pct":[pct(mci+d-tmci-td,mci+d),pct(cn-hcn,cn)],
      "CDT_incomplete_pp_full":[t["cdt_incomplete_all"],total,pct(t["cdt_incomplete_all"],total)],
      "CDT_incomplete_pp_healthy":[cdt_k,cn,pct(cdt_k,cn)],
      "CDT_healthy_n_candidates_at_or_below_total_that_round_as_printed":cn_denom_candidates
    }
    for k in ("CN","MCI","dementia"):
        assert n["all"][k]==n["educ_le_6"][k]+n["educ_gt_6"][k]
    m0,d0=(n["all"][k] for k in ("MCI","dementia"))
    a=p["table3_bht7_mci_vs_dementia"]
    a_pos=matrices(m0,d0,a["rates"])
    a_inv=matrices(d0,m0,a["rates"])
    assert a_pos==[[89,10,58,14]] and a_inv==[]
    e=[]
    for g,lab in [("educ_le_6","le6"),("educ_gt_6","gt6")]:
        ni=n[g]; e.append(matrices(ni["MCI"],ni["dementia"],p["table4_bht7_mci_vs_dementia_"+lab]["rates"]))
    assert e==[[[36,6,26,2]],[[50,7,35,9]]]
    lo,hi=(m[0] for m in e)
    apo=a_pos[0]
    assert p["table4_bht7_mci_vs_dementia_le6"]["cutoff"]=="≥12" and p["table4_bht7_mci_vs_dementia_gt6"]["cutoff"]=="≥13"
    assert a["cutoff"]=="≤12"
    nested_cap=lo[0]+hi[0]
    assert nested_cap==86 and apo[0]>nested_cap
    alt_mci_at_12=apo[0]-nested_cap
    alt_dem_at_12=lo[2]+hi[2]-apo[2]
    assert alt_mci_at_12==alt_dem_at_12==3 and alt_mci_at_12<=hi[1] and alt_dem_at_12<=hi[2]
    base=p["table3_bht7_dementia_vs_cn"]
    assert base["cutoff"]=="≤13"
    dc=matrices(d0,n["all"]["CN"],base["rates"])
    assert dc==[[63,9,203,2]]
    assert numerators(a["rates"][0],d0)==[65]
    assert numerators(base["rates"][0],d0)==[63]
    # If lower BHT score is ever read as MCI-positive, the one-sided moment
    # bound uses the widest bin tails and even the larger uncorrected variance.
    m_min,m_max=window(p["mci_mean"])
    s_min,s_max=window(p["mci_sd"])
    cap=p["total_score_cap"]
    mean_cap=F(cap-m_min,cap-12)
    var_cap=s_max**2
    cantelli_cap=var_cap/(var_cap+(m_min-12)**2)
    assert math.floor(m0*cantelli_cap)==51
    nei={}
    for tname in ("mmse","moca"):
        nei[tname]=matrices(m0,d0,p["table3_"+tname+"_mci_vs_dementia"]["rates"])
    assert nei["mmse"]==[[65,34,67,5]] and nei["moca"]==[[87,12,55,17]]
    mc=matrices(m0,n["all"]["CN"],p["table3_bht7_mci_vs_cn"]["rates"])
    assert len(mc)==2
    loi={
       "n_totals_by_education_close":True,
       "table3_candidate_matrices_in_TP_FN_TN_FP_order":{
           "MCI_positive_BHT7":a_pos,"dementia_positive_BHT7_same_printed_rates":a_inv,
           "neighbors_MCI_positive":nei,"BHT7_MCI_vs_CN":mc,"BHT7_dementia_vs_CN":dc},
       "table4_MCI_positive_matrices_low_and_high_education":e,
       "if_printed_low_cutoff_is_dementia_positive_TP_at_le_12_vs_le_13":[65,63],
       "if_MCI_positive_at_complement_ge_13": {"T4_max_TP":nested_cap,"T3_implied_TP":apo[0],
         "difference":apo[0]-nested_cap,"max_Se_pct":pct(nested_cap,m0)},
       "alternate_pooled_ge12_aggregate_feasibility":{
          "hypothetical_high_education_mass_at_exactly_12_MCI_then_dementia":[alt_mci_at_12,alt_dem_at_12]},
       "if_MCI_positive_for_literal_printed_le12_moment_bounds":{
          "mean_and_range_upper_count":math.floor(m0*mean_cap),
          "one_sided_moment_upper_fraction":round(float(cantelli_cap),9),
          "one_sided_moment_upper_count":math.floor(m0*cantelli_cap)}
    }
    b=x["extended_bht2025"]
    cn25=b["n"]["CN"]; mci25=b["n"]["MCI"]
    t4=b["table4_MCI_vs_CN"]
    t2=b["table2_MCI_vs_CN"]
    assert in_print_window(rate(mci25,cn25+mci25),b["pretest_probability_printed"],1)
    def lr_for(a,m):return F(m*cn25,a*mci25)
    def posttest(a,m):return F(m,a+m)
    def prop_rounded(z):return round(float(z),9)
    def compare_strata(row):
        s,a,m,l,p_post=row
        calc_lr=lr_for(a,m)
        calc_pp=posttest(a,m)
        first,last=[s.strip() for s in s.split("–")]
        return calc_lr,calc_pp,int(last)
    t25={}
    for key, rows in t4.items():
        cn_n=sum(u[1] for u in rows); mci_n=sum(u[2] for u in rows)
        rr=[]
        for row in rows:
            cl, cp, right=compare_strata(row)
            rr.append([row[0],prop_rounded(cl),prop_rounded(100*cp),row[3],row[4],
                      in_print_window(cl,row[3],1),in_print_window(cp,row[4],100)])
        cut=t2[key]["positive_at_or_below"]
        tp=sum(row[2] for row in rows if compare_strata(row)[2]<=cut)
        fp=sum(row[1] for row in rows if compare_strata(row)[2]<=cut)
        assert cn_n==cn25
        amounts=[tp,mci25-tp,cn25-fp,fp]
        rates=metrics(amounts)
        t25[key]={"Table4_totals_CN_MCI":[cn_n,mci_n],
           "row_label_LR_posterior_pct_printed_LR_PP_and_match_flags":rr,
           "Table2_cutoff_metrics_from_T4_if_using_stated_n":list(map(prop_rounded,rates)),
           "exact_T2_replay_matching_printed_by_metric":[in_print_window(a,q,1) for a,q in zip(rates,t2[key]["Se_Sp_PPV_NPV"])],
           "Table2_integer_matrix_count_given_stated_sample":len(matrices(mci25,cn25,t2[key]["Se_Sp_PPV_NPV"]))}
    assert not t25["BHT-7"]["row_label_LR_posterior_pct_printed_LR_PP_and_match_flags"][0][-1]
    assert t25["BHT-7"]["Table2_integer_matrix_count_given_stated_sample"]==0
    assert t25["BHT-7"]["exact_T2_replay_matching_printed_by_metric"]==[True,True,True,False]
    r_moca=t4["MoCA"]
    assert sum(u[2] for u in r_moca)==319
    alt=[]
    for m in range(mci25+1):
        if m+sum(u[2] for k,u in enumerate(r_moca) if k!=1)!=mci25:
            continue
        st,a,_,p_lr,p_post=r_moca[1]
        if in_print_window(lr_for(a,m),p_lr,1) and in_print_window(posttest(a,m),p_post,100):
            alt.append(m)
    assert alt==[81]
    new_tp=r_moca[0][2]+alt[0]+r_moca[2][2]
    assert in_print_window(rate(new_tp,mci25),t2["MoCA"]["Se_Sp_PPV_NPV"][0],1)
    t25["MoCA_20_22_fixed_other_cells_candidate"]={
      "MCI_n":alt[0],"resulting_LR":prop_rounded(lr_for(28,alt[0])),
      "resulting_posterior_pct":prop_rounded(100*posttest(28,alt[0])),
      "resulting_total_MCI":sum(u[2] for k,u in enumerate(r_moca) if k!=1)+alt[0],
      "resulting_cutoff_sensitivity":prop_rounded(rate(new_tp,mci25))}
    imp=x["implementation"]; tw=imp["tainan_mohw_case_implementation"]; us=imp["uscf_ACCT_AD_instruction"]
    published=t["cog_cutoff_strict_low_positive"]; other=tw["printed_referral_rule_strict_lt"]
    edge=[i for i in range(sum(t["cog_subscore_max"])+1) if (i<published)!=(i<other)]
    assert edge==[9] and tw["printed_scale_max"]==16
    assert us["without_clock_printed_max"]==published
    print(json.dumps({"primary_Tsai":t_result,"primary_Loi":loi,"extended_2025":t25,
       "implementation":{"Tainan_distinct_integer_edge_scores":edge,
        "original_without_clock_sum":sum(t["cog_subscore_max"]),
        "UCSF_without_clock_printed_max":us["without_clock_printed_max"]}},indent=2,ensure_ascii=False))

if __name__=="__main__":
    main()
