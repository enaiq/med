#!/usr/bin/env python3
"""Offline verification of published group aggregates; standard library only."""
import json
import math
from fractions import Fraction as F
from pathlib import Path

def f(x):
    return F(str(x))

def close(x, printed, decimal_count=1):
    # Closed rounding interval includes both endpoint conventions.
    return abs(f(x)-f(printed)) <= F(1, 2*10**decimal_count)

def q(x):
    return round(float(x), 10)

def matching(ps, n, digits=1):
    margin=F(1,2*10**digits)
    lo, hi=math.ceil((f(ps)-margin)*n/100), math.floor((f(ps)+margin)*n/100)
    return list(range(max(0,lo),min(n,hi)+1))

def nums(ps, limit, digits=1):
    return [n for n in range(1,limit+1) if all(matching(p,n,digits) for p in set(ps))]

def r_at(x,y):
    mx,my=sum(x)/len(x),sum(y)/len(y)
    aa=[a-mx for a in x]
    bb=[b-my for b in y]
    return sum(a*b for a,b in zip(aa,bb))/math.sqrt(sum(a*a for a in aa)*sum(b*b for b in bb))

def stats(a,m,b,n):
    c=[a,m-a,b,n-b]
    e=[F((a+b)*m,m+n),F((m+n-a-b)*m,m+n),F((a+b)*n,m+n),F((m+n-a-b)*n,m+n)]
    if not min(e):
        return None
    d=[abs(actual-fit) for actual,fit in zip(c,e)]
    pearson=sum(r*r/s for r,s in zip(d,e))
    yates=sum(max(F(0),r-F(1,2))**2/s for r,s in zip(d,e))
    p0=math.comb(m,a)*math.comb(n,b)
    fisher=F(sum(math.comb(m,k)*math.comb(n,a+b-k) for k in range(max(0,a+b-n),min(m,a+b)+1)
                 if math.comb(m,k)*math.comb(n,a+b-k)<=p0),math.comb(m+n,a+b))
    return {"pearson":(pearson,math.erfc(math.sqrt(pearson/2))),
            "yates":(yates,math.erfc(math.sqrt(yates/2))),"fisher_p":fisher}

def p_matches(v,s):
    return float(v)<float(s[1:]) if s.startswith("<") else close(v,s,len(s.split(".")[-1]))

def verify_norm(a):
    t2,t4=a["table2_bj_hk_tw_familiarity"],a["table4_low_high_chi_p"]
    n,lo,hi=a["public_counts"]["total"],a["public_counts"]["low"],a["public_counts"]["high"]
    norm = {}
    best={n0:sum(bool(matching(x[1],n0)) for x in t2) for n0 in range(1,n+1)}
    norm["table2_BJ_maximum_rows_explained"] = max(best.values())
    norm["table2_BJ_best_denominators"]=[k for k,v in best.items() if v==max(best.values())]
    norm["table2_BJ_second_highest_rows_explained"]=max(v for v in best.values() if v<max(best.values()))
    norm["table2_BJ_at_161_rows_explained"] = best[n]
    norm["table2_HK_TW_rows_explained"] = {key:sum(bool(matching(x[col],a["public_counts"][key])) for x in t2)
                                              for key,col in [("hk",2),("tw",3)]}
    lower = nums([x[1] for x in t4],lo)
    higher = nums([x[2] for x in t4],hi)
    norm["table4_one_digit_common"]={"low":lower,"high":higher}
    norm["table4_two_digit_common"]={"low":nums([x[1] for x in t4],lo,2),"high":nums([x[2] for x in t4],hi,2)}
    assert lower==[42] and higher==[61]
    chi_count,p_count=[],[]
    discrepancies=[]; half = []
    for (i,bj,_,_,_), (j,pr_low,pr_high,x,p) in zip(t2,t4):
        assert i==j
        ks=(matching(pr_low,42),matching(pr_high,61))
        assert len(ks[0])==len(ks[1])==1
        l,r=ks[0][0],ks[1][0]
        expected=F(100*(l+r),103)
        if not close(expected,bj):
            discrepancies.append([i,bj,q(expected)])
        T=stats(l,42,r,61)
        if T is not None:
            chis=[test for test in ["pearson","yates"] if close(T[test][0],x,2)]
            px=[test for test in chis if p_matches(T[test][1],p)]
            if p_matches(T["fisher_p"],p):
                px.append("fisher")
            chi_count.append(bool(chis));p_count.append(bool(px))
            half.append([i,chis,px])
    norm["table2_vs_combined_42_61"]={"closed":len(t2)-len(discrepancies),"differences_item_printed_recomputed_pct":discrepancies}
    norm["table4_chisq_pearson_or_yates_matches"] = [sum(chi_count),len(chi_count)]
    norm["table4_p_pearson_yates_or_fisher_matches"] = [sum(p_count),len(p_count)]
    norm["table4_tests_supported_by_printed_rounding"] = half
    norm["corr_familiarity_and_bj"] = q(r_at([x[4] for x in t2],[x[1] for x in t2]))
    norm["mean_familiarity"] = q(sum(x[4] for x in t2)/len(t2))
    m={}
    for key,total,aa,bb in a["means_2dp"]:
        x,y,z=f(total),f(aa),f(bb)
        avg=(lo*y+hi*z)/n
        k=[i for i in range(1,n) if abs(((n-i)*y+i*z)/n-x)<=F(1,100)]
        m[key]={"printed":total,"weighted_72_89":q(avg),"printed_and_weighted_intersect":abs(avg-x)<=F(1,100),
                "feasible_alternative_high_k_at_161":k,"weighted_42_61":q((42*y+61*z)/103)}
    norm["table1_means_check"] = m
    assert not set.intersection(*(set(r["feasible_alternative_high_k_at_161"]) for r in m.values()))
    assert not any(r["printed_and_weighted_intersect"] for r in m.values())
    assert best[n]==9 and norm["table2_vs_combined_42_61"]["closed"]==25 and sum(chi_count)==24
    assert close(norm["corr_familiarity_and_bj"],a["printed_item_correlation"],3)
    return norm

def diagnostic(cases,controls,se,sp,metrics=None,lr_digits=1):
    tp=matching(se,cases);tn=matching(sp,controls)
    if len(tp)!=1 or len(tn)!=1:
        return {"tp_options":tp,"tn_options":tn}
    tp,tn=tp[0],tn[0]
    fp=controls-tn;fn=cases-tp
    vals={"sensitivity_pct":F(100*tp,cases),"specificity_pct":F(100*tn,controls),"fpr_pct":F(100*fp,controls),
          "ppv_pct":F(100*tp,tp+fp),"npv_pct":F(100*tn,tn+fn),"accuracy_pct":F(100*(tp+tn),cases+controls),
          "lr_plus":F(tp*controls,cases*fp)}
    return {"tp":tp,"fn":fn,"tn":tn,"fp":fp,"calculated":{k:q(v) for k,v in vals.items()},
            "metric_match":{k:close(vals[k],v,lr_digits if k=="lr_plus" else 1) for k,v in (metrics or {}).items()}}


def chen(a,b,c):
    table_ref={i:(tw,hk) for i,tw,hk in a["common_t2_item_taiwan_hongkong"]}
    matching_hk=[]; matching_tw=[]; shifted=[]; gaps_prev=[];gaps_later=[]
    for i,bj,hk,tw,_ in b["table2_bj_hk_tw_familiarity"]:
        if i not in table_ref:
            continue
        x,y=table_ref[i]
        if x==tw:
            matching_tw.append(i)
        if y==hk:
            matching_hk.append(i)
        else:
            shifted.append({"item":i,"chen2014_hk":y,"li2022_hk":hk,"li2022_bj":bj,
                            "abs_BJ_HK_change":[q(abs(f(bj)-f(y))),q(abs(f(bj)-f(hk)))]})
        if abs(f(x)-f(y))>20:
            gaps_prev.append(i)
        if abs(f(x)-f(hk))>20:
            gaps_later.append(i)
    out={"shared_item_rows":len(table_ref),"matching_tw":len(matching_tw),"matching_hk":len(matching_hk),
         "hk_permutation_same_multiset":sorted(f(x["chen2014_hk"]) for x in shifted)==sorted(f(x["li2022_hk"]) for x in shifted),
         "hk_displaced_labels":shifted,
         "TW_HK_2014_table_gt20_pp_ids":gaps_prev,"TW_HK_2022_table_gt20_pp_ids":gaps_later,
         "matches_2014_sections":[gaps_prev==sorted(a["results_hk_gaps_gt20_item_ids"]),gaps_later==sorted(a["discussion_hk_gaps_gt20_item_ids"])]}
    for var in ["mmse","sn","tn"]:
        total,u,v=map(f,a[var])
        lo,hi=a["counts"];m=(u*lo+v*hi)/(lo+hi)
        out[var]={"weighted":q(m),"printed":float(total),"intervals_overlap_1dp":abs(m-total)<=F(1,10)}
    orig=c["table4_source_hk_in_30_item_order"]
    out["HK_Beijing_rows_matching_Cheung_2004"] = sum(row[2]==o for row,o in zip(b["table2_bj_hk_tw_familiarity"],orig))
    out["HK_Chen_misalignment_vs_Cheung_2004"] = [i for i,_,hk in a["common_t2_item_taiwan_hongkong"] if hk!=orig[i-1]]
    out["Cheung_2004_TP_TN_control"] = [matching(c["sensitivity_pct"],c["n_brain_damage"]),matching(c["specificity_pct"],c["n_normal"])]
    assert out["HK_Beijing_rows_matching_Cheung_2004"]==30 and out["HK_Chen_misalignment_vs_Cheung_2004"]==[13,18,24,26,28]
    assert [len(matching_hk),len(matching_tw)]==[21,26] and out["hk_permutation_same_multiset"] and all(out["matches_2014_sections"])
    assert not out["mmse"]["intervals_overlap_1dp"] and out["sn"]["intervals_overlap_1dp"]
    return out

def guo(a):
    original={k:matching(sen,n,0) for k,n,sen in a["case_groups"]}
    original["NC_TN"]=matching(a["controls"][1],a["controls"][0],0)
    g={s:{"TP":matching(se,38 if s=="MCI" else 72,0),"TN":matching(sp,100,0)} for s,se,sp in a["guide_pairs"]}
    return {"open_abstract_num":original,"guide_num_if_same_published_denominators":g,
            "integer_cutoffs":[math.floor(a["positive_threshold"]),math.floor(a["guide_positive_threshold"])],
            "guide_MCI_TP_increase":g["MCI"]["TP"][0]-original["aMCI"][0],
            "guide_TN_change_MCI_AD":[g["MCI"]["TN"][0]-original["NC_TN"][0],g["AD"]["TN"][0]-original["NC_TN"][0]],
            "guide_AD_TP_change_if_pooled":g["AD"]["TP"][0]-original["mild_AD"][0]-original["moderate_AD"][0]}

def color(a):
    out={}
    for name,n,cut,se,sp,fpr,ppv,npv,lr,auc in a["rows"]:
        ref={"fpr_pct":fpr,"ppv_pct":ppv,"npv_pct":npv,"lr_plus":lr}
        out[name]=diagnostic(n,a["nc"],se,sp,ref)
    assert all(all(y["metric_match"].values()) for y in out.values())
    return out

def composite(a):
    roc={}
    bounds={}
    for name,n,absn,raw,adj,se,ppv,npv,accuracy,lr in a["rows"]:
        ref={"ppv_pct":ppv,"npv_pct":npv,"accuracy_pct":accuracy,"lr_plus":lr}
        roc[name]={"body":diagnostic(n,a["nc"],se,a["table3_sp_pct"],ref,2),
                   "abstract_denominator_tp":matching(se,absn)}
        needed=f(a["nc_raw_sn"])+F(n,a["nc"])*(f(raw)-f(adj))
        envelope=F(1,20)+F(n,a["nc"])*F(1,10)
        fits=abs(needed-f(a["nc_adj_sn"]))<=envelope+F(1,20)
        bounds[name]={"implied_NC_fitted_mean":q(needed),"all_means_one_decimal_envelope":[q(needed-envelope),q(needed+envelope)],
                      "intersection_with_printed_NC_27_6":fits}
    x=a["pca_non_sv_roc"]
    res={"table3_if_using_body_n":roc,"intercept_fit_identity_conditional":bounds,
         "pca_non_sv_delta_abstract_pp":q(f(x["abstract_composite_pct"])-f(x["baseline_pct"])),
         "pca_non_sv_delta_table_pp":q(f(x["table_composite_pct"])-f(x["baseline_pct"])),
         "pca_same_pair_in_results_for_two_metrics":a["pca_printed_sn"]==a["pca_prose_semantic_cue_percent"],
         "pca_table_has_different_percent_cue_pair":a["pca_printed_sn"]!=a["pca_table_semantic_cue_percent"],
         "spearman_CDR_percent_cue_directions":[a["cdr_vs_percent_semantic_cue"][k] for k in ("text","table")]}
    assert all(all(d["body"]["metric_match"].values()) for d in roc.values())
    assert not any(d["intersection_with_printed_NC_27_6"] for d in bounds.values())
    return res

def irt(a):
    actual=math.comb(a["n_items"],2)
    k=F(100*a["cdr_half_n"],a["n"])
    r=math.sqrt((a["cf_m2"]-a["cf_df"])/(a["cf_df"]*(a["n"]-1)))
    return {"standard_bartlett_sphericity_df":actual,"printed_df":a["printed_bartlett_df"],
            "printed_df_equals_Bartlett_variance_homogeneity_for_30_groups":a["printed_bartlett_df"]==a["n_items"]-1,
            "named_bartlett_test_matches_reported_df":actual==a["printed_bartlett_df"],
            "same_score_classification_at_25":[25>=a["printed_naming_normal_methods_lower_ge"],25>a["printed_normal_table_lower_gt"],
                                               a["table_middle_inclusive"][0]<=25<=a["table_middle_inclusive"][1]],
            "learned_naming_classes_sum":sum(a["norm_class_counts"]),
            "cdr_half_pct":q(k),"printed_cdr_half_pct_matches":[close(k,a["cdr_half_table_pct"]),close(k,a["cdr_half_text_pct"])],
            "cfa_rmsea_from_model_fit_summary":q(r),"cfa_rmsea_rounds_to_print":close(r,a["rmsea"],3)}

j=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
result={"culture_BNT_C_2022":verify_norm(j["bnt_c_2022"]),"Shanghai_BNT30_2006_vs_guideline":guo(j["guo_2006_public_abstract"]),
        "HK_column_from_common_source_and_Taiwan_checks":chen(j["chen_2014"],j["bnt_c_2022"],j["cheung_2004"]),
        "CP_BW_2022_positive_control":color(j["cp_bw_2022"]),"CP_BNT_composite_2023":composite(j["composite_2023"]),
        "CP_BNT_IRT_2025":irt(j["irt_2025"])}
print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True))
