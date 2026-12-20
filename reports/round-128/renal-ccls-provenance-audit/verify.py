#!/usr/bin/env python3
"""Offline replay: ccLS public aggregate bounds, metric grids, and study flow."""
import json
from fractions import Fraction as F
from itertools import product
from math import floor, sqrt

# Wei, 2026: histologic totals in §1.1, ordinal score totals in Tables 2 & 3, and
# Se/Sp/Acc/PPV/NPV and subgroup AUC in Table 4. Total T1 AUC from §2.2.
WEI = {
    "T1a":(37,25,[
        ([6,4,22,7,23],(".783",".960",".854",".966",".750"),".892"),
        ([6,4,23,7,22],(".756",".960",".838",".967",".727"),".883"),
        ([5,4,23,13,17],(".756",".920",".822",".933",".718"),".881")]),
    "T1b":(40,19,[
        ([4,3,21,9,22],(".750",".947",".813",".967",".642"),".889"),
        ([4,2,22,7,24],(".750",".947",".813",".967",".642"),".884"),
        ([2,3,24,9,21],(".725",".947",".800",".966",".620"),".886")]),
}
WEI_ALL = [".891",".885",".884"]
# Hao, 2023: Tables 2 & 3. Each own-center reader, v1.0 then v2.0.
# Metrics are Acc, Se, Sp, PPV, NPV in percent.
HAO = [
    (432,137,("69.4","63.0","89.8","95.1","43.5"),("81.2","78.7","89.1","95.8","57.0")),
    (432,137,("73.5","70.1","83.9","93.2","47.1"),("81.4","81.5","81.0","93.1","58.1")),
    (50,24,("75.7","72.0","83.3","90","58.8"),("81.1","80.0","83.3","90.9","66.7")),
    (50,24,("73.0","64.0","91.7","94.0","55.0"),("73.0","68.0","83.3","89.5","55.6")),
    (27,30,("80.7","85.2","76.7","76.7","85.2"),("89.5","96.3","83.3","83.9","96.2")),
    (27,30,("77.2","81.5","73.3","73.3","81.5"),("82.5","96.3","70.0","74.3","95.5")),
]
HAO_OVERALL = [("77.1","76.8","77.7","90.2","55.7"),("80.9","79.3","85.1","93.4","60.6")]
# Zhong, 2024 publisher's Fig. 3A & Supplementary Table S10, TP, FP, FN, TN.
META = [
    ("Canvasser 2017",19,(121,61,60),(48,12,13,48)),
    ("Steinberg 2021",40,(213,120,93),(103,39,17,54)),
    ("Dunn 2022",22,(83,34,49),(29,9,5,40)),
    ("Schieda 2022",23,(250,119,131),(89,29,30,102)),
    ("Hao 2023 B",25,(700,509,191),(404,28,105,163)),
    ("Ibrahim 2023",26,(61,25,36),(24,13,2,23)),
]
MRI_CITATIONS = {
  "results_inclusion_MRI_refs":[19,21,22,23,24,26],
  "results_excluded_refs":[20,24],
  "results_DOR_MRI_refs":[19,21,22,23,25,26],
  "supplement_S2_and_fig3A_identified_by_author_D_O_I":[19,40,22,23,25,26]
}


def num(f):
    return round(float(f),12)


def decimals(s):
    return len(s.split(".")[1]) if "." in s else 0


def footprint(x,s,truncate=False):
    shown=F(s)
    step=F(1,10**decimals(s))
    return shown<=x<shown+step if truncate else abs(x-shown)<=step/2


def half_up(x):
    return floor(x+F(1,2))


def matrix_rates(vals):
    t,f,h,j=vals
    return (F(t+j,t+f+h+j),F(t,t+h),F(j,f+j),F(t,t+f),F(j,j+h))


def matrices(p,n,se,sp,percent=False,allow_trunc=False):
    scale=100 if percent else 1
    def match(v,s): return footprint(scale*v,s) or (allow_trunc and footprint(scale*v,s,True))
    return [(t,n-j,p-t,j) for t,j in product(range(p+1),range(n+1)) if
            match(F(t,p),se) and match(F(j,n),sp)]


def ordinal_auc(totals,positives):
    # Rank-sum formula with midranks: two times U = 
    # Σ positives[k]*(2*number_below_score[k]+totals[k]) - m².
    m=sum(positives); n=sum(totals)-m
    tally=area2=0
    for c,a in zip(totals,positives):
        area2+=a*(2*tally+c)
        tally+=c
    return F(area2-m*m,2*m*n)


def grade_histories(tots,p,TP,auc_print):
    # Negative rows = published marginal score counts minus each candidate.
    k1,k2,k3,k4,k5=tots
    candidates=[]
    for x,y,z in product(range(k1+1),range(k2+1),range(k4+1)):
        w=p-TP-x-y; u=TP-z
        if 0<=w<=k3 and 0<=u<=k5:
            ps=(x,y,w,z,u)
            candidates.append((ps,ordinal_auc(tots,ps)))
    a=[row for row in candidates if footprint(row[1],auc_print)]
    b=[row for row in candidates if footprint(row[1],auc_print,True)]
    return a,b,len(candidates)


def wei():
    per={}; finding={"T1a":[],"T1b":[]}
    for key,(p,n,readers) in WEI.items():
        for i,(tots,r,au) in enumerate(readers,1):
            assert sum(tots)==p+n
            se,sp,acc,ppv,npv=r
            mm=matrices(p,n,se,sp,allow_trunc=True)
            assert len(mm)==1
            tp,fp,fn,tn=mm[0]
            assert tp+fp==sum(tots[3:])
            c=(se,sp,acc,ppv,npv)
            b=matrix_rates(mm[0])
            b=(b[1],b[2],b[0],b[3],b[4])
            h,tr,base=grade_histories(tots,p,tp,au)
            per[key,i]=(tots,h)
            record=dict(reader=i,group=key,printed_score_shape=tots,n_positive=p,n_negative=n,
                        table_4_rates_order=["Se","Sp","Acc","PPV","NPV"],
                        table_4_printed_rates=c,threshold_counts_TP_FP_FN_TN=mm[0],
                        ratio_values=list(map(num,b)),
                        reproduced_by_truncation=[footprint(g,v,True) for g,v in zip(b,c)],
                        reproduced_by_nearest=[footprint(g,v) for g,v in zip(b,c)],
                        grid_candidates_before_AUC=base,grid_candidates_with_nearest_AUC=len(h),
                        grid_candidates_with_truncated_AUC=len(tr),table_4_AUC=au,
                        only_score3_NPV_without_total_AUC=sorted({num(F(tots[2]-ps[2],tots[2])) for ps,_ in h}))
            finding[key].append(record)
    rows=[x for z in finding.values() for x in z]
    ix=[(d["group"],d["reader"],k) for d in rows for k,a,b in zip(d["table_4_rates_order"],
        d["reproduced_by_truncation"],d["reproduced_by_nearest"]) if not a and not b]
    assert ix==[("T1a",2,"PPV"),("T1b",3,"Acc")]
    for i,allau in enumerate(WEI_ALL,1):
        t1,a=per["T1a",i]
        t2,b=per["T1b",i]
        t=tuple(k+l for k,l in zip(t1,t2))
        joined=[(x,y,ordinal_auc(t,tuple(k+l for k,l in zip(x,y)))) for (x,_),(y,_) in product(a,b)]
        hits=[(x,y,v) for x,y,v in joined if footprint(v,allau)]
        assert len(hits)==1
        x,y,v=hits[0]
        for k,c,ts in [("T1a",x,t1),("T1b",y,t2)]:
            row=finding[k][i-1]
            row["total_T1_AUC_printed"]=allau
            row["total_T1_AUC_allowed_under_pooled_ordinal_fix"]=num(v)
            row["number_of_joint_stage_Solutions"]=len(hits)
            row["score3_only_NPV_numerator_and_denominator"]=[ts[2]-c[2],ts[2]]
            row["score3_only_NPV"]=num(F(ts[2]-c[2],ts[2]))
            row["score_1_through_3_NPV"]=row["ratio_values"][4]
    assert [[x["score3_only_NPV_numerator_and_denominator"] for x in finding[k]] for k in WEI]==[
        [[15,22],[15,23],[15,23]],[[11,21],[12,22],[13,24]]]
    assert sum(sum(r["reproduced_by_truncation"]) for r in rows)==28
    return {"stages":finding,"grid_failures":ix,"T1b_diameter_support":{
       "published_n":59,"min_max_cm":[4,7],"mean_printed":"5.21","SD_printed":"1.52",
       "max_SD_same_diameter_with_mean_rounding":sqrt(F(59,58)*(F("5.215")-4)*(7-F("5.215"))),
       "max_SD_allowing_support_endpoint_rounding_005cm":sqrt(F(59,58)*(F("5.215")-F("3.995"))*(F("7.005")-F("5.215"))),
       "min_print_compatible_SD":1.515}}


def hao():
    case={"v1":[], "v2":[]}
    for i,(p,n,one,two) in enumerate(HAO,1):
        for v,(acc,se,sp,ppv,npv) in zip(case,(one,two)):
            mm=matrices(p,n,se,sp,percent=True)
            assert len(mm)==1
            r=matrix_rates(mm[0])
            mask=[footprint(d*100,s) for d,s in zip(r,(acc,se,sp,ppv,npv))]
            case[v].append({"reader":i,"pos_neg":[p,n],"counts_TP_FP_FN_TN":mm[0],
              "printed_Acc_Se_Sp_PPV_NPV_pct":[acc,se,sp,ppv,npv],"computed_Acc_Se_Sp_PPV_NPV_pct":[num(t*100) for t in r],
              "matches_to_print_precision":mask})
    assert sum(sum(s["matches_to_print_precision"]) for v in case.values() for s in v)==59
    facts={}
    for v,rows in case.items():
        summ=tuple(map(sum,zip(*[d["counts_TP_FP_FN_TN"] for d in rows])))
        assert sum(summ)==1400
        facts[v]={"total_of_own_site_reader_comparisons":sum(summ),"counts_TP_FP_FN_TN":summ,
                  "micropooled_Acc_Se_Sp_PPV_NPV_pct":[num(s*100) for s in matrix_rates(summ)],
                  "printed_Overall_Acc_Se_Sp_PPV_NPV_pct":HAO_OVERALL[0 if v=="v1" else 1]}
    assert facts["v1"]["counts_TP_FP_FN_TN"]==(688,57,330,325)
    assert facts["v2"]["counts_TP_FP_FN_TN"]==(818,63,200,319)
    comparison={}
    for v,au,ar,di in [("v1",".859",(".149",".793"),(".223",".768")),
                       ("v2",".897",(".223",".768"),(".149",".793"))]:
        comparison[v]={"AUC":au,"abstract_and_result_95pct_CI":ar,"discussion_95pct_CI":di,
                       "AUC_minus_upper_in_result":num(F(au)-F(ar[1])),
                       "AUC_minus_upper_in_discussion":num(F(au)-F(di[1]))}
    return {"AUC_CI_version_swaps":comparison,"readers":case,"versions":facts}


def meta():
    x={"forest_S10_TP_FP_FN_TN":{nm:vals for nm,ref,source,vals in META},
       "published_results_citation_lists":MRI_CITATIONS}
    std=[]
    for nm,ref,source,vals in META:
        t,f,h,j=vals
        row=dict(study=nm,main_bibliography_reference_ID=ref,S10_declared_total_positive_negative=source,
            sum_of_forest_2x2_total_positive_negative=[sum(vals),t+h,f+j],
            matrix_rates=[num(k) for k in matrix_rates(vals)])
        std.append(row)
    x["row_check"]=std
    sums=tuple(map(sum,zip(*[v[3] for v in META])))
    printed_n_sums=tuple(map(sum,zip(*[v[2] for v in META])))
    assert sums==(697,130,172,430) and printed_n_sums==(1428,868,560)
    x["printed_S10_description_totals_versus_matrix_totals"]={
       "S10_N_POS_NEG":printed_n_sums,"Figure_and_abstract_N_POS_NEG":[sum(sums),sums[0]+sums[2],sums[1]+sums[3]],
       "S10_Ibrahim_if_using_independent_half_up_for_each_cell":{
          "Se_pct":94,"Sp_pct":63,
          "counts_TP_FP_FN_TN":[half_up(F(94*25,100)),half_up(F(37*36,100)),half_up(F(6*25,100)),half_up(F(63*36,100))]}}
    x["downstream_Hao_threshold_reconstruction"]={
      "article_Overall_plus_minus_units":[509,191],
      "integer_count_candidates_at_original_printed_percentages":matrices(509,191,"79.3","85.1",True),
      "matrix_with_nearest_numerators_from_published_Overall_threshold_rates":[404,28,105,163],
      "computed_numerators":[half_up(F(509)*F(".793")),half_up(F(191)*F(".851"))]}
    x["Dunn_original_and_S10_mixed_stage_accuracy"]={
      "original_cT1a_N_pos_neg_accuracy_pct":[83,34,49,83],
      "original_cT1b_N_pos_neg_accuracy_pct":[25,11,14,92],
      "S10_printed_n_and_accuracy_pct":[83,92],"S10_matrix_accuracy_pct":num(F(69,83)*100)}
    assert x["published_results_citation_lists"]["results_inclusion_MRI_refs"][4] in x["published_results_citation_lists"]["results_excluded_refs"]
    assert x["printed_S10_description_totals_versus_matrix_totals"]["S10_Ibrahim_if_using_independent_half_up_for_each_cell"]["counts_TP_FP_FN_TN"]==[24,13,2,23]
    return x


def main():
    record={"Wei_2026":wei(),"Hao_2023":hao(),"Zhong_2024":meta()}
    print(json.dumps(record,indent=2,sort_keys=True,allow_nan=False))

if __name__=="__main__":
    main()
