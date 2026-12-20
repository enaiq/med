#!/usr/bin/env python3
"""Reproduce published aggregate tables; standard library and offline only."""
from datetime import date
from itertools import combinations, product
from math import comb, erfc, exp, log, prod, sqrt
import json

def pct(a,b):
    return round(100*a/b,8)

def as_date(a):
    return date.fromisoformat(a)

def chi_sf(x,df):
    q=x/2
    if df==1: return erfc(sqrt(q))
    if df==2: return exp(-q)
    if df==3: return erfc(sqrt(q))+2*sqrt(q/3.141592653589793)*exp(-q)
    if df==4: return exp(-q)*(1+q)
    raise ValueError(df)

def pchi(table):
    rr=list(map(sum,table)); cc=list(map(sum,zip(*table))); n=sum(rr)
    x=0
    for a,row in enumerate(table):
        for b,v in enumerate(row):
            m=rr[a]*cc[b]/n
            x+=(v-m)**2/m
    df=(len(rr)-1)*(len(cc)-1)
    return {"chi2":round(x,12), "df":df, "p":round(chi_sf(x,df),15)}

def exact_bin(ns,ks):
    # Conditional, probability-ordered two-sided exact test with fixed margins.
    w=sum(ks); base=prod(comb(n,k) for n,k in zip(ns,ks)); total=0
    for first in product(*(range(min(n,w)+1) for n in ns[:-1])):
        last=w-sum(first)
        if 0<=last<=ns[-1]:
            hit=prod(comb(n,k) for n,k in zip(ns,(*first,last)))
            if hit<=base: total+=hit
    return total/comb(sum(ns),w)

def tab_binary(ns,ks):
    return [[k,n-k] for n,k in zip(ns,ks)]

def pearson_bin(ns,ks):
    return pchi(tab_binary(ns,ks))

def assoc(ns,ks):
    return {**pearson_bin(ns,ks),"probability_order_exact_p":round(exact_bin(ns,ks),15)}

def wald_hr(hr, lo, hi):
    se=(log(hi)-log(lo))/(2*1.959963984540054)
    return {"log_width_SE":round(se,10),"p_from_same_log_Wald_width":round(erfc(abs(log(hr))/se/sqrt(2)),10)}

def shanghai():
    refs_a={"first_esd":"2008-04","last_esd":"2010-12","early_online":"2012-10-28",
            "foregut_people":24,"foregut_lesions":29,"gastric_I_people":11,"gastric_I_lesions":16,
            "gastric_III_people":8,"gastric_III_lesions":8,"foregut_complete_lesions":28,
            "foregut_incomplete_esophageal":1,"foregut_nongastric_lesions":5}
    refs_b={"first_esd":"2008-01","last_esd":"2012-01","received":"2012-11-09",
            "late_online":"2012-12-23","gastric_people":25,"gastric_lesions":33,
            "gastric_I_people":15,"gastric_I_lesions":22,"gastric_III_people":10,
            "gastric_III_lesions":11,"gastric_complete_lesions":33}
    cohort_sizes=[23,14,1,1,1,47,45,144,66,25,77,19,37,32,34,52,1,1,22,10,1,7,50,1,10,8,8,16,8,4,11]
    assert len(cohort_sizes)==31 and sum(cohort_sizes)==776
    early_p=refs_a["gastric_I_people"]+refs_a["gastric_III_people"]
    early_l=refs_a["gastric_I_lesions"]+refs_a["gastric_III_lesions"]
    old_non_g_complete=refs_a["foregut_nongastric_lesions"]-refs_a["foregut_incomplete_esophageal"]
    early_g_complete=refs_a["foregut_complete_lesions"]-old_non_g_complete
    assert early_l==early_g_complete==24 and early_p==19
    assert refs_b["first_esd"]<=refs_a["first_esd"]<=refs_a["last_esd"]<=refs_b["last_esd"]
    assert refs_b["gastric_I_people"]+refs_b["gastric_III_people"]==refs_b["gastric_people"]
    assert refs_b["gastric_I_lesions"]+refs_b["gastric_III_lesions"]==refs_b["gastric_lesions"]
    a,b=(x["gastric_III_people"] for x in (refs_a,refs_b))
    all_listings=sum(cohort_sizes)
    return {"earlier":refs_a,"later":refs_b,"earlier_gastric_people_derived":early_p,
      "earlier_gastric_complete_over_total":[early_g_complete,early_l],
      "earlier_foregut_complete_percent":pct(28,29),
      "earlier_gastric_complete_percent":pct(early_g_complete,early_l),
      "later_gastric_complete_percent":pct(33,33),
      "earlier_online_to_later_receipt_days":(as_date(refs_b["received"])-as_date(refs_a["early_online"])).days,
      "earlier_online_to_later_online_days":(as_date(refs_b["late_online"])-as_date(refs_a["early_online"])).days,
      "shared_named_authors":5,"later_named_authors":5,
      "laffi_table1_rows":len(cohort_sizes),"laffi_table1_size_sum":all_listings,
      "III_listings_this_pair":a+b,"III_possible_unique_interval_aggregation_only":[max(a,b),a+b],
      "III_count_if_complete_nested_stable_classification":b,
      "laffi_listings_after_only_this_pair_nested_adjustment":all_listings-min(a,b)}

def li():
    n=[37,31,9]; lnm=[2,7,1]; dm=[2,15,7]
    node=assoc(n,lnm)
    restricted=assoc([a-b for a,b in zip(n,dm)],lnm)
    dd=assoc(n,dm)
    union=assoc(n,[a+b for a,b in zip(lnm,dm)])
    status=pchi([[a,b,c-a-b] for a,b,c in zip(lnm,dm,n)])
    sex=[13,13,8]
    sex_tests={}
    for i,j in combinations(range(3),2):
        p=pearson_bin([n[i],n[j]],[sex[i],sex[j]])["p"]
        sex_tests[f"{i+1}-{j+1}"]=round(min(1,p*3),9)
    pair=assoc(n[:2],lnm[:2])
    assert node["p"]>.1 and restricted["probability_order_exact_p"]>.001
    assert dd["p"]<.001 and union["p"]<.001 and status["p"]<.001
    assert round(assoc(n,sex)["probability_order_exact_p"],3)==.016
    assert [round(p,3) for p in sex_tests.values()]==[1,.011,.039]
    assert dm==[2,15,7] and sum(dm)==24 and sum(lnm)==10
    return {"grade_sizes":n,"LNM_only_counts":lnm,"distant_counts":dm,
      "LNM_only_all":node,"LNM_only_excluding_DM":restricted,
      "LNM_only_G2_G1_all":pair,"DM_all_positive_control":dd,
      "any_metastasis_if_disjoint_categories":union,"three_status_if_disjoint":status,
      "sex_positive_control":assoc(n,sex),"sex_three_pairwise_pearson_bonferroni":sex_tests,
      "LNM_printed_global_P":"<0.001","LNM_printed_G2_G1_P":.027,
      "metastatic_median_months":40,"comparison_median_status":"NR",
      "stage_IV_vs_I_to_III_unadjusted_HR":11.15,"adjusted_HR":4.51,
      "adjusted_HR_CI":[1.10,18.41],"li_explicit_3year_tumor_specific_percent":75}

def wang():
    tables={"sex":[[70,37],[13,30]],"subtype":[[2,33],[1,6],[17,8],[63,20]],
            "grade":[[4,18],[4,25],[75,24]],"diameter":[[13,48],[37,13]],"age":[[35,45],[48,22]]}
    printed={"sex":15.367,"subtype":59.778,"grade":49.242,"diameter":30.814,"age":9.306}
    ans={}
    for k in tables:
        ans[k]=pchi(tables[k])
        ans[k]["printed_chi2"]=printed[k]
        ans[k]["same_at_3_decimals"]=round(ans[k]["chi2"],3)==printed[k]
    assert sum(x["same_at_3_decimals"] for x in ans.values())==4
    assert sum(sum(x) for x in tables["subtype"])==150
    strata=[41,8,25,84]
    unknown=[a-sum(b) for a,b in zip(strata,tables["subtype"])]
    vals=[]
    for opts in product(*[[(y,z) for y in range(k+1) for z in range(k-y+1)] for k in unknown]):
        vals.append(pchi([[a+y,b+z] for (a,b),(y,z) in zip(tables["subtype"],opts)])["chi2"])
    return {"recomputed_table_3":ans,"subtype_known_denominators":[sum(x) for x in tables["subtype"]],
      "subtype_classified_denominators":strata,"unreported_metastasis_status_by_subtype":unknown,
      "fixed_known_cell_extension_cases":len(vals),
      "fixed_known_cell_extension_chi2_range":[min(vals),max(vals)],
      "fixed_known_cell_extension_matches_printed_at_three_decimals":sum(round(x,3)==59.778 for x in vals),
      "source_sex_by_types_pearson_positive_control":pchi([[17,24],[2,6],[20,5],[73,11]])}

def chen23():
    size_n=[45,66,27,8]; size_e=[13,30,14,5]
    assert sum(size_n)==146 and sum(size_e)==62
    tabs={k:{"HR":h,"CI":[lo,hi],"printed_p":p,**wald_hr(h,lo,hi)}
        for k,h,lo,hi,p in [("5_to_9mm",1.59,.83,3.06,.163),
                            ("10_to_19mm",2.72,1.27,5.81,.010),
                            ("20mm_or_more",2.65,.93,7.53,.068)]}
    return {"enrolled":229,"endoscopy_followup":170,"survival_followup":205,
      "recurrences":70,"recurrence_percent_among_endoscopy_followup":pct(70,170),
      "table3_known_size_n":sum(size_n),"table3_known_size_events":sum(size_e),
      "table3_logrank_diameter_4_group_p":.027,"table4_size_reference":"<5 mm","table4_size_rows":tabs,
      "raw_recurrence_count_if_10mm_or_larger":[size_e[2]+size_e[3],size_n[2]+size_n[3]],
      "TCM_Table3_p_logrank":.163,"TCM_table3_RFS_months_yes_no":[46,18],
      "TCM_table3_crude_events_n_yes_no":[[52,128],[18,42]],
      "TCM_table3_crude_fisher_p":round(exact_bin([128,42],[52,18]),12),
      "TCM_table4_adjusted_HR":.55,"TCM_table4_adjusted_P_printed":.046,
      "earlier_nonrandomized_observation_context":{"raw_pearson":pearson_bin([82,54],[21,22]),
          "raw_P_printed":.063,"logrank_P_printed":.001}}

if __name__=="__main__":
    print(json.dumps({"shanghai_lineage":shanghai(),"li_77":li(),"wang_160":wang(),
                      "chen_229":chen23()},ensure_ascii=False,indent=2,sort_keys=True))
