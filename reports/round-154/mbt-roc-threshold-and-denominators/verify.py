#!/usr/bin/env python3
"""Reproduce rounded diagnostic tables and empirical ROC feasibility from aggregate print only."""
import json
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path

D=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
N=D["group_maxima"]
TH=Q(D["abstract_dual_rate"])
T=D["table4"]
COMPS=("mci_vs_nc","mci_vs_sci","mci_vs_nc_and_sci","mci_vs_ad")

def getbox(text,extra=Q(0)):
    half=Q(1,2*10**len(text.partition(".")[2]))+extra
    return Q(text)-half,Q(text)+half

def kbox(n,text,extra=Q(0)):
    lo,hi=getbox(text,extra)
    return max(0,ceil(lo*n)),min(n,floor(hi*n))

def nums(n,text,extra=Q(0)):
    lo,hi=kbox(n,text,extra)
    return range(lo,hi+1)

def any_nums(nmax,text,extra=Q(0)):
    return [(k,n) for n in range(1,nmax+1) for k in nums(n,text,extra)]

def inside(q,label):
    a,b=getbox(label)
    return a<=q<=b

def textq(q):
    return {"ratio":str(q),"value":round(float(q),9)}

def point_matches(row,maxp,maxn):
    out=[]
    for tp,p in any_nums(maxp,row["se"]):
        for tn,n in any_nums(maxn,row["sp"]):
            fp,fn=n-tn,p-tp
            if not (tp+fp and tn+fn):
                continue
            ppv,npv=Q(tp,tp+fp),Q(tn,tn+fn)
            s=Q(tp,p)+Q(tn,n)
            ys=s-1
            if all(inside(x,row[k]) for x,k in [(ppv,"ppv"),(npv,"npv"),(ys,"youden")]):
                least_s=Q(ceil(p*TH),p)+Q(ceil(n*TH),n)
                out.append({"counts":{"TP":tp,"FP":fp,"TN":tn,"FN":fn},"positives":p,"negatives":n,
                            "se":textq(Q(tp,p)),"sp":textq(Q(tn,n)),"ppv":textq(ppv),"npv":textq(npv),
                            "youden":textq(ys),"se_plus_sp":textq(s),"minimum_joint_threshold_counts":[ceil(p*TH),ceil(n*TH)],
                            "minimum_se_plus_sp_if_both_at_least_threshold":textq(least_s),
                            "joint_threshold_sum_minus_printed_best":textq(least_s-s)})
    return out

def auc_lattice_join(m,n0,n1,first,second,union,extra):
    # Twice the Mann–Whitney counts: 1 credit for a tie, 2 for a consistently ordered pair.
    # For disjoint control sets at the same scoring, the combined numerator is additive.
    a0,b0=kbox(2*m*n0,first,extra)
    a1,b1=kbox(2*m*n1,second,extra)
    au,bu=kbox(2*m*(n0+n1),union,extra)
    return a0<=b0 and a1<=b1 and au<=bu and max(a0+a1,au)<=min(b0+b1,bu)

def nested_fits(table,extra):
    nc,sci,union=[table[k] for k in COMPS[:3]]
    m_pool=[m for m in range(1,N["amci"]+1) if all(nums(m,t["se"],extra) for t in (nc,sci,union))]
    nc_pool=[n for k,n in any_nums(N["nc"],nc["sp"],extra)]
    sci_pool=[n for k,n in any_nums(N["sci"],sci["sp"],extra)]
    fitted=[]
    for m in m_pool:
        for a in nc_pool:
            for b in sci_pool:
                if nums(a+b,union["sp"],extra) and auc_lattice_join(m,a,b,nc["auc"],sci["auc"],union["auc"],extra):
                    fitted.append([m,a,b])
    return fitted

def rstrict(txt,p):
    return [((k,n)) for n in range(1,p+1) for k in range(n+1)
            if Q(txt)<=Q(k,n)<Q(txt)+Q(1,1000)]

def main():
    a=point_matches(D["cutoffs"]["TDPR"],N["amci"],N["nc"])
    b=point_matches(D["cutoffs"]["TPR"],N["ad"],N["amci"])
    breverse=point_matches(D["cutoffs"]["TPR"],N["amci"],N["ad"])
    assert len(a)==len(b)==1 and not breverse
    assert [a[0]["positives"],a[0]["negatives"]]==[67,41]
    assert [b[0]["positives"],b[0]["negatives"]]==[26,66]
    assert a[0]["joint_threshold_sum_minus_printed_best"]["value"]>0
    assert b[0]["joint_threshold_sum_minus_printed_best"]["value"]>0
    maxmins={name:max(min(Q(row[name]["sp"]),Q(row[name]["se"])) for row in T.values()) for name in COMPS}
    assert sum(all(Q(row[name][field])>=TH for field in ("sp","se"))
               for row in T.values() for name in COMPS)==0
    nested={k:nested_fits(v,Q(0)) for k,v in T.items()}
    wide={k:nested_fits(v,Q(1,20000)) for k,v in T.items()}
    assert [k for k,v in nested.items() if not v]==["FR","PFR","DBI"]
    assert [k for k,v in wide.items() if not v]==["DBI"]
    db=T["DBI"]
    dbn,dbs,dbu=[db[k] for k in COMPS[:3]]
    s_ok=any_nums(N["sci"],dbs["sp"])
    s_wide=any_nums(N["sci"],dbs["sp"],Q(1,20000))
    assert not s_ok and not s_wide
    s_trunc=rstrict(dbs["sp"],N["sci"])
    assert s_trunc==[(20,29)]
    y=any_nums(N["nc"],dbn["sp"])
    assert y==[(28,41)]
    comb_pool=[(k,n) for k,n in any_nums(N["nc"]+N["sci"],dbu["sp"]) if n>41]
    desc=[]
    for k,n in comb_pool:
        sci=n-41
        nominal=(41*Q(dbn["auc"])+sci*Q(dbs["auc"]))/n
        a0,b0=getbox(dbn["auc"])
        a1,b1=getbox(dbs["auc"])
        al,au=getbox(dbu["auc"])
        low,high=(41*a0+sci*a1)/n,(41*b0+sci*b1)/n
        desc.append({"total_control_n":n,"implied_sci_n":sci,"total_control_true_negatives":k,
                     "nominal_weighted_auc":textq(nominal),"pooled_auc_possible_with_rounding":max(low,al)<=min(high,au)})
    assert [z["implied_sci_n"] for z in desc if z["pooled_auc_possible_with_rounding"]]==[28]
    c3=D["table3"]
    moca={k:Q(v["ci"][0])<=0<=Q(v["ci"][1]) for k,v in c3.items() if k.endswith("_moca")}
    assert all(moca.values())
    norm=D["norm_consensus"]
    e,normmbt=norm["expert_survey_criteria"],norm["mbt_printed_survey"]
    selection={"median":Q(normmbt["median"])>=Q(e["median_min"]),
               "cv":Q(normmbt["cv"])<Q(e["cv_exclusive_max"]),
               "iqr":Q(normmbt["iqr"])<=Q(e["iqr_max"])}
    assert selection=={"median":False,"cv":False,"iqr":True} and norm["included_in_table3"]
    out={"TDPR_amci_positive_nc_negative":a,"TPR_ad_positive_amci_negative":b,"TPR_amci_positive_ad_negative":breverse,
         "table4_operating_points_passing_joint_0p8":0,"table4_operating_points_total":len(T)*len(COMPS),
         "table4_published_largest_minimum_of_rates_by_comparison":{k:textq(q) for k,q in maxmins.items()},
         "table4_nested_sample_necessary_condition_standard_rounding":nested,
         "table4_nested_sample_necessary_condition_double_rounding_outer_envelope":wide,
         "dbi":{"nearest_candidates_sci_n_le_30":s_ok,"wide_candidates_sci_n_le_30":s_wide,
                "truncation_candidate_sci_n_le_30":s_trunc,"nc_fraction_candidates_n_le_41":y,
                "combined_specificity_and_auc_checks_if_nc_fixed_41":desc},
         "table3_moca_ci_including_zero":moca,"cn_norm_mbt_expert_survey_individual_criteria_pass":selection}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
