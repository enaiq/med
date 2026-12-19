#!/usr/bin/env python3
"""Reproduce integer tables, nested-cutoff bounds, source counts and CI checks."""
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path
from statistics import NormalDist

D=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
Z95=NormalDist().inv_cdf(.975)

def R(s,p=None):
    if p is None:
        p=len(s.split(".")[1]) if "." in s else 0
    v=Fraction(s); e=Fraction(1,2*10**p)
    return v-e,v+e

def ok(v,s,places=None):
    a,b=R(s,places)
    return a<=v<b

def numerators(n, v, percent=False):
    lo,hi=R(v)
    if percent:
        lo/=100; hi/=100
    return [t for t in range(max(0,math.ceil(n*lo)),min(n+1,math.ceil(n*hi)))]

def cf(p,n,m, extra=True):
    for tp,tn in itertools.product(numerators(p,m["Se"]),numerators(n,m["Sp"])):
        fn,fp=p-tp,n-tn
        if not extra or (ok(Fraction(tp,tp+fp),m["PPV"]) and ok(Fraction(tn,tn+fn),m["NPV"])):
            yield {"positive_n":p,"negative_n":n,"TP":tp,"FN":fn,"FP":fp,"TN":tn}

def feasible_groups(groups, mm):
    out=[]
    ns=list(groups)
    for choice in itertools.product((-1,0,1),repeat=len(ns)):
        pos=[g for g,c in zip(ns,choice) if c==1]
        neg=[g for g,c in zip(ns,choice) if c==0]
        p=sum(groups[g] for g in pos)
        n=sum(groups[g] for g in neg)
        if p and n:
            for obs in cf(p,n,mm):
                out.append(dict(positive_complete_groups=pos,negative_complete_groups=neg, **obs))
    return out

def reconstruct():
    z=D["SCS"]; groups=z["published_clinical_groups"]; NN=sum(groups.values())
    ms=z["rows"]["labelled_MCI"]; ad=z["rows"]["labelled_AD"]
    answers={}
    for k,m in z["rows"].items():
        all_tables=[b for p in range(1,NN) for n in range(1,NN-p+1) for b in cf(p,n,m)]
        grp=feasible_groups(groups,m)
        complete=[t for t in all_tables if t["positive_n"]+t["negative_n"]==NN]
        assert len(complete)==len(grp)==1
        t=complete[0]
        p,n=t["positive_n"],t["negative_n"]
        out=dict(full_N=complete, all_at_most_N=all_tables, complete_clinical_group_partitions=grp,
                 actual_rates={"Se":t["TP"]/p, "Sp":t["TN"]/n, "PPV":t["TP"]/(t["TP"]+t["FP"]),
                 "NPV":t["TN"]/(t["TN"]+t["FN"]), "LR_unrounded":str(Fraction(t["TP"]*n,t["FP"]*p)),
                 "LR_using_printed":float(Fraction(m["Se"])/(1-Fraction(m["Sp"])))})
        answers[k]=out
    broad=answers["labelled_MCI"]["full_N"][0]
    narrow=answers["labelled_AD"]["full_N"][0]
    assert [broad[x] for x in ("TP","FN","FP","TN")]==[88,23,46,94]
    assert [narrow[x] for x in ("TP","FN","FP","TN")]==[28,3,12,208]
    assert numerators(groups["MCI"],ms["Se"])==[] and numerators(groups["NC"],ms["Sp"])==[]
    # Sweep all possible scatterings of predicted positives across four clinical groups
    # satisfying both observed thresholds on one monotonically used score.
    dist=[]
    for ad_wide in range(narrow["TP"],groups["AD"]+1):
        mci_wide=broad["TP"]-ad_wide
        for scd_wide in range(groups["SCD"]+1):
            nc_wide=broad["FP"]-scd_wide
            if not 0<=nc_wide<=groups["NC"]:
                continue
            caps=(mci_wide,scd_wide,nc_wide)
            feasible_tighter=any(a+b<=narrow["FP"] and narrow["FP"]-a-b<=caps[2]
               for a in range(caps[0]+1) for b in range(caps[1]+1))
            if 0<=mci_wide<=groups["MCI"] and feasible_tighter:
                dist.append((ad_wide,mci_wide,scd_wide,nc_wide))
    lo,hi=min(x[1] for x in dist),max(x[1] for x in dist)
    assert (lo,hi)==(57,60)
    axis=dict(conditional_on_same_score_same_people=True, positive_at_broad=broad["TP"]+broad["FP"],
              positive_at_strict=narrow["TP"]+narrow["FP"],ad_broad_range=[min(x[0] for x in dist),max(x[0] for x in dist)],
              mci_only_TP_range=[lo,hi],mci_only_Se_range=[lo/groups["MCI"],hi/groups["MCI"]],
              nc_only_Sp_outer_range=[1-max(x[3] for x in dist)/groups["NC"],1-min(x[3] for x in dist)/groups["NC"]])
    A=float(R(ms["AUC"])[0]); p,n=broad["positive_n"],broad["negative_n"]; fn,fp=broad["FN"],broad["FP"]
    v1=fn/(p-fn)/(p-1)*max(0., A-broad["TN"]/n)**2
    v2=fp/(n-fp)/(n-1)*max(0., A-broad["TP"]/p)**2
    low_sd=math.sqrt(v1+v2); upper_lb=A+Z95*low_sd
    assert upper_lb > float(R(z["consensus_CI_print"][1])[1])
    ci={"equal_tail_normal_Delong_only":True, "case_negative_score_influence_cap":broad["TN"]/n,
        "control_positive_score_influence_cap":broad["TP"]/p,"DeLong_SD_lower_bound":low_sd,
        "CI_upper_lower_bound":upper_lb,"printed_upper_max_before_rounding":float(R(z["consensus_CI_print"][1])[1])}
    return {"published_samples":groups,"enumeration":answers,"nested_cutoffs":axis,"conditional_CI_diagnostic":ci}

def ames():
    q=D["AMES"]; rows={}
    for group,entry in [("author_abstract",q["pubmed_MCI_vs_NC"]),("domestic_consensus",q["consensus_MCI"])]:
        t,n=q["groups"]["MCI"],q["groups"]["NC"]
        tp=numerators(t,entry["Se_pct"],True)
        tn=numerators(n,entry["Sp_pct"],True)
        rows[group]=dict(TP=tp,TN=tn,FP=[n-x for x in tn])
    assert rows["author_abstract"]["TN"]==[79] and rows["domestic_consensus"]["TN"]==[88]
    return rows

def eo():
    q=D["EOmciSS"]; k=q["test_7_90"]; a=q["app_initial"]; c=q["completed"]
    assert a-sum(q["app_precomplete_excluded"])==c
    assert sum(q["app_precomplete_202_components"])==202
    assert q["whole_analysis"]["MCI"]+q["whole_analysis"]["NCF"]==c-sum(q["postcomplete_excluded"])
    hold=q["holdout_group"]; m=q["whole_analysis"]
    guesses=list(cf(hold["MCI"],hold["NCF"],k,False)); wrong=list(cf(m["MCI"],m["NCF"],k,False))
    assert len(guesses)==1 and [guesses[0][x] for x in ("TP","FN","FP","TN")]==[62,11,26,149]
    assert wrong==[]
    tm=q["table3_TM_Acc6"]; l,u=tm["CI"]; beta=tm["Beta"]; odds=tm["OR"]
    return {"flow":[a,c,sum(m.values()),sum(hold.values())],"holdout_table":guesses,
            "naive_all_827_table":wrong,
            "education_exact_6":{"included_by_domestic_print":True, "excluded_by_article_main":True, "excluded_by_author_flow_figure":True,
                                 "excluded_by_author_supplement_prose":False},
            "TM_Acc6_conditional_log_Wald":{"printed_OR":odds,"geometric_CI_center":math.sqrt(l*u),
                  "implied_upper_given_lower_and_OR":odds*odds/l,
                  "implied_lower_given_upper_and_OR":odds*odds/u,
                  "P_from_lower_side":math.erfc(abs(beta)/(math.log(odds/l)/Z95)/math.sqrt(2)),
                  "P_from_upper_side":math.erfc(abs(beta)/(math.log(u/odds)/Z95)/math.sqrt(2))}}

def babri():
    q=D["BABRI"]; p,n=q["consensus_pooled"].values()
    a=float(R(q["source_SCREEN"]["AUC"])[0])
    # Each DeLong component consists of unit-interval rank means, with this mean A.
    se_max=math.sqrt(a*(1-a)*(1/(p-1)+1/(n-1)))
    l,u=q["source_SCREEN"]["CI"]
    min_width=float(R(u)[0]-R(l)[1])
    assert min_width>2*Z95*se_max
    return {"if_unweighted_independent_Delong_on_pooled_11466":True,"variance_SD_upper_bound":se_max,
            "CI_halfwidth_upper_bound":Z95*se_max,"published_CI_halfwidth_minimum":min_width/2}

if __name__=="__main__":
    print(json.dumps({"SCS":reconstruct(),"AMES":ames(),"EOmciSS":eo(),"BABRI":babri()},indent=2,sort_keys=True))
