#!/usr/bin/env python3
"""Audit of published aggregate counts, rounding, pooled moments and source fingerprints."""
import json
import math
from fractions import Fraction
from pathlib import Path

D=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))

def interval(s, places):
    d=Fraction(str(s)); h=Fraction(1,2*10**places)
    return d-h,d+h

def fits(v,s,places):
    lo,hi=interval(s,places)
    return lo<=v<hi

def intersects(i,j):
    return max(i[0],j[0]) <= min(i[1],j[1])

def matches(d,k,places):
    return [i for i in range(d+1) if fits(Fraction(i,d),k,places)]

def pooling(part):
    n,m=part["n_by_sex"]; a,b=part["mean_age_by_sex"]; s,t=part["sd_age_by_sex"]
    den=n+m
    pooled=(n*a+m*b)/den
    def sd(sp,tp,dist):
        return math.sqrt(((n-1)*sp**2+(m-1)*tp**2+(n*m/den)*dist**2)/(den-1))
    diff=abs(a-b)
    spread=sd(s,t,diff)
    sdn=[sd(s-.05,t-.05,max(0,diff-.1)),sd(s+.05,t+.05,diff+.1)]
    meann=[pooled-.05,pooled+.05]
    return {"age": [pooled,spread], "age_mean_outer":meann,"age_SD_outer":sdn,
            "mean_matches_printed":intersects(meann,interval(part["prose_age"][0],1)),
            "SD_matches_printed":intersects(sdn,interval(part["prose_age"][1],1))}

def roc(N,pos,m):
    TP=matches(pos,m["Se"],3)
    TN=matches(N-pos,m["Sp"],3)
    xs=[]
    for tp in TP:
        for tn in TN:
            fp,fn=N-pos-tn,pos-tp
            j=Fraction(tp,pos)+Fraction(tn,N-pos)-1
            if fits(j,m["J"],3):
                xs.append(dict(TP=tp,FN=fn,TN=tn,FP=fp,PPV=tp/(tp+fp),
                               pred_pos=(tp+fp)/N,Youden=float(j)))
    summary={k:[min(o[k] for o in xs),max(o[k] for o in xs)] for k in xs[0]} if xs else {}
    return {"n":N,"target_positive":pos,"compatible_TP_Se_only":TP,
            "compatible_TN_Sp_only":TN,"n_compatible_with_Youden":len(xs),
            "integer_ranges":summary}

def retina():
    x=D["retina"]; g=x["groups"]; res={}
    for name,r in g.items():
        ro={"n":sum(r["n_by_sex"]),"age_check":pooling(r)}
        ro["male_pct"]=100*r["n_by_sex"][0]/ro["n"]
        ro["male_pct_matches_printed"]=fits(Fraction(100*r["n_by_sex"][0],ro["n"]),r["prose_male_percent"],1)
        z9,z10=[sum(r[k]) for k in ("count_9_by_sex","count_10_by_sex")]
        ro.update({"gte9":z9,"gte10":z10,"exact_9":z9-z10,"fraction_9_of_gte9":(z9-z10)/z9,
                   "v4_image_count":sum(r["v4_images_by_sex"]),"final_image_count":sum(r["published_images_by_sex"])})
        if name!="development":
            ro["published_ROC"]=roc(ro["n"],ro["gte10"],x["roc_10_both_versions"][name])
        res[name]=ro
    assert res["development"]["age_check"]["mean_matches_printed"]
    assert res["external"]["age_check"]["mean_matches_printed"] and res["external"]["age_check"]["SD_matches_printed"]
    assert not res["development"]["age_check"]["SD_matches_printed"]
    assert not any(res["internal"]["age_check"][k] for k in ("mean_matches_printed","SD_matches_printed"))
    assert not res["external"]["male_pct_matches_printed"]
    p=x["v4_text"]["internal_positive"]
    bad=roc(res["internal"]["n"],p,x["roc_10_both_versions"]["internal"])
    assert bad["compatible_TP_Se_only"]==[] and bad["n_compatible_with_Youden"]==0
    assert res["internal"]["published_ROC"]["compatible_TP_Se_only"]==[521]
    assert res["external"]["published_ROC"]["compatible_TP_Se_only"]==[215]
    downstream={"later_236_if_internal_pct":236/res["internal"]["n"]*100,
                "later_236_if_external_pct":236/res["external"]["n"]*100,
                "positive_shift":res["internal"]["gte10"]-p,
                "v4_nearest_Se_lower":191/p,"v4_nearest_Se_upper":192/p}
    return {"published_groups":res,"medrxiv_v4_internal_ROC_check":bad,"cohort_label_check":downstream}

def stephan():
    s=D["stephan"]; Ns=s["analysis"]; n=sum(Ns)
    rows={}
    for field in ("height","tc"):
        calc=[]
        for j,(name,den,num,printed) in enumerate(zip(s["countries"],Ns,s[field+"_missing"],s[field+"_missing_printed_pct"])):
            a,b=Fraction(100*num,den),Fraction(100*num,n)
            calc.append(dict(country=name,denominator=den,count=num,printed=printed,
                         site_pct=float(a),pooled_pct=float(b),matches_site=fits(a,printed,1),
                         matches_pooled=fits(b,printed,1)))
        rows[field]=calc
    xs=rows["height"]
    assert all(k["matches_pooled"] and not k["matches_site"] for k in xs)
    assert all(k["matches_site"] and not k["matches_pooled"] for k in rows["tc"])
    ca=s["CAIDE_score_eligible_n"]
    edu=sum(s["CAIDE_education_no_schooling_count"]); men=sum(s["CAIDE_men_count"]); d=sum(ca)
    assert d==8359 and men==s["CAIDE_men_total_print"][0]
    return {"pooled_n":n,"rows":rows,"Caide_Appendix_Table5_1":{"n":d,"education_country_sum":edu,
        "education_country_sum_pct":100*edu/d,"education_total_print":s["CAIDE_education_no_schooling_total_print"],
        "education_total_using_own_denominator_pct":100*s["CAIDE_education_no_schooling_total_print"][0]/d,
        "corresponding_men_sum":men,"corresponding_men_pct":100*men/d},
        "china_comparison":s["china"]}

def anu():
    q=D["anu"]; a,b=q["AD_AUC_abstract"],q["AD_AUC_body_table3"]
    assert a!=b and sorted(a)==sorted(b)
    shift=[q["cohort_labels"][b.index(i)] for i in a]
    return {"by_cohort":{k:dict(n=n,minimum_age=m,abstract=x,table3=y) for k,n,m,x,y in
                        zip(q["cohort_labels"],q["cohort_n"],q["minimum_age"],a,b)},
            "abstract_numbers_actual_table3_labels":shift}

def bdsi():
    x=D["bdsi"]; age=x["example_age"]
    bare=age-x["age_range"][0]+x["points_for_education_lt12"]+x["points_for_prior_stroke"]
    out=[]
    for bmi,weight_loss in x["candidate_profiles"]:
        a=bare+(x["points_for_BMI_lt18_5"] if bmi<18.5 else 0)
        b=bare+(x["points_for_BMI_lt18_5"] if weight_loss else 0)
        out.append(dict(bmi=bmi,weight_loss=weight_loss,source_score=a,literal_substitution_score=b,
                        source_high=a>=x["score_cutoff"],substitution_high=b>=x["score_cutoff"]))
    assert all(x["source_high"]!=x["substitution_high"] for x in out)
    return out

if __name__=="__main__":
    print(json.dumps(dict(retina=retina(),stephan=stephan(),anu=anu(),bdsi=bdsi()),indent=2,sort_keys=True))
