"""Reproduce article-level aggregate statistics without individual records."""
import json
from fractions import Fraction as Q
from itertools import product
from math import comb, exp
from pathlib import Path

D=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def two_col_pearson(rows):
    n=sum(sum(row) for row in rows)
    m=sum(a for a,b in rows)
    p=Q(m,n)
    stat=sum((a-(a+b)*p)**2/((a+b)*p*(1-p)) for a,b in rows)
    df=len(rows)-1
    assert df==2
    return {"chi2":float(stat), "df":df, "p":exp(-float(stat)/2)}

def fisher_two_col(rows):
    sizes=[sum(r) for r in rows]
    n=sum(sizes); m=sum(b for a,b in rows)
    def mass(ns):
        p=1
        for s,k in zip(sizes,ns):
            p*=comb(s,k)
        return p
    o=mass([b for a,b in rows])
    weights=[mass(ks) for ks in product(*(range(min(m,s)+1) for s in sizes)) if sum(ks)==m]
    assert sum(weights)==comb(n,m)
    return float(Q(sum(w for w in weights if w<=o),comb(n,m)))

def yuan(a,b,c):
    d,n=a["pathology_ADM"],a["pathology_GBC_le_T2"]
    tp,fp=a["wall_intact_ADM"],a["wall_intact_GBC"]
    tn=n-fp; fn=d-tp
    se,sp=Q(tp,d),Q(tn,n)
    j=se+sp-1
    acc=Q(tp+tn,d+n)
    ba=(se+sp)/2
    assert round(float(j),2)==.63
    assert round(float(acc),2)==round(float(ba),2)==float(a["Youden_print"])
    by_location=two_col_pearson(a["locations_ADM_GBC"])
    assert round(by_location["p"],3)==float(a["location_P_print"])
    comp=[]
    for i,name in enumerate(a["shared_markers"]):
        comp.append({"marker":name,"early_ADM_fraction":[b["ADM_markers"][i],b["pathology_ADM"]],
         "early_GBC_fraction":[b["GBC_markers"][i],b["pathology_GBC_le_T2"]],
         "later_ADM_fraction":[a["ADM_markers"][i],d],"later_GBC_fraction":[a["GBC_markers"][i],n]})
    review=100*Q(a["ADM_markers"][1],d)
    assert round(float(review),1)==float(c["ADM_CEUS_display_percent"])
    return {"TP_FN_TN_FP":[tp,fn,tn,fp],"sensitivity":float(se),"specificity":float(sp),"j":float(j),
      "j_fraction":str(j),"accuracy":float(acc),"balanced_accuracy_or_binary_auc":float(ba),
      "location_pearson":by_location,"edition_marker_summary":comp,"later_quote_CEUS_percent":float(review)}

def compatible(value,s,places=2):
    return abs(Q(value)-Q(s))<=Q(1,2*10**places)

def wang(a):
    rows=a["enhancement_heterogeneous_homogeneous"]
    assert [sum(r) for r in rows]==a["group_size"]
    p=two_col_pearson(rows)
    assert abs(p["chi2"]-1.48551407742584)<1e-14
    p["fisher_freeman_halton_probability_order"]=fisher_two_col(rows)
    n1,n0=a["group_size"][0],sum(a["group_size"][1:])
    scores=[]
    for label in ["CEUS","enhanced_CT"]:
        pr=a[label+"_print"]
        hit=[]; without_se=[]
        for tp,tn in product(range(n1+1),range(n0+1)):
            fn,fp=n1-tp,n0-tn
            if (tp+fp)*(tn+fn)==0: continue
            v=[Q(tn,n0),Q(tp,n1),Q(tp,tp+fp),Q(tn,tn+fn)]
            ok=[compatible(w,r) for w,r in zip(v,pr)]
            entry={"TP_FN_TN_FP":[tp,fn,tn,fp],"scores_in_printed_order":[float(w) for w in v],
              "half_last_digit_compatible":[bool(x) for x in ok],
              "sensitivity_truncated_to_two_places":float(Q((v[1]*100)//1,100))}
            if all(ok): hit.append(entry)
            if ok[0] and ok[2] and ok[3]: without_se.append(entry)
        scores.append({"modality":label,"all_four_candidate_count":len(hit),"excluding_sensitivity_candidates":without_se})
    assert [z["all_four_candidate_count"] for z in scores]==[0,1]
    assert scores[0]["excluding_sensitivity_candidates"][0]["TP_FN_TN_FP"]==[24,3,27,7]
    assert len(scores[0]["excluding_sensitivity_candidates"])==1
    assert scores[1]["excluding_sensitivity_candidates"][0]["TP_FN_TN_FP"]==[23,4,28,6]
    return {"same_3x2_enhancement_test":p,"same_single_working_point_reconstruction":scores}

def tang(a):
    n=a["pathology_ADM_n"]
    x,y=a["matches_US"],a["matches_CEUS"]
    assert y==n
    return {"only_path_ADM_positive_group":n,"US_match_rate":float(Q(x,n)),
      "CEUS_match_rate":float(Q(y,n)),"discordances_US_only_vs_CEUS_only":[0,y-x],
      "usual_two_sided_exact_McNemar":float(Q(2,2**(y-x)))}

if __name__=="__main__":
    print(json.dumps({"yuan":yuan(D["yuan_2018"],D["yuan_2017"],D["chinese_review_2023"]),
      "wang":wang(D["wang_2019"]),"tang":tang(D["tang_2015"])},ensure_ascii=False,indent=2,sort_keys=True))
