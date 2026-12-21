"""Reproduce original-paper aggregate recodings without individual records."""
import json
from fractions import Fraction as F
from math import comb, erfc, exp, sqrt
from pathlib import Path

DATA=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def pct(x):
    return round(float(x)*100,9)

def compute(cm):
    a,b,c,d=cm # true positive, false negative, true negative, false positive
    n=a+b+c+d
    pred_pos, pred_neg = a+d,b+c
    truth_pos, truth_neg = a+b,c+d
    obs=F(a+c,n)
    exp=F(pred_pos*truth_pos+pred_neg*truth_neg,n*n)
    return {
       "accuracy":pct(obs),
       "sensitivity":pct(F(a,truth_pos)),
       "specificity":pct(F(c,truth_neg)),
       "ppv":pct(F(a,pred_pos)),
       "npv":pct(F(c,pred_neg)),
       "kappa":float((obs-exp)/(1-exp))
    }

def possibles(rate,n):
    d=len(rate.partition(".")[2])
    half=F(1,2*10**d)
    return [k for k in range(n+1) if F(rate)-half<=100*F(k,n)<=F(rate)+half]

def chiF(a,b,c,d):
    # Each row denotes a location, columns are its binary events/remaining.
    n=a+b+c+d
    denom=(a+b)*(c+d)*(a+c)*(b+d)
    det=abs(a*d-b*c)
    chi=F(n*det**2,denom)
    chi_y=n*max(F(0),det-F(n,2))**2/denom
    k,n1=a+c,a+b
    def mass(x):
        return F(comb(k,x)*comb(n-k,n1-x),comb(n,n1))
    obs=mass(a)
    probs=[mass(x) for x in range(max(0,n1-(n-k)),min(n1,k)+1)]
    exact=sum(x for x in probs if x<=obs)
    return {
      "pearson_chi2":float(chi),
      "pearson_p":erfc(sqrt(float(chi)/2)),
      "yates_p":erfc(sqrt(float(chi_y)/2)),
      "fisher_two_sided_probability_order":float(exact)
    }

def jiang(a):
    n, correct=a["n"],a["exact_matches"]
    tn,n0=a["specificity_fraction"]
    fp,fn=a["overstaging"],a["understaging"]
    tp=correct-tn
    assert tn+fp==n0 and tp+fn+tn+fp==n
    cm=[tp,fn,tn,fp]
    m=compute(cm)
    assert round(m["kappa"],3)==float(a["kappa_print"])
    k,d=a["sensitivity_print_fraction"]
    assert m["sensitivity"]==float(a["sensitivity_print_pct"]) and pct(F(k,d))==20
    return { "TP_FN_TN_FP":cm, "statistics_percent_except_kappa":m,
      "literal_print_sensitivity_fraction_percent":pct(F(k,d)),
      "difference_percentage_points":m["sensitivity"]-pct(F(k,d))}

def ma(a):
    z=[]
    for row in a["grouping"]:
        n,m,tp=row["n"],row["mri_involved"],row["path_among_mri_involved"]
        p=possibles(row["path_involved_print_percent"],n)
        assert p==[7]
        pn=n-p[0]
        fp=m-tp
        cm=[tp,p[0]-tp,pn-fp,fp]
        z.append({"location":row["location"],"n":n,"MRI_positive":m,"path_positive":p[0],
          "path_negative":pn,"matrix_TP_FN_TN_FP":cm,
          "false_positive_per_MRI_positive_percent":pct(F(fp,m)),
          "false_positive_per_path_negative_percent":pct(F(fp,pn))})
    f,b=z
    c=[x+y for x,y in zip(f["matrix_TP_FN_TN_FP"],b["matrix_TP_FN_TN_FP"])]
    assert c==[7,7,164,25] and sum(c)==a["n"]
    assert c[0]+c[1]==a["path_involved"] and c[0]+c[3]==a["mri_involved"]
    cm1,cm2=f["matrix_TP_FN_TN_FP"],b["matrix_TP_FN_TN_FP"]
    def diagnostictest(mode):
        if mode=="reported_false_pos_fraction":
            aa=[cm1[3],cm1[0],cm2[3],cm2[0]]
        elif mode=="conventional_false_positive_rate":
            aa=[cm1[3],cm1[2],cm2[3],cm2[2]]
        elif mode=="full_strata_mrCRM_positive":
            aa=[f["MRI_positive"],f["n"]-f["MRI_positive"],b["MRI_positive"],b["n"]-b["MRI_positive"]]
        else:
            aa=[f["path_positive"],f["path_negative"],b["path_positive"],b["path_negative"]]
        return {"row_order_first_then_second_location_event_nonevent":aa,**chiF(*aa)}
    out={k:diagnostictest(k) for k in (
        "reported_false_pos_fraction","conventional_false_positive_rate",
        "full_strata_mrCRM_positive","full_strata_pCRM_positive")}
    unmerged=a["mri_involved_by_location_table1_three_rows"]
    n=sum(r["n"] for r in unmerged)
    m=sum(r["MRI_positive"] for r in unmerged)
    assert n==a["n"] and m==a["mri_involved"]
    assert sum(r["n"] for r in unmerged[1:])==b["n"]
    assert sum(r["MRI_positive"] for r in unmerged[1:])==b["MRI_positive"]
    assert F(unmerged[1]["MRI_positive"],unmerged[1]["n"])==F(unmerged[2]["MRI_positive"],unmerged[2]["n"])
    ratio=F(m,n)
    x=sum((r["MRI_positive"]-r["n"]*ratio)**2/(r["n"]*ratio*(1-ratio)) for r in unmerged)
    assert abs(float(x)-out["full_strata_mrCRM_positive"]["pearson_chi2"])<1e-12
    three_p=exp(-float(x)/2)  # Exact survival formula for chi square with 2 degrees of freedom.
    assert round(three_p,3)==float(a["print_p"]["mri_involved_by_location"])
    out["full_strata_mrCRM_positive_table1_three_locations"] = {
        "rows_n_and_MRI_positive":unmerged,"pearson_df":2,"pearson_chi2":float(x),"pearson_p":three_p}
    assert 0.026<out["reported_false_pos_fraction"]["pearson_p"]<0.027
    assert 0.046<out["reported_false_pos_fraction"]["fisher_two_sided_probability_order"]<0.047
    assert round(out["full_strata_pCRM_positive"]["pearson_p"],2)==0.83
    assert not 0.0225<=out["full_strata_mrCRM_positive"]["pearson_p"]<=0.0235
    return {"strata":z,"overall_TP_FN_TN_FP":c,
            "overall_statistics_percent_except_kappa":compute(c),"comparisons":out}

def mercury(a):
    n,pc,mc,b=a["n"],a["path_clear"],a["mri_clear"],a["both_clear"]
    fn,fp=mc-b,pc-b
    tp=n-b-fn-fp
    c=[tp,fn,b,fp]
    assert c==[32,22,327,27]
    return {"if_involved_positive_TP_FN_TN_FP":c,"involved_positive_statistics":compute(c),
           "if_clear_positive_TP_FN_TN_FP":[b,fp,tp,fn],"clear_positive_statistics":compute([b,fp,tp,fn])}

if __name__=="__main__":
    print(json.dumps({"jiang":jiang(DATA["jiang"]),"ma":ma(DATA["ma"]),"mercury":mercury(DATA["mercury"])},
                     ensure_ascii=False,indent=2,sort_keys=True))
