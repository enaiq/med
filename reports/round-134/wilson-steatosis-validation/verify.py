#!/usr/bin/env python3
"""Offline reproduction from public aggregate anchors only; Python standard library."""
from fractions import Fraction as Q
from itertools import product
from math import erfc, sqrt
import json

# Aggregate transcription: Shi et al. 2026, printed Table 2, p.1865.
# Columns AUC, accuracy, precision, sensitivity, specificity, F1, J, PPV, NPV.
KEYS = ("accuracy", "precision", "sensitivity", "specificity", "F1", "Youden", "PPV", "NPV")
NAMES = ("LR", "DT", "RF", "XGBoost", "LightGBM", "SVM", "ANN")
ROWS = {
    "train": (
        (738,728,752,910,312,823,222,752,602),
        (785,800,777,999,345,874,344,777,993),
        (840,802,780,994,360,875,355,780,966),
        (811,785,767,992,310,865,302,767,946),
        (826,797,778,991,353,872,344,778,946),
        (735,741,739,970,217,839,187,739,761),
        (771,759,778,915,403,841,318,778,675),
    ),
    "validation": (
        (729,713,751,879,331,810,210,751,544),
        (785,808,786,995,379,878,374,786,970),
        (809,813,793,990,408,881,398,793,945),
        (804,799,780,990,361,873,351,780,938),
        (815,820,798,995,420,885,415,798,973),
        (722,731,743,938,254,829,193,743,642),
        (734,754,777,907,402,837,310,777,654),
    ),
}
TOTAL, TOTAL_P = 1862, 1296
PRINTED = {"train":1296, "validation":566}

def ceildiv(x, y):
    return -(-x // y)

def same_round(num, den, integer, closed=False):
    lhs, h = (2*integer-1)*den, 2000*num
    rhs = (2*integer+1)*den
    return lhs <= h and (h <= rhs if closed else h < rhs)

def allowed_counts(den, integer):
    return range(max(0,ceildiv((2*integer-1)*den,2000)),
                 1+min(den,((2*integer+1)*den)//2000))

def scan(vals, closed=False):
    a, pr, se, sp, f1, j, ppv, npv = vals
    assert se > sp
    out = {}
    for n in range(2, TOTAL+1):
        # acc = (p/n)Se + (1-p/n)Sp. Allow both endpoints for this necessary
        # filter, then verify individual rounding with integer arithmetic.
        lo = max(1,ceildiv((a-sp-1)*n,se-sp))
        hi = min(n-1,((a-sp+1)*n)//(se-sp))
        for p in range(lo,hi+1):
            q = n-p
            for tp in allowed_counts(p,se):
                for tn in allowed_counts(q,sp):
                    fp,fn = q-tn,p-tp
                    if tp+fp==0 or tn+fn==0:
                        continue
                    pairs=((tp+tn,n),(tp,tp+fp),(tp,p),(tn,q),
                           (2*tp,2*tp+fp+fn),(tp*q+tn*p-p*q,p*q),
                           (tp,tp+fp),(tn,tn+fn))
                    if all(same_round(num,den,k,closed)
                           for (num,den),k in zip(pairs,vals)):
                        out.setdefault((n,p),[]).append((tp,tn))
    return out

def packed(pools):
    return [{"n":n,"positive":p,"negative":n-p} for n,p in sorted(pools)]

def intersection(scans):
    return set.intersection(*(set(x) for x in scans))

def roc_bound(auc, j):
    area_lo, j_hi = Q(2*auc-1,2000), Q(2*j+1,2000)
    area_hi = 1 - (1-j_hi)**2/2
    return {"printed_AUC":auc/1000, "printed_Youden":j/1000,
            "AUC_rounding_min":float(area_lo), "J_rounding_max":float(j_hi),
            "AUC_max_if_J_is_maximal":round(float(area_hi),10),
            "minimum_excess":round(float(area_lo-area_hi),10),
            "exceeds_bound":area_lo>area_hi}

def points(tp,tn,p,q):
    fp,fn=q-tn,p-tp
    v=(Q(tp+tn,p+q),Q(tp,tp+fp),Q(tp,p),Q(tn,q),Q(2*tp,2*tp+fp+fn),
       Q(tp,p)+Q(tn,q)-1,Q(tp,tp+fp),Q(tn,tn+fn))
    return {k:round(float(x),9) for k,x in zip(KEYS,v)}

def figure_geometry():
    # Fig.3A official original JPEG (1974x2433); top-left is pixel coordinate 0,0.
    # The three violet trace sites and six grid digits are aggregate visual anchors.
    x0,x1,y0,y1 = 154.5,873.5,611.5,75.5
    e=3
    read=[]
    def calc(x,y,x0,x1,y0,y1):
        f=(x-x0)/(x1-x0)
        t=(y0-y)/(y0-y1)
        return f,t,t-f
    for x,y in [(400,190),(420,175),(440,156)]:
        f,t,j=calc(x,y,x0,x1,y0,y1)
        worst=min(calc(*(v+d for v,d in zip((x,y,x0,x1,y0,y1),ds)))[2]
                  for ds in product((-e,e),repeat=6))
        read.append({"x":x,"y":y,"FPR":round(f,6),"TPR":round(t,6),
                     "J":round(j,6),"J_min_under_pixel_error":round(worst,6)})
    return {"model":"LightGBM","axis_pixels":{"x_0":x0,"x_1":x1,"y_0":y0,"y_1":y1},
            "per_coordinate_error_pixels":e,"points":read}

def baseline_control():
    # Table 1 group-sex counts: fatty liver male/female; no fatty liver male/female.
    a,b,c,d=745,551,312,254
    n=a+b+c+d
    denom=(a+b)*(c+d)*(a+c)*(b+d)
    cross=abs(a*d-b*c)
    chi=Q(n*cross**2,denom)
    yates=Q(n,denom)*max(Q(0),Q(cross)-Q(n,2))**2
    return {"table1_sex":{"counts":[[a,b],[c,d]],"printed_P":.371,
                         "pearson_P":round(erfc(sqrt(float(chi)/2)),9),
                         "yates_P":round(erfc(sqrt(float(yates)/2)),9)},
            "figure1_flow":{"opened":2022,"exclusions":[100,35,10,15],
                            "analyzed":2022-sum([100,35,10,15])}}

def run():
    result={"input":{"total":TOTAL,"outcome_positive":TOTAL_P,"outcome_negative":TOTAL-TOTAL_P,
                     "printed_partition":PRINTED,"search_total_range":[2,TOTAL],
                     "rounding":"nearest .001, half up; also both boundary points included"},
            "partition":{},"exact_population_complement":[],"ROC_max_Youden":{},
            "figure3A":figure_geometry(),"controls":baseline_control()}
    commons=[]
    for split,rows in ROWS.items():
        scans=[scan(r[1:]) for r in rows]
        inclusive=[scan(r[1:],True) for r in rows]
        common=intersection(scans)
        commons.append(common)
        block = {"rows_compatible_at_printed_n":[m for m,v in zip(NAMES,scans)
                                                  if any(n==PRINTED[split] for n,p in v)],
                 "common":packed(common),"common_inclusive_endpoints":packed(intersection(inclusive)),
                 "individual_pool_counts":dict(zip(NAMES,map(len,scans))),
                 "per_model_at_minimum_common":[]}
        for n,p in sorted(common)[:1]:
            for name,row,s in zip(NAMES,rows,scans):
                for tp,tn in s[n,p]:
                    block["per_model_at_minimum_common"].append({"model":name,"n":n,"positive":p,
                        "TP":tp,"FN":p-tp,"TN":tn,"FP":n-p-tn,"rates":points(tp,tn,p,n-p),
                        "printed":dict(zip(KEYS,(x/1000 for x in row[1:])))})
        result["partition"][split]=block
        bounds = {m:roc_bound(r[0],r[6]) for m,r in zip(NAMES,rows)}
        result["ROC_max_Youden"][split]={"models":bounds,"exceeds":sum(x["exceeds_bound"] for x in bounds.values())}
    a,b=commons
    for n,p in sorted(a):
        if (TOTAL-n,TOTAL_P-p) in b:
            result["exact_population_complement"].append({"train":packed([(n,p)])[0],
                                                         "validation":packed([(TOTAL-n,TOTAL_P-p)])[0]})
    assert commons == [{(1305,908)},{(557,388),(1114,776),(1671,1164)}]
    assert len(result['exact_population_complement']) == 1
    assert result["partition"]["train"]["common_inclusive_endpoints"] == packed(commons[0])
    assert result["partition"]["validation"]["common_inclusive_endpoints"] == packed(commons[1])
    assert result["partition"]["train"]["rows_compatible_at_printed_n"] == ["DT","XGBoost","LightGBM"]
    assert not result["partition"]["validation"]["rows_compatible_at_printed_n"]
    assert [result["ROC_max_Youden"][s]["exceeds"] for s in ROWS] == [6,3]
    assert result["figure3A"]["points"][1]["J_min_under_pixel_error"] > .3445
    assert round(result["controls"]["table1_sex"]["yates_P"],3) == .371
    print(json.dumps(result,indent=2,ensure_ascii=False))

if __name__ == "__main__":
    run()
