#!/usr/bin/env python3
"""Offline checks of primary-paper aggregates; standard-library Python 3."""
from fractions import Fraction as Q
from itertools import product
from math import exp
import json

# Cheng et al., Table 1 and §2.4; positive=pathology proliferative HCC.
# Rates shown as rounded hundredths of a percent, not proportions.
ROC_PRINTED = {
    "training": (113, 250, 8319, 6480, ".805"),
    "internal": (56, 100, 6786, 7500, ".793"),
    "external": (29, 55, 7241, 9091, ".842"),
}
# Negative-class counts from Table 1 (A) and Table 3 (B, C, D).
# A = HBV-DNA negative; B = incomplete capsule; C = necrotic/ischemic;
# D = rim arterial phase hyperenhancement.
NEGATIVE_MARGINS = {
    "training": (157, 119, 54, 6),
    "internal": (69, 51, 19, 5),
    "external": (46, 24, 3, 2),
}
SLOPES_IN_THOUSANDTHS = [758, 1640, 891, 1964]
OR_IN_THOUSANDTHS = [2135, 5155, 2437, 7130]
NAMES = ("HBV_DNA_negative", "incomplete_capsule", "necrosis_or_ischemia", "rim_arterial_hyperenhancement")
# Graphic 4: original image 945×609, with labels in the surrounding PDF layer.
FIG4_X_START = 24
FIG4_ENDS = [278,768,416,938]
# Figure 5G: original image 2634×2304, zero-based pixels, marker centers.
FIG5_X0, FIG5_X1, FIG5_Y0, FIG5_Y1 = 61,626,2235,1679
FIG5_POINTS = [(61,2235),(61,2159),(71,2159),(71,2043),(71,2024),
               (81,1966),(92,1967),(101,1871),(112,1832),(123,1832),
               (184,1795),(389,1737),(626,1679)]

def compatible_counts(d,rounded):
    return [i for i in range(d+1) if (2*rounded-1)*d <= 20000*i < (2*rounded+1)*d]

def confusion():
    out={}
    for s,(p,n,sens,spec,auc) in ROC_PRINTED.items():
        (tp,),(tn,) = compatible_counts(p,sens),compatible_counts(n,spec)
        out[s] = {"P":p,"N":n,"TP":tp,"FN":p-tp,"TN":tn,"FP":n-tn,
                  "sensitivity_printed_percent":sens/100,"specificity_printed_percent":spec/100,"AUC_printed":auc,
                  "marginal_counts_in_negative_class":dict(zip(NAMES,NEGATIVE_MARGINS[s]))}
    return out

def same_threshold_bound(cm):
    # Over all possible joint arrangements: at most C+D subjects have C or D.
    # If the printed false positives exceed that union, a positive decision at
    # C=D=0 is necessary. The A=B=1 score dominates all scores with C=D=0.
    assert min(SLOPES_IN_THOUSANDTHS)>0
    lower={}
    for s,d in cm.items():
        a,b,c,dd=NEGATIVE_MARGINS[s]
        lower[s]={"N":d["N"],"printed_FP":d["FP"],"at_most_C_or_D":min(d["N"],c+dd),
                  "at_least_FP_with_C_equals_D_equals_zero":max(0,d["FP"]-c-dd),
                  "at_least_A_and_B":max(0,a+b-d["N"])}
    ex=lower["external"]
    fu=ex["at_least_A_and_B"]
    return {"negative_class":lower,
            "cutoff_follows_training_or_internal_reported_point":{
                "external_FP_at_least":fu,
                "external_specificity_at_most":float(1-Q(fu,ex["N"])),
                "external_reported_FP":ex["printed_FP"],
                "minimum_FP_excess":fu-ex["printed_FP"]}}

def fig4():
    out=[]
    for i,(m,end,b,odds) in enumerate(zip(NAMES,FIG4_ENDS,SLOPES_IN_THOUSANDTHS,OR_IN_THOUSANDTHS)):
        x0,xmax = FIG4_X_START,FIG4_ENDS[-1]
        v=100*Q(end-x0,xmax-x0)
        possible_pixels = [100*Q(end+d2-x0-d0,xmax+dm-x0-d0)
                           for d0,d2,dm in product((-2,2),repeat=3)]
        # The reference segment is normalized to exactly 100, so its errors cancel.
        pixel = ([100.0,100.0] if i==3 else
                 [float(min(possible_pixels)),float(max(possible_pixels))])
        ref=Q(100*b,SLOPES_IN_THOUSANDTHS[-1])
        ref_ends=([100.0,100.0] if i==3 else
                  [float(Q(100*(2*b-1),2*SLOPES_IN_THOUSANDTHS[-1]+1)),
                   float(Q(100*(2*b+1),2*SLOPES_IN_THOUSANDTHS[-1]-1))])
        odds_lo,odds_hi=exp((b-.5)/1000),exp((b+.5)/1000)
        out.append({"term":m,"x0":x0,"x_end":end,"image_points":round(float(v),8),
                    "image_points_bound_2px":[round(z,8) for z in pixel],
                    "table4_same_scale_points":round(float(ref),8),
                    "table4_points_bound_allowing_rounding":[round(z,8) for z in ref_ends],
                    "intervals_disjoint":(pixel[1]<ref_ends[0] or pixel[0]>ref_ends[1]),
                    "printed_OR_compatible_with_exp_of_rounded_B":odds_lo < (odds+.5)/1000 and (odds-.5)/1000 < odds_hi})
    return out

def figure5_g(n,p):
    pts=[]
    bymarker=[]
    for x,y in FIG5_POINTS:
        (fp,) = [i for i in range(n+1) if abs(FIG5_X0+Q((FIG5_X1-FIG5_X0)*i,n)-x)<=3]
        (tp,) = [i for i in range(p+1) if abs(FIG5_Y0+Q((FIG5_Y1-FIG5_Y0)*i,p)-y)<=3]
        pts.append((fp,tp))
        bymarker.append({"x":x,"y":y,"cumulative_FP":fp,"cumulative_TP":tp})
    assert pts[0]==(0,0) and pts[-1]==(n,p)
    assert all(qa>=pa and qb>=pb for (pa,pb),(qa,qb) in zip(pts,pts[1:]))
    num=sum((x1-x0)*(y1+y0) for (x0,y0),(x1,y1) in zip(pts,pts[1:]))
    auc=Q(num,2*n*p)
    j=max(Q(tp,p)-Q(fp,n) for fp,tp in pts)
    maxima=[{"FP":fp,"TP":tp} for fp,tp in pts if Q(tp,p)-Q(fp,n)==j]
    return {"axis_pixels":[FIG5_X0,FIG5_X1,FIG5_Y0,FIG5_Y1],"tolerance_px":3,
            "markers":bymarker,"AUC_twice_pair_numerator":num,"AUC_twice_pair_denominator":2*n*p,
            "AUC":round(float(auc),12),"AUC_rounded_3_places":round(float(auc),3),
            "max_Youden":round(float(j),12),"max_Youden_points":maxima}

def main():
    cm=confusion()
    threshold=same_threshold_bound(cm)
    g=fig4()
    roc=figure5_g(cm["external"]["N"],cm["external"]["P"])
    flow={"southwest":{"surgery":2566,"excluded":[701,456,451,401,38]},
          "chongqing_second":{"surgery":367,"excluded":[102,56,50,54,21]}}
    for r in flow.values():
        r["analyzed"]=r["surgery"]-sum(r["excluded"])
    age={"table1_external":{"nonproliferative_mean_sd":[59,10],"proliferative_mean_sd":[54,11]},
         "difference_proliferative_minus_nonproliferative_years":-5,"printed_P":.045,
         "section_2_1_prose_direction":"proliferative group older"}
    assert threshold["cutoff_follows_training_or_internal_reported_point"]["external_FP_at_least"]==15
    assert threshold["negative_class"]["training"]["at_least_FP_with_C_equals_D_equals_zero"]==28
    assert threshold["negative_class"]["internal"]["at_least_FP_with_C_equals_D_equals_zero"]==1
    assert [r["intervals_disjoint"] for r in g]==[True,True,True,False]
    assert all(r["printed_OR_compatible_with_exp_of_rounded_B"] for r in g)
    assert roc["max_Youden_points"]==[{"FP":5,"TP":21}]
    assert roc["AUC_rounded_3_places"]==float(cm["external"]["AUC_printed"])
    assert sum(r["analyzed"] for r in flow.values())==603
    print(json.dumps({"confusion_matrix":cm,"fixed_threshold_bound":threshold,
                      "figure4":g,"figure5G":roc,"figure1_flow":flow,"external_age_direction":age,
                      "other_paper_QIMS":{"external_hybrid_AUC":.771,"external_DL_AUC":.788,
                          "comparison_P_abstract":".065","comparison_P_results":".650",
                          "ratio_results_P_over_abstract_P":float(Q(".650")/Q(".065"))}},
                     ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
