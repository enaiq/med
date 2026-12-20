#!/usr/bin/env python3
"""Xu 2024 and Ding 2023 public-summary audit. Standard library only, offline."""
from fractions import Fraction as Q
from statistics import NormalDist
from itertools import product, combinations
from math import exp, log, sqrt, erfc, gamma, pi
import json

Z = NormalDist().inv_cdf(.975)
POS, NEG = 28, 71
# Table 1 aggregate cell convention:
# event with factor, event without factor, no event with factor, no event without factor.
# For multinomial predictors, "without" here is the named reference category.
PUB_BINARY = {
    "cavernosal_invasion": {"counts": [10,18,14,57], "b":.816,"se":.494,"wald":2.724,"OR":2.262,"p":.099,"ci":[.979,1.061]},
    "poor_differentiation": {"counts": [10,18,4,67], "b":2.231,"se":.648,"wald":11.833,"OR":9.306,"p":.001,"ci":[.979,1.061]},
    "lymphovascular_invasion": {"counts": [8,20,4,67], "b":1.902,"se":.663,"wald":8.224,"OR":6.700,"p":.004,"ci":[1.826,24.584]},
    "other_primary_site_vs_prepuce": {"counts": [2,5,3,9], "b":.182,"se":.070,"wald":.029,"OR":1.200,"p":.865,"ci":[.147,9.768]},
    "glans_primary_site_vs_prepuce": {"counts": [21,5,59,9], "b":-.445,"se":.613,"wald":.528,"OR":.641,"p":.468,"ci":[.193,2.130]},
    "T2_vs_Ta_T1": {"counts": [6,19,9,57], "b":.693,"se":.590,"wald":1.381,"OR":2.000,"p":.240,"ci":[.629,6.355]},
}
# The same 95% CI appears in the age row and two other rows of Table 2.
AGE_ROW = {"b":.019,"se":.021,"wald":.816,"OR":1.019,"p":.366,"ci":[.979,1.061]}
MULTI = {
    "poor_differentiation":{"b":2.286,"se":.793,"wald":8.303,"OR":9.839,"p":.004,"ci":[2.078,46.591]},
    "lymphovascular_invasion":{"b":2.134,"se":.867,"wald":6.055,"OR":8.845,"p":.014,"ci":[1.544,46.250]},
    "NLR":{"b":1.043,"se":.385,"wald":7.348,"OR":2.838,"p":.007,"ci":[1.335,6.035]},
    "SII":{"b":.003,"se":.002,"wald":4.081,"OR":1.003,"p":.043,"ci":[1,1.006]},
}
CONT_APPROX_TABLE1 = {
    "BMI": {"mean_sd":[[23.40,3.91],[23.24,3.17]],"statistic":-1.166,"p":.826},
    "NLR": {"mean_sd":[[3.79,.87],[2.65,.97]],"statistic":-5.417,"p":"<.001"},
    "SII": {"mean_sd":[[755.34,200.76],[527.65,210.86]],"statistic":-4.903,"p":"<.001"},
}
RATES = {
    "NLR":{"auc":.811,"se_abstract":"0.893","se_body":"0.839","sp":"0.606"},
    "SII":{"auc":.772,"se_abstract":"0.643","se_body":"0.643","sp":"0.845"},
    "NLR_plus_SII":{"auc":.851,"se_abstract":"0.929","se_body":"0.929","sp":"0.648"},
}
# Figure 1, p. 402. Publisher raster resized to 670 x 639. Manual grey grid
# axes and minimum/maximum image rows consistent with the local color plateau.
PIXELS = {
    "size":[670,639], "axes":{"x_zero":133,"x_one":472,"y_zero":519,"y_one":73},
    "plateaus":{
       "NLR":{"x_band":[269,271],"y_minmax":[119,121],"step_span_y":[119,138]},
       "SII":{"x_band":[187,189],"y_minmax":[231,233]},
       "NLR_plus_SII":{"x_band":[254,256],"y_minmax":[103,106]},
    },
}
RELATED_TABLE1 = {
    "training":{"pos":164,"neg":892,"ILND":[120,137],"LVI":[41,68],"radiotherapy":[37,39],"chemotherapy":[52,22]},
    "hospital_external":{"pos":12,"neg":62,"ILND":[4,5],"LVI":[8,4],"radiotherapy":[4,10],"chemotherapy":[3,4]},
}


def pct_exact(count,total):
    return Q(count,total)


def three_decimal_hits(rate,n):
    v=Q(rate)
    return [k for k in range(n+1) if abs(Q(k,n)-v)<=Q(1,2000)]


def p_normal(z):
    return erfc(abs(z)/sqrt(2))


def p_student(t, nu):
    q = abs(t)
    c = gamma((nu+1)/2)/(sqrt(nu*pi)*gamma(nu/2))
    def pdf(x):
        return c*(1+x*x/nu)**(-(nu+1)/2)
    n=4096
    total=pdf(0)+pdf(q)+sum((4 if i%2 else 2)*pdf(q*i/n) for i in range(1,n))
    return 1-2*q*total/(3*n)


def from_counts(a,b,c,d):
    o=Q(a*d,b*c)
    beta=log(float(o))
    s=sqrt(sum(1/x for x in (a,b,c,d)))
    w=(beta/s)**2
    return {"OR":float(o),"OR_fraction":str(o),"b":beta,"se":s,"Wald":w,
            "p":p_normal(sqrt(w)),"ci":[exp(beta-Z*s),exp(beta+Z*s)]}


def fit_outputs(p):
    d={}
    b,s,o=p["b"],p["se"],p["OR"]
    d["exp_printed_b"]=exp(b)
    d["exp_b_with_0.0005_rounding_range"]=[exp(b-.0005),exp(b+.0005)]
    d["printed_or_rounding_range"]=[o-.0005,o+.0005]
    d["ordinary_wald_from_printed_b_se"]=(b/s)**2
    d["ordinary_wald_ci_from_printed_b_se"]=[exp(b-Z*s),exp(b+Z*s)]
    d["p_from_printed_one_df_wald"]=p_normal(sqrt(p["wald"]))
    lo,hi=p["ci"]
    d["geometric_center_of_printed_CI"]=sqrt(lo*hi)
    d["outer_geometric_center_range_for_0.0005_endpoint_rounding"]=[sqrt((lo-.0005)*(hi-.0005)),sqrt((lo+.0005)*(hi+.0005))]
    d["b_se_from_printed_ci_if_symmetric_log_wald"]=[(log(lo)+log(hi))/2,(log(hi)-log(lo))/(2*Z)]
    d["printed_b_or_rounding_ranges_disjoint"] = d["printed_or_rounding_range"][0] > d["exp_b_with_0.0005_rounding_range"][1] or d["printed_or_rounding_range"][1]<d["exp_b_with_0.0005_rounding_range"][0]
    return d


def joint_wald_polygon(p):
    """Feasible (b,SE) under the 3-decimal model cells except the OR cell."""
    lo_b,hi_b=p["b"]-.0005,p["b"]+.0005
    lo_s,hi_s=p["se"]-.0005,p["se"]+.0005
    lo_w,hi_w=p["wald"]-.0005,p["wald"]+.0005
    lo,hi=p["ci"]
    # a*b + c*SE <= d, including the Wald-ratio bounds as linear constraints.
    q=[(1,0,hi_b),(-1,0,-lo_b),(0,1,hi_s),(0,-1,-lo_s),
       (1,-Z,log(lo+.0005)),(-1,Z,-log(lo-.0005)),
       (1,Z,log(hi+.0005)),(-1,-Z,-log(hi-.0005)),
       (1,-sqrt(hi_w),0),(-1,sqrt(lo_w),0)]
    pts=[]
    for (a,c,d),(e,f,g) in combinations(q,2):
        det=a*f-e*c
        if abs(det)<1e-12:continue
        b,s=(d*f-c*g)/det,(a*g-d*e)/det
        if all(z*b+y*s<=x+1e-12 for z,y,x in q):pts.append((b,s))
    if not pts:return {"feasible":False}
    mid=tuple(sum(v[i] for v in pts)/len(pts) for i in range(2))
    b,s=mid
    return {"feasible":True,"point_example":{
        "b":b,"se":s,"wald":(b/s)**2,"p":p_normal(b/s),
        "OR":exp(b),"ci":[exp(b-Z*s),exp(b+Z*s)]},
        "OR_range": [exp(min(b for b,s in pts)),exp(max(b for b,s in pts))]}


def t_summaries(p,n=POS,m=NEG):
    (x,s),(y,t)=p
    pool=sqrt(((n-1)*s*s+(m-1)*t*t)/(n+m-2))
    z=(x-y)/(pool*sqrt(1/n+1/m))
    a,b=s*s/n,t*t/m
    w=(x-y)/sqrt(a+b)
    df=(a+b)**2/(a*a/(n-1)+b*b/(m-1))
    return {"abs_pooled_t":abs(z),"pooled_df":n+m-2,"pooled_p_two_sided":p_student(z,n+m-2),
            "abs_welch_t":abs(w),"welch_df":df,"welch_p_two_sided":p_student(w,df)}


def verify():
    cells={}
    for name,p in PUB_BINARY.items():
        pair=from_counts(*p["counts"])
        rounded=all(abs(p[col]-pair[calc])<=.0005 for col,calc in (("b","b"),("se","se"),("wald","Wald"),("OR","OR"),("p","p")))
        cells[name]={"printed":p,"from_original_counts":pair,"b_se_wald_or_p_all_round":rounded,
                     "ci_endpoints_both_round":[abs(x-y)<=.0005 for x,y in zip(p["ci"],pair["ci"])]}
    assert cells["cavernosal_invasion"]["b_se_wald_or_p_all_round"]
    assert cells["poor_differentiation"]["b_se_wald_or_p_all_round"]
    assert not any(cells["cavernosal_invasion"]["ci_endpoints_both_round"])
    assert not any(cells["poor_differentiation"]["ci_endpoints_both_round"])
    assert all(cells["other_primary_site_vs_prepuce"]["ci_endpoints_both_round"])
    multi={name:{"printed":p,**fit_outputs(p)} for name,p in MULTI.items()}
    assert multi["lymphovascular_invasion"]["printed_b_or_rounding_ranges_disjoint"]
    assert not multi["poor_differentiation"]["printed_b_or_rounding_ranges_disjoint"]
    assert not multi["NLR"]["printed_b_or_rounding_ranges_disjoint"]
    for key in ("lymphovascular_invasion","poor_differentiation","NLR"):
        multi[key]["joint_b_se_wald_ci_geometry_without_using_OR"] = joint_wald_polygon(MULTI[key])

    assert multi["lymphovascular_invasion"]["joint_b_se_wald_ci_geometry_without_using_OR"]["feasible"]
    # Independent closed form: beta = log(U)*sqrt(W)/(sqrt(W)+z).
    # It increases in U > 1 and W > 0.
    x=multi["lymphovascular_invasion"]
    wm,xu=MULTI["lymphovascular_invasion"]["wald"],MULTI["lymphovascular_invasion"]["ci"][1]
    def solve_or(u,w):
        return exp(log(u)*sqrt(w)/(sqrt(w)+Z))
    two_cells=[solve_or(xu-.0005,wm-.0005),solve_or(xu+.0005,wm+.0005)]
    x["closed_form_or_range_from_wald_and_upper_ci_only"]=two_cells
    assert all(abs(a-b)<1e-11 for a,b in zip(two_cells,x["joint_b_se_wald_ci_geometry_without_using_OR"]["OR_range"]))
    assert all(8.4495 <= v < 8.4505 for v in two_cells)

    tb1={}
    for key,p in CONT_APPROX_TABLE1.items():
        vals=p["mean_sd"]
        corners=[t_summaries([[vals[0][0]+a,vals[0][1]+b],[vals[1][0]+c,vals[1][1]+d]]) for a,b,c,d in product((-.005,.005),repeat=4)]
        tb1[key]={"printed":p,"from_printed_means_and_sd":t_summaries(vals),
                  "absolute_t_ranges_over_display_rounding_corners":{
                      z:[min(q[z] for q in corners),max(q[z] for q in corners)] for z in ("abs_pooled_t","abs_welch_t")}}
    assert tb1["BMI"]["absolute_t_ranges_over_display_rounding_corners"]["abs_pooled_t"][1] < 1.166-.0005
    assert tb1["NLR"]["absolute_t_ranges_over_display_rounding_corners"]["abs_pooled_t"][0] < 5.417 < tb1["NLR"]["absolute_t_ranges_over_display_rounding_corners"]["abs_pooled_t"][1]
    assert tb1["SII"]["absolute_t_ranges_over_display_rounding_corners"]["abs_pooled_t"][0] < 4.903 < tb1["SII"]["absolute_t_ranges_over_display_rounding_corners"]["abs_pooled_t"][1]
    tb1["age_as_reported_z"]={"shown_z":-1.159,"shown_p":.246,"two_sided_p":p_normal(1.159)}
    tb1["tumor_size_as_reported_z"]={"shown_z":2.640,"shown_p":.244,"two_sided_p":p_normal(2.640),"two_sided_z_abs_if_p_exactly_printed":NormalDist().inv_cdf(1-.244/2)}
    tb1["bmi_as_reported_test_statistic"]={"shown_abs_t":1.166,"p_from_t_df97":p_student(1.166,97),"normal_reference_p":p_normal(1.166)}
    rates={}
    axes=PIXELS["axes"]
    dx=axes["x_one"]-axes["x_zero"]; dy=axes["y_zero"]-axes["y_one"]
    for name,p in RATES.items():
        q=p.copy()
        q["TP_abstract_candidates"]=three_decimal_hits(p["se_abstract"],POS)
        q["TP_body_candidates"]=three_decimal_hits(p["se_body"],POS)
        q["TN_candidates"]=three_decimal_hits(p["sp"],NEG)
        (tp,),(tn,)=q["TP_abstract_candidates"],q["TN_candidates"]
        fp,fn=NEG-tn,POS-tp
        q["aggregate_point_compatible"]={"TP":tp,"FP":fp,"TN":tn,"FN":fn}
        pix=PIXELS["plateaus"][name]
        q["figure_plateau_ylim_calibrated_tpr"]=sorted((axes["y_zero"]-i)/dy for i in pix["y_minmax"])
        q["figure_projected_abstract_x_y"]=[axes["x_zero"]+dx*float(Q(fp,NEG)),axes["y_zero"]-dy*float(Q(tp,POS))]
        q["figure_projected_body_y"]=axes["y_zero"]-dy*float(Q(p["se_body"]))
        q["figure_plateau_midpoint_tpr"]=(axes["y_zero"]-sum(pix["y_minmax"])/2)/dy
        assert min(pix["y_minmax"])-2 <= q["figure_projected_abstract_x_y"][1] <= max(pix["y_minmax"])+2
        rates[name]=q
    assert rates["NLR"]["TP_body_candidates"]==[]
    assert rates["NLR"]["figure_projected_body_y"] > PIXELS["plateaus"]["NLR"]["step_span_y"][1]+5

    ding={}
    for cohort, p in RELATED_TABLE1.items():
        ding[cohort]={"pos":p["pos"],"neg":p["neg"],"binary_marker_points":{}}
        for k,v in p.items():
            if not isinstance(v,list):continue
            tp,fp=v
            n,m=p["pos"],p["neg"]
            bi_auc=(pct_exact(tp,n)+pct_exact(m-fp,m))/2
            ding[cohort]["binary_marker_points"][k]={"TP":tp,"FP":fp,"binary_same_marker_auc":float(bi_auc),"auc_as_fraction":str(bi_auc)}
    a=Q("0.848"); cp=Q("0.887"); cs=Q("0.837")
    ding["XGB_headline_vs_table3"]={
        "training_prose":{"accuracy":"0.848","sensitivity":"0.887","specificity":"0.837"},
        "table3_accuracy":"0.867","prose_accuracy_correct_count_if_pooled":three_decimal_hits(str(a),1056),
        "table3_correct_count_if_pooled":three_decimal_hits("0.867",1056),
        "single_pooled_TP_if_n164_and_prose_sensitivity":three_decimal_hits(str(cp),164),
        "single_pooled_TN_if_n892_and_prose_specificity":three_decimal_hits(str(cs),892),
        "accuracy_from_prose_point_rates_given_published_class_weight":float((164*cp+892*cs)/1056),
        "tenfold_training_AUC":{"RF":.924,"XGB":.922},"XGB_external_AUC":.853,
    }
    return {"xu2024_table1_continuous":tb1,"xu2024_univariate_table2":cells,"xu2024_age_duplicate_reference":AGE_ROW,
            "xu2024_multivariable_table3":multi,"xu2024_ROC":rates,"xu2024_figure1_geometry":PIXELS,
            "ding2023_related_benchmark":ding}

if __name__=="__main__":
    print(json.dumps(verify(), ensure_ascii=False, sort_keys=True, indent=2))
