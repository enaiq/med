#!/usr/bin/env python3
"""Offline reproducibility from published aggregate cells and figure geometry."""
from fractions import Fraction as F
from math import erfc, exp, lgamma, log, log1p, ceil, sqrt, log10
from statistics import NormalDist
from itertools import product
import json

XS = [133,142,152,170.5,180,198.5,208,236,245.5,255,264,273,283,320,330,339,349,377,395,424,442,499,545]
YS = [383,334,309,239,209.5,204.5,195,185,180,165,155,150,140,135,130,125,120,100,95.5,90,80.5,75,71]

PERFORMANCE_25 = ("0.81","0.89","0.84","0.80","0.81")
ROC_26 = {
    "auditory":{"AUC":.845,"se":"0.675","sp":"0.870","youden":"0.545","cutoff":.673},
    "EEG":{"AUC":.735,"se":"0.750","sp":"0.696","youden":"0.446","cutoff":.640},
    "combined":{"AUC":.862,"se":"0.875","sp":"0.783","youden":"0.658","cutoff":.589},
}
Z_TABLE2_25 = [("delta",-9.116,"<.001"),("theta",-.879,".379"),
               ("alpha",-2.924,"<.001"),("beta",-2.278,".023"),("gamma",-.493,".622")]


def p_z(z):
    return erfc(abs(z)/sqrt(2))


def betacf(a,b,x):
    qab,qap,qam=a+b,a+1,a-1
    c=1.0
    d=1-qab*x/qap
    floor=1e-300
    d=1/(d if abs(d)>floor else floor)
    h=d
    for m in range(1,15001):
        m2=2*m
        aa=m*(b-m)*x/((qam+m2)*(a+m2))
        d=1+aa*d; d=1/(d if abs(d)>floor else floor)
        c=1+aa/c; c=c if abs(c)>floor else floor
        h*=d*c
        aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2))
        d=1+aa*d; d=1/(d if abs(d)>floor else floor)
        c=1+aa/c; c=c if abs(c)>floor else floor
        ch=d*c
        h*=ch
        if abs(ch-1)<1e-13:
            return h
    raise ArithmeticError("incomplete beta iteration")


def regularized_beta(x,a,b):
    if x<=0:return 0.
    if x>=1:return 1.
    bt=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x<(a+1)/(a+b+2):
        return bt*betacf(a,b,x)/a
    return 1-bt*betacf(b,a,1-x)/b


def r_t_p(r,n):
    # For Spearman this is the usual t approximation, not an exact rank test.
    return regularized_beta(1-r*r,(n-2)/2,.5)


def ghits(v,n,precision):
    x=F(v)
    half=F(1,2*10**precision)
    return [i for i in range(n+1) if abs(F(i,n)-x)<=half]


def metrics(pos,neg,tp,tn):
    fp=neg-tn;fn=pos-tp
    return ((F(tp+tn,pos+neg),F(tp,tp+fp),F(2*tp,2*tp+fp+fn),F(tp,pos),F(tn,neg)))


def matching(n,positive=None):
    out=[]
    for p in range(1,n) if positive is None else [positive]:
        for tp in ghits(PERFORMANCE_25[3],p,2):
            for tn in ghits(PERFORMANCE_25[4],n-p,2):
                if all(abs(x-F(y))<=F(1,200) for x,y in zip(metrics(p,n-p,tp,tn),PERFORMANCE_25)):
                    out.append({"n_pos":p,"n_neg":n-p,"TP":tp,"TN":tn})
    return out


def project(coords,a,b,n):
    return [round((v-a)*n/(b-a)) for v in coords]


def score_grid(coords,a,b,n):
    return max(abs(q-a-(b-a)*k/n) for q,k in zip(coords,project(coords,a,b,n)))


def grid_search(coords,a,b,nmax=182):
    ds=[i/4 for i in range(-4,5)]
    out=[]
    for n in range(20,nmax+1):
        err,d0,d1=min((score_grid(coords,a+d0,b+d1,n),d0,d1) for d0,d1 in product(ds,repeat=2))
        if err<=1.+1e-12:
            out.append({"n":n,"min_max_pixel_error":err,"axis_offsets":[d0,d1]})
    return out


def logistic(eta):
    return 1/(1+exp(-eta))


def verify():
    wx=grid_search(XS,133,714)
    wy=grid_search(YS,652,71)
    assert [x["n"] for x in wx]==[62,124]
    assert [x["n"] for x in wy]==[117]
    k=project(XS,133,714,62);t=project(YS,652,71,117)
    num=sum((end-start)*y for start,end,y in zip(k,k[1:]+[62],t))
    assert num==6579
    # At FP=12, the vertical turn begins at the previous horizontal TP=94.
    i=k.index(12); assert t[i-1]==94 and t[i]==95
    m=metrics(117,62,94,50)
    acc,ppv,f1,se,sp=m
    assert [abs(x-F(y))<=F(1,200) for x,y in zip(m,PERFORMANCE_25)]==[False,True,True,True,True]
    near={n:matching(n) for n in (179,180,181,182,183)}
    assert near[181]==[{"n_pos":117,"n_neg":64,"TP":94,"TN":52}]
    assert near[182]==near[183]==[]
    eq={
      "for_figure_compatible_class_grid":{
        "pos":117,"neg":62,"FP":12,"TP":94,"TN":50,"FN":23,
        "rates_order":["accuracy","precision","f1","recall","specificity"],
        "rates":[float(q) for q in m],"fractions":[str(q) for q in m],
        "matches_all_other_four_as_printed":True,
        "recall_TP_grid":ghits("0.80",117,2),"specificity_TN_grid":ghits("0.81",62,2)},
      "coordinates_thumbnail_780x780":{"x_positions":XS,"y_positions":YS,
        "x_nominal_axis":[133,714],"y_nominal_axis":[652,71],
        "max_residual_threshold_pixels":1,"endpoint_offset_range_px":[-1,1],
        "endpoint_offset_increment_px":.25,"denominator_search":[20,182],
        "compatible_negative_grid":wx,"compatible_positive_grid":wy},
      "staircase_AUC":{"numerator":num,"denominator":62*117,"auc":float(F(num,62*117))},
      "all_threshold_metric_matches_by_total":near,
      "reported_cohort":{"positive":592,"negative":317,"total":909,"nominal_test_share":"0.20"},
      "notes":"the image grid is a geometric compatibility result, not a list of case IDs or scores",
    }
    ztbl={}
    for band,z,p in Z_TABLE2_25:
        val=p_z(z)
        ztbl[band]={"printed_z":z,"printed_p":p,"standard_two_sided_normal_p":val,
                    "normal_p_range_with_z_last_digit_rounding":sorted(p_z(abs(z)+d) for d in(-.0005,.0005))}
    assert ztbl["alpha"]["standard_two_sided_normal_p"]>.001
    corr={}
    for k,r in (("delta_language",-.171),("delta_abstract_reasoning",-.114),("delta_delayed_recall",-.166),
                ("alpha_global",-.113),("alpha_attention",-.075),("alpha_delayed_recall",-.091)):
       corr[k]={"r":r,"t_approx_p_at_909":r_t_p(r,909),
          "t_approx_p_range_at_909_with_rounding":sorted(r_t_p(abs(r)+q,909) for q in(-.0005,.0005))}
    rmax=.0915
    nmin=next(i for i in range(3,2500) if r_t_p(rmax,i)<.001)
    assert nmin>909 and corr["alpha_delayed_recall"]["t_approx_p_range_at_909_with_rounding"][0]>.001
    thr={}
    for name,v in ROC_26.items():
        p,=ghits(v["se"],40,3);n,=ghits(v["sp"],23,3)
        jj=F(p,40)+F(n,23)-1
        assert abs(jj-F(v["youden"]))<=F(1,2000)
        thr[name]={**v,"TP":p,"TN":n,"FP":23-n,"FN":40-p,"exact_youden":float(jj)}
    # At usual 25th-percentile conventions, count strictly below a positive
    # first quartile is at most floor(n/4)+1.
    case_n,ctrl_n=40,23
    q1={"MCI":{"n":case_n,"delta_mean_power":27.17,"theta_combined_ratio":2},
        "HC":{"n":ctrl_n,"delta_mean_power":30.95,"theta_combined_ratio":3}}
    for v in q1.values():
        n=v["n"]
        v["conservative_count_both_EEG_features_nonnegative"] = n-2*(n//4+1)
    count=sum(v["conservative_count_both_EEG_features_nonnegative"] for v in q1.values())
    etamax=-6.106+.0005
    pmax=logistic(etamax)
    sworst=sum(abs(b)+.0005 for b in(-.250,-.105,-.067,-.363))
    z_worst=etamax+sworst*sqrt(62)
    cut_mci_max=case_n-q1["MCI"]["conservative_count_both_EEG_features_nonnegative"]
    new={
        "source_coding":{"MCI":1,"HC":0},
        "published_intercept":-6.106,"published_slopes":[-.250,-.105,-.067,-.363],
        "untransformed_complete_case_conditional":{
            "public_quartiles_and_conservative_counts":q1,
            "probability_upper_bound_for_nonnegative_predictors_with_coefficient_rounding":pmax,
            "upper_bound_on_MCI_reaching_joint_cutoff":cut_mci_max,
            "observed_TP_at_joint_cutoff":thr["combined"]["TP"],
            "ordinary_unweighted_mle_sum_probability_upper":63-count+count*pmax,
            "required_probability_sum_if_unweighted_mle_same_63":40,
        },
        "all_four_same_63_z_standardized_alternative":{
            "z_absolute_upper_bound":sqrt(62),"logit_upper_with_coefficient_rounding":z_worst,
            "probability_upper_with_coefficient_rounding":logistic(z_worst),
            "minimum_rounded_cutoff":.5885,"ordinary_unweighted_mle_sum_probability_upper":63*logistic(z_worst)},
        "table7_coordinate_controls":thr,
    }
    assert cut_mci_max==22 and new["untransformed_complete_case_conditional"]["ordinary_unweighted_mle_sum_probability_upper"]<40
    assert logistic(z_worst)<.5885
    n=2*(1.96+.842)**2*5.085/(1.3**2)
    nd=NormalDist();lam=1.3/sqrt(5.085*(1/40+1/23))
    power=nd.cdf(lam-1.96)+nd.cdf(-lam-1.96)
    scale_controls={}
    for band,k,pairs in (("delta",3,[[44.01,39.24],[35.72,30.95],[49.07,44.30],[35.92,31.16],[31.94,27.17],[43.90,39.13]]),
                         ("theta",4,[[30.95,24.93],[26.05,20.03],[41.64,35.62],[25.23,19.20],[22.14,16.12],[33.02,27.00]])):
        d=[round(a-b,2) for a,b in pairs];vv=10*log10(k)
        assert max(d)-min(d)<=.01000000001
        scale_controls[band]={"printed_total_minus_mean_differences":d,"additive_example":vv,
             "maximum_absolute_departure_from_example":max(abs(v-vv) for v in d),"k_example":k}
    return {"gu2025_roc":eq,"gu2025_table2_z":ztbl,
            "gu2025_table3_rank_correlation_t_approximation":corr,
            "gu2025_alpha_delay_minimum_n_for_b_marker_at_r_rounding_outer_bound":nmin,
            "sun2026_score_checks":new,
            "sun2026_size":{
                "prose_two_groups_total":48,"prose_inflated_total":54,"formula_n_as_printed":n,
                "independent_equal_arm_target_n_per_arm":ceil(n),"independent_equal_arm_total":2*ceil(n),
                "equal_arm_ceiling_then_divide_0.9_total":2*ceil(ceil(n)/.9),
                "normal_approximate_power_for_published_40_23_given_designed_effect":power},
            "sun2026_benign_scaling_control":scale_controls}

if __name__=="__main__":
    print(json.dumps(verify(),ensure_ascii=False,sort_keys=True,indent=2))
