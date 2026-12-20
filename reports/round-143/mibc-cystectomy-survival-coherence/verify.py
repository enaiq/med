#!/usr/bin/env python3
"""Offline audit of published aggregate tables. Python 3 standard library."""
import itertools as it
import json
from fractions import Fraction as F
from math import ceil, erfc, exp, expm1, floor, log, log1p, sqrt
from statistics import NormalDist

Z = NormalDist().inv_cdf(.975)
CHI_95 = Z ** 2
TENG_BASELINE = {
    # Model/validation counts and displayed statistic, P. All first columns
    # in the native HTML are categorized summaries, not subject rows.
    "sex": ([49, 153], [21, 79], .399, .528, "chi2"),
    "smoking": ([82, 120], [47, 53], 1.122, .290, "chi2"),
    "asa": ([42, 122, 38], [19, 65, 16], .631, .729, "Z"),
    "size": ([145, 57], [70, 30], .104, .748, "chi2"),
    "tumor_number": ([187, 15], [88, 12], 1.719, .190, "chi2"),
    "cT": ([105, 79, 18], [53, 37, 10], .176, .916, "Z"),
    "nodes": ([142, 60], [66, 34], .576, .448, "chi2"),
    "neoadjuvant": ([140, 62], [70, 30], .015, .902, "chi2"),
    "lvi": ([171, 31], [87, 13], .296, .586, "chi2"),
}
# HR, 95% CI endpoints, P in Teng Table 3. Reference categories excluded.
TENG_COX = {
    "univariate": {
        "age": (1.019, .999, 1.040, ".069"),
        "male": (1.065, .706, 1.607, ".764"),
        "smoking": (.881, .626, 1.240, ".468"),
        "bmi": (1.005, .957, 1.055, ".851"),
        "asa_II": (.866, .532, 1.408, ".561"),
        "asa_III": (.825, .498, 1.368, ".456"),
        "size_gt5": (.894, .606, 1.321, ".574"),
        "multiple": (.781, .397, 1.537, ".474"),
        "cT3": (2.026, 1.394, 2.945, "<.001"),
        "cT4": (4.749, 2.871, 7.855, "<.001"),
        "nodes": (3.371, 2.389, 4.757, "<.001"),
        "neoadjuvant": (.610, .404, .921, ".019"),
        "lvi": (1.438, 1.020, 2.029, ".038"),
        "smi": (.947, .925, .970, "<.001"),
        "nlr": (1.152, 1.081, 1.277, "<.001"),
        "plr": (1.002, 1.000, 1.004, ".048"),
        "pni": (.928, .906, .951, "<.001"),
        "conut": (1.231, 1.158, 1.308, "<.001"),
    },
    "multivariate": {
        "cT3": (2.175, 1.467, 3.224, "<.001"),
        "cT4": (3.433, 2.020, 5.834, "<.001"),
        "nodes": (2.581, 1.794, 3.712, "<.001"),
        "neoadjuvant": (1.022, .660, 1.585, ".921"),
        "lvi": (1.715, 1.184, 2.484, ".042"),
        "smi": (.960, .937, .983, ".001"),
        "nlr": (.983, .952, 1.015, ".284"),
        "plr": (.998, .996, 1.001, ".128"),
        "pni": (1.012, .965, 1.062, ".612"),
        "conut": (1.175, 1.099, 1.256, "<.001"),
    },
}
# Exact displayed decimals, including number of reported decimal places.
WANG_ROC = {
    "1y": (".811", ".836", ".641", ".477"),
    "3y": (".814", ".735", ".744", ".479"),
    "5y": (".787", ".91", ".883", ".474"),
}
WANG_QUANT = {
    "pni": ("48.45", "43.59", "51.74", "49.25", "32.30", "66.10", "47.15", "16.37", "61.40"),
    "nlr": ("2.47", "1.79", "3.57", "2.35", "0.76", "15.20", "2.64", "0.90", "21.22"),
}
TENG_PNI = ("43.1", "45.8", "484")
TENG_PNI_DEVELOPMENT = ("45.5", "43.8", "48.3")

def rnd(x, n=10):
    return round(x, n)

def decimals(s):
    e = F(1, 2 * 10 ** len(s.partition(".")[2]))
    return (F(s) - e, F(s) + e)

def wald(ht):
    h, lo, hi, p = ht
    eps = .0005
    a, b = log(h - eps), log(h + eps)
    c, d = log(lo - eps), log(lo + eps)
    e, f = log(hi - eps), log(hi + eps)
    # x=log(HR), y=Z*SE. Intersect the six closed strips' sides.
    side = [(1,0,b),(-1,0,-a),(1,-1,d),(-1,1,-c),(1,1,f),(-1,-1,-e),(0,-1,0)]
    corners = []
    for (j,k,l),(m,n,o) in it.combinations(side,2):
        det = j*n-k*m
        if not det:
            continue
        x, y = (l*n-k*o)/det,(j*o-l*m)/det
        if y > 0 and all(H*x + K*y <= J + 2e-13 for H,K,J in side):
            corners.append((x,y))
    se = log(hi/lo)/(2*Z)
    answer = {
        "printed": list(ht),
        "geometric_center": rnd(sqrt(lo*hi)),
        "rounded_center_range": [rnd(sqrt((lo + t)*(hi + t))) for t in (-eps,eps)],
        "marginal_se_from_endpoints": rnd(se),
        "two_sided_p_using_printed_centers": rnd(erfc(abs(log(h))/se/sqrt(2))),
        "same_symmetric_log_ci_possible": bool(corners),
    }
    if not corners:
        answer.update(joint_p_interval=None, all_printed_fields_can_match_wald=False)
        return answer
    zs = [abs(x)*Z/y for x,y in corners]
    if min(x for x,y in corners) < 0 < max(x for x,y in corners):
        zs.append(0.)
    lo_p, hi_p = erfc(max(zs)/sqrt(2)), erfc(min(zs)/sqrt(2))
    p_lo,p_hi = (0., float(p[1:])) if p.startswith("<") else tuple(map(float, decimals(p)))
    answer.update(joint_p_interval=[rnd(lo_p),rnd(hi_p)],
                  all_printed_fields_can_match_wald=max(p_lo,lo_p) <= min(p_hi,hi_p)+1e-14)
    return answer

def pearson(a,b):
    n,m = sum(a),sum(b)
    x = sum(F((x*m-y*n)**2, n*m*(x+y)) for x,y in zip(a,b))
    df = len(a)-1
    p = erfc(sqrt(float(x)/2)) if df==1 else exp(-float(x)/2)
    return float(x),p,df

def info(d,k):
    return k*(1-k/d)

def lr_bound(d,k,delta):
    # 2 times the Jensen upper bound on the ordinary Cox partial LR drop.
    return 2*(d*log1p(k/d*expm1(delta))-k*delta)

def cox_binary_table_bound(ht, n_train, n_one_train, n_pool, n_one_pool):
    h, low, high, p = ht
    eps = .0005
    lo_delta = log((low-eps)/(h+eps))
    hi_delta = log((high+eps)/(h-eps))
    se_hi = log((high+eps)/(low-eps))/(2*Z)
    required = 1/se_hi**2
    configurations = [(d,k) for d in range(1,n_train+1)
                      for k in range(max(0,d-(n_train-n_one_train)), min(d,n_one_train)+1)]
    caps = [max((lr_bound(d,k,t), d, k) for d,k in configurations)
            for t in (lo_delta,hi_delta)]
    return {
        "n_train": n_train, "exposed_train_max": n_one_train,
        "info_cap_training": rnd(info(n_train,n_one_train)),
        "min_wald_se_training": rnd(1/sqrt(info(n_train,n_one_train))),
        "max_wald_se_from_rounded_ci": rnd(se_hi),
        "min_wald_effective_information": rnd(required),
        "min_exposed_events_if_d_up_to_train_n": next(k for k in range(n_train//2+1)
                                                     if info(n_train,k) >= required),
        "full_cohort_n": n_pool, "full_cohort_exposed": n_one_pool,
        "information_cap_if_all_full_cohort_deaths": rnd(info(n_pool,n_one_pool)),
        "necessary_min_full_cohort_events": next(d for d in range(n_one_pool,n_pool+1)
                                                if info(d,n_one_pool) >= required),
        "lr_chi2_95_percent": rnd(CHI_95),
        "log_ratio_extrema": [rnd(lo_delta),rnd(hi_delta)],
        "lr_max_by_lower_then_upper_ci_endpoint": [rnd(t[0]) for t in caps],
        "lr_cap_optimizers_by_d_and_k": [list(t[1:]) for t in caps],
    }

def roc(line):
    a,se,sp,j = line
    ab,sb,pb,jb = [decimals(s) for s in line]
    j_bounds = (sb[0]+pb[0]-1,sb[1]+pb[1]-1)
    min_area = sb[0]*pb[0]
    answer = {
        "printed": list(line),
        "youden_from_printed_point": float(F(se)+F(sp)-1),
        "youden_bounds_from_rounded_rates": [float(x) for x in j_bounds],
        "youden_reported_range": [float(x) for x in jb],
        "youden_compatible": max(j_bounds[0],jb[0])<=min(j_bounds[1],jb[1]),
        "min_auc_from_rounded_rates": float(min_area),
        "max_auc_from_print_rounding": float(ab[1]),
        "auc_bound_passes": min_area <= ab[1],
        "same_weight_average_auc_worst_case_lower": float(j_bounds[0]),
        "same_weight_average_min_at_or_above_upper_rounding_edge": j_bounds[0] >= ab[1],
    }
    if not answer["youden_compatible"]:
        answer["se_if_preserving_sp_and_youden_centers"] = float(1+F(j)-F(sp))
        answer["sp_if_preserving_se_and_youden_centers"] = float(1+F(j)-F(se))
    return answer

def quantile_bounds(data):
    total_med,total_q1,total_q3,sm,sq1,sq3,dm,dq1,dq3 = data
    n = (171,91)
    s = sum(n)
    em1 = [ceil(F(x,4)) for x in n]+[ceil(F(s,4))]
    em3 = [ceil(F(3*x,4)) for x in n]+[ceil(F(3*s,4))]
    assert sum(em1[:2]) >= em1[2]
    assert sum(x-1 for x in em3[:2]) < em3[2]
    rank1 = [1+F(x-1,4) for x in (*n,s)]  # 43.5,23.5,66.25
    rank3 = [1+F(3*(x-1),4) for x in (*n,s)]  # 128.5,68.5,196.75
    medals = [ceil(F(x,2)) for x in n]  # odd groups
    # Pooled order #66 is below the max of group Q1's: >=43+23.
    # Order #67 is below both mixed upper bounds: 43+46 and 86+23.
    # Both mixed bounds hold even if the groups' quantiles are interpolated.
    m66 = max(decimals(sq1)[1],decimals(dq1)[1])
    assert sum(floor(x) for x in rank1[:2]) == floor(rank1[2])
    assert min(floor(rank1[0])+medals[1],medals[0]+floor(rank1[1])) >= ceil(rank1[2])
    m67 = min(max(decimals(sq1)[1],decimals(dm)[1]),
              max(decimals(sm)[1],decimals(dq1)[1]))
    # At most 128+68 values below the min group Q3: order #197 >= that min.
    # Order #196 is >= the min group median; at most 85+45 values below it.
    assert sum(floor(x) for x in rank3[:2]) < ceil(rank3[2])
    assert sum(x-1 for x in medals) < floor(rank3[2])
    m196 = min(decimals(sm)[0],decimals(dm)[0])
    m197 = min(decimals(sq3)[0],decimals(dq3)[0])
    a,b = rank1[2]%1,rank3[2]%1
    q1_upper = (1-a)*m66+a*m67
    q3_lower = (1-b)*m196+b*m197
    return {
        "printed": list(data),
        "type1_q1_upper_from_groups": float(m66), "type1_q3_lower_from_groups": float(m197),
        "type7_q1_ranks": [float(x) for x in rank1],
        "type7_q3_ranks": [float(x) for x in rank3],
        "type7_q1_upper_from_groups": float(q1_upper), "type7_q3_lower_from_groups": float(q3_lower),
        "type7_order_66_upper": float(m66), "type7_order_67_upper": float(m67),
        "type7_order_196_lower": float(m196), "type7_order_197_lower": float(m197),
        "pooled_printed_q1_lower": float(decimals(total_q1)[0]),
        "pooled_printed_q3_upper": float(decimals(total_q3)[1]),
        "type7_compatible_as_same_measures": q1_upper >= decimals(total_q1)[0] and q3_lower <= decimals(total_q3)[1],
    }

out = {"teng": {}, "wang": {}}
for k,row in TENG_BASELINE.items():
    stat,p,df = pearson(row[0],row[1])
    out["teng"].setdefault("table2_category_controls",{})[k] = {
        "counts": [row[0],row[1]], "print_stat_kind": row[4],
        "printed": [row[2],row[3]], "pearson_x2": rnd(stat), "pearson_p": rnd(p),
        "matched_at_printed_precision": round(stat,3)==row[2] and round(p,3)==row[3],
        "gaussian_two_sided_p_from_printed_stat": rnd(erfc(row[2]/sqrt(2))) if row[4]=="Z" else None,
        "df": df,
    }
out["teng"]["table2_pni"] = {
    "validation_print": list(TENG_PNI), "development_print": list(TENG_PNI_DEVELOPMENT),
    "validation_median_upper": float(decimals(TENG_PNI[0])[1]),
    "validation_q1_lower": float(decimals(TENG_PNI[1])[0]),
    "minimum_gap_q1_minus_median": float(decimals(TENG_PNI[1])[0]-decimals(TENG_PNI[0])[1]),
}
for k,rows in TENG_COX.items():
    out["teng"].setdefault("table3_wald",{})[k] = {key:wald(h) for key,h in rows.items()}
    out["teng"].setdefault("table3_lvi_bound",{})[k] = cox_binary_table_bound(rows["lvi"],202,31,302,44)
for key,values in WANG_ROC.items():
    out["wang"].setdefault("table3_roc",{})[key] = roc(values)
for key,values in WANG_QUANT.items():
    out["wang"].setdefault("table1_quantiles",{})[key] = quantile_bounds(values)
# An arithmetic control in Wang has 33 observed LVI-positive deaths out of 91.
# The allowed rounded width overlaps the ordinary Cox information cap.
out["wang"]["lvi_information_control"] = {"deaths_total":91, "deaths_lvi":33,
    "max_information":rnd(info(91,33)),
    "univariate_min_required_with_two_decimal_rounding":rnd(1/(log(2.635/1.115)/(2*Z))**2),
    "multivariate_min_required_with_two_decimal_rounding":rnd(1/(log(2.675/1.115)/(2*Z))**2)}
out["teng"]["table3_wald_summary"] = {
    k: {"rows":len(v), "all_fields_compatible":sum(x["all_printed_fields_can_match_wald"] for x in v.values())}
    for k,v in out["teng"]["table3_wald"].items()
}

assert all(r["matched_at_printed_precision"] for r in out["teng"]["table2_category_controls"].values())
assert all(r["min_wald_effective_information"] > r["info_cap_training"]
           and r["lr_max_by_lower_then_upper_ci_endpoint"][0] < CHI_95
           for r in out["teng"]["table3_lvi_bound"].values())
assert not out["teng"]["table3_wald"]["multivariate"]["lvi"]["all_printed_fields_can_match_wald"]
assert all(out["wang"]["table3_roc"][t]["youden_compatible"] for t in ("1y","3y"))
assert not any(out["wang"]["table3_roc"]["5y"][k] for k in ("youden_compatible","auc_bound_passes"))
assert not any(r["type7_compatible_as_same_measures"] for r in out["wang"]["table1_quantiles"].values())
print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))
