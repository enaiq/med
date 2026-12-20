#!/usr/bin/env python3
"""Replay of publicly printed aggregate tables and conditional bounds. Standard library only."""
import json
from fractions import Fraction as F
from math import ceil, erfc, exp, floor, log, sqrt
from statistics import NormalDist

ZHAO_T1 = json.loads(r"""[["sex",[3826,3508],[2669,2464],[1157,1044],[0.201,0.654]],["age",[4916,2094,324],[3459,1449,225],[1457,645,99],[0.996,0.608]],["education",[1628,3419,1403,747,137],[1140,2392,1002,507,92],[488,1027,401,240,45],[3.486,0.48]],["marital",[1393,5940],[958,4175],[436,1765],[1.313,0.252]],["residence",[1882,5452],[1307,3826],[575,1626],[0.354,0.552]],["smoke",[5393,1941],[3783,1350],[1610,591],[0.24,0.624]],["alcohol",[4726,2608],[3339,1794],[1387,814],[2.778,0.096]],["exercise",[723,6611],[502,4631],[221,1980],[0.118,0.731]],["social",[3826,3508],[2684,2449],[1142,1059],[0.101,0.751]],["SRH",[511,1460,3766,825,772],[358,1039,2633,563,540],[153,421,1133,262,232],[2.17,0.705]],["chronic",[4382,2952],[3073,2060],[1309,892],[0.01,0.752]],["ADL",[602,6732],[427,4706],[175,2026],[0.277,0.599]],["depression",[4429,2905],[3077,2056],[1352,849],[0.413,0.235]]]""")
# Table 3 columns: name, beta, SE, Wald chi2, P, OR, CI low, CI high.
ZHAO_T3 = json.loads(r"""[["sex",-0.176,0.102,2.979,".084",0.839,0.687,1.024],["age70-79",0.214,0.099,4.627,".031",1.238,1.019,1.504],["age80plus",0.803,0.187,18.345,"<.001",2.231,1.546,3.222],["primary",-1.564,0.098,254.733,"<.001",0.209,0.173,0.254],["middle",-2.837,0.219,167.592,"<.001",0.059,0.038,0.09],["high",-3.142,0.369,72.701,"<.001",0.043,0.021,0.089],["college",-3.268,1.018,10.301,".001",0.038,0.005,0.28],["marital",-0.369,0.106,12.104,".001",0.691,0.562,0.851],["rural",0.763,0.144,28.091,"<.001",2.144,1.617,2.842],["exercise",-0.239,0.132,3.25,".071",0.788,0.607,1.021],["social",-0.293,0.091,10.345,".001",0.746,0.624,0.892],["ADL",0.425,0.136,9.717,".002",1.529,1.171,1.997],["depression",0.457,0.092,24.786,"<.001",1.58,1.319,1.891],["intercept",-1.637,0.322,25.917,"<.001",0.195,null,null]]""")
# Table 3 columns (10,000ths): name, Accuracy, AUC, Sen, Spe, Brier, PPV, NPV.
WANG_T3 = json.loads(r"""[["LR",7429,8248,7549,7417,1775,2198,9691],["SVM",7303,8267,7699,7265,692,2134,9704],["RF",6589,8057,8256,6428,1894,1822,9745],["LGBM",7062,8238,8000,6972,1819,2030,9731],["XGB",7283,8234,7669,7246,1955,2116,9699],["MLP",7540,8256,7368,7556,1681,2252,9675],["Fusion",7236,8269,7684,7192,1804,2087,9699]]""")
Z = NormalDist().inv_cdf(.975)


def df(x):
    return round(float(x), 11)


def chisq_survival_even_or_one(x, dfree):
    if dfree == 1:
        return erfc(sqrt(x/2))
    assert dfree % 2 == 0
    terms = [1.]
    for i in range(1, dfree//2):
        terms.append(terms[-1]*(x/2)/i)
    return exp(-x/2)*sum(terms)


def zhao_table1():
    out = {}
    for k, both, train, test, supplied in ZHAO_T1:
        n1, n2 = sum(train), sum(test)
        assert n1 == 5133 and n2 == 2201
        chi = F(0)
        for a, b in zip(train, test):
            for x, n in ((a,n1),(b,n2)):
                e = F(n*(a+b),n1+n2)
                chi += (x-e)**2/e
        freedom = len(train)-1
        p = chisq_survival_even_or_one(float(chi),freedom)
        diff = [a+b-c for a,b,c in zip(train,test,both)]
        out[k] = {"total": both, "train": train, "test": test, "split_sum_minus_total": diff,
                  "pearson_from_counts": df(chi), "pearson_P_from_counts": df(p),
                  "P_from_printed_chi2": df(chisq_survival_even_or_one(supplied[0],freedom)),
                  "printed": dict(zip(("chi2","P"),supplied)),
                  "chi2_reproduces": round(float(chi),3)==supplied[0],
                  "P_reproduces": round(p,3)==supplied[1]}
    assert all(v["P_reproduces"] for v in out.values())
    assert sorted(k for k,v in out.items() if not v["chi2_reproduces"])==["chronic","depression"]
    return out


def close(v, places=3):
    """Closed outer envelope for rounding a displayed value."""
    half = 0.5*10**(-places)
    return v-half, v+half


def clip(points,a,b,c):
    """Intersect a convex polygon with a*x+b*y<=c."""
    if not points:
        return []
    out = []
    for p,q in zip(points,points[1:]+points[:1]):
        dp = a*p[0]+b*p[1]-c
        dq = a*q[0]+b*q[1]-c
        if dp <= 0:
            out.append(p)
        if (dp > 0) != (dq > 0):
            t = dp/(dp-dq)
            out.append((p[0]+t*(q[0]-p[0]),p[1]+t*(q[1]-p[1])))
    return out


def wald_region(row, override_low=None):
    _, b,se,w,p,r,lower,upper = row
    b0,b1 = close(b)
    s0,s1 = close(se)
    point_poly = [(b0,s0),(b1,s0),(b1,s1),(b0,s1)]
    def range_cut(poly, coeff, obs, transform=lambda x:x):
        lo,hi = [transform(out) for out in close(obs)]
        a,y = coeff
        return clip(clip(poly,a,y,hi),-a,-y,-lo)
    point_poly = range_cut(point_poly,(1,0),r,log)
    sign = 1 if b > 0 else -1
    wl,wu = [sqrt(v) for v in close(w)]
    if p.startswith("<"):
        pl,pu = 0.,float(p[1:])
    else:
        pl,pu = close(float(p))
    # The capped lower bound on printed P implies a two-sided z upper bound.
    # inv_cdf(1-p/2) is sufficiently accurate at the precision relevant to bounds here.
    wl = max(wl,NormalDist().inv_cdf(1-pu/2))
    if pl > 0:
        wu = min(wu,NormalDist().inv_cdf(1-pl/2))
    point_poly = clip(clip(point_poly,-sign,wl,0),sign,-wu,0)
    if upper is not None:
        point_poly = range_cut(point_poly,(1,Z),upper,log)
    if lower is not None:
        point_poly = range_cut(point_poly,(1,-Z),lower if override_low is None else override_low,log)
    return point_poly


def zhao_logit():
    rows = {}
    for name,b,s,x,p,r,low,high in ZHAO_T3:
        row = [name,b,s,x,p,r,low,high]
        poly = wald_region(row)
        rows[name] = {"printed":row[1:], "jointly_Wald_compatible":bool(poly),
                      "P_using_printed_Wald_chi2":df(chisq_survival_even_or_one(x,1)),
                      "SE_from_printed_beta_pivot":df(abs(b)/sqrt(x))}
    age = next(a for a in ZHAO_T3 if a[0]=="age70-79")
    b,se = age[1:3]
    bel,beh = close(b)
    sel,seh = close(se)
    alt = wald_region(age,1.109)
    assert not alt and rows["age70-79"]["jointly_Wald_compatible"]
    return {"table3_ordinary_joint_rounding": rows,
            "age70-79_CI_low_printed": {"table3":1.019,"CN_abstract":1.109,"EN_abstract":1.109},
            "age70-79_low_endpoint_outer_range_beta_SE_only": [df(exp(bel-Z*seh)),df(exp(beh-Z*sel))],
            "age70-79_ordinary_lower_CI_from_centers":df(exp(b-Z*se)),
            "age70-79_jointly_compatible_with_abstract_low": bool(alt),
            "marital_numeric_only_OR_1_vs_0":df(exp(-.369)),
            "marital_numeric_only_OR_0_vs_1":df(exp(.369)),
            "english_reused_triplet_with_roles":{"printed":[1.580,1.319,1.891],
                        "roles":["ADL_with_impairment","no_depression_reference","with_depression"]},
            "hosmer_lemeshow_df8_controls":[df(chisq_survival_even_or_one(x,8)) for x in (5.022,3.963)]}


def half_up(k,n,rate):
    return n*(rate*2-1) <= k*20000 < n*(rate*2+1)


def rate_integer_interval(n,rate):
    lo = ((rate*2-1)*n+19999)//20000
    hi = ((rate*2+1)*n-1)//20000
    return range(lo,hi+1)


def prevalence_interval(sens,spec,ppv):
    def f(s,z,q):
        return q*(1-z)/(s*(1-q)+q*(1-z))
    r = {v:(F(2*v-1,20000),F(2*v+1,20000)) for v in (sens,spec,ppv)}
    s,z,q = r[sens],r[spec],r[ppv]
    return f(s[1],z[1],q[0]), f(s[0],z[0],q[1])


def binarity_solutions(row,n,pi):
    """Enumerate integer TP/TN with exact four-place round half up."""
    _,acc,_auc,se,sp,_br,ppv,npv=row
    out=[]
    for pos in range(max(1,ceil(pi[0]*n)),min(n-1,floor(pi[1]*n))+1):
        neg=n-pos
        for tp in rate_integer_interval(pos,se):
            for tn in rate_integer_interval(neg,sp):
                fp,fn=neg-tn,pos-tp
                if half_up(tp+tn,n,acc) and half_up(tp,tp+fp,ppv) and half_up(tn,tn+fn,npv):
                    out.append({"pos":pos,"neg":neg,"TP":tp,"FN":fn,"FP":fp,"TN":tn})
    return out


def wang_table3():
    pis=[prevalence_interval(row[3],row[4],row[6]) for row in WANG_T3]
    def at(n):
        return {r[0]:binarity_solutions(r,n,pi) for r,pi in zip(WANG_T3,pis)}
    nominal=at(7640)
    alternate=at(7564)
    assert all(not q for q in nominal.values())
    assert all(len(q)==1 and q[0]["pos"]==665 for q in alternate.values())
    both=[]
    for n in range(2,22921):
        q=binarity_solutions(WANG_T3[0],n,pis[0])
        if not q:
            continue
        pos={v["pos"] for v in q}
        for r,pi in zip(WANG_T3[1:],pis[1:]):
            pos.intersection_update(v["pos"] for v in binarity_solutions(r,n,pi))
            if not pos:
                break
        if pos:
            both.append({"n":n,"positive_counts":sorted(pos)})
    assert [x["n"] for x in both]==[7564,15128,22692,22693]
    return {"study_design_per_wave_rows":[6278,5830,6248,4564],"study_design_combined_rows":22920,
            "study_design_persons":12280,"rows_in_excess_of_persons":10640,
            "Table1_person_classes":[1199,11081],
            "published_order":["accuracy","AUC","sensitivity","specificity","Brier","PPV","NPV"],
            "published_ten_thousandths":WANG_T3,"exact_1_3_test_n":7640,
            "exact_1_3_matches":nominal,"ceil_33_percent_test_n":ceil(F(33,100)*22920),
            "ceil_33_percent_matches":alternate,"common_solutions_within_whole_pool":both}


def wang_precision_bound():
    n=22920
    log_width_outer=log(.905/.885)
    se_max=log_width_outer/(2*Z)
    spans = {}
    for span in (1,4):
        se_min = 4/(span*sqrt(n))
        spans[str(span)]= {"minimum_SE":df(se_min),"minimum_log_CI_width":df(2*Z*se_min),
                           "minimum_n_for_printed_span":ceil((4/(span*se_max))**2)}
        assert se_min > se_max
    return {"Wang_printed_TV_radio_OR":[.90,.89,.90],"Wald_SE_at_most":df(se_max),
            "printed_log_width_at_most":df(log_width_outer),"predictor_range_sensitivity":spans,
            "input_printed_methods_binary_rarely_never_vs_other":[0,1],
            "control_log_CI_half_width_over_Z":{"gardening":df(log(.89/.63)/(2*Z)),
                                                       "reading":df(log(.97/.67)/(2*Z)),
                                                       "Mahjong":df(log(.90/.53)/(2*Z))}}


def wang_brier(svm):
    n=svm["pos"]+svm["neg"]
    p,neg,tp,fn,fp,tn = [svm[x] for x in ("pos","neg","TP","FN","FP","TN")]
    bad = (1-F(16535,20000))*p*neg-fn*fp  # upper rounding edge for AUC .8267
    assert bad > 0
    base = F(fp+fn,4)/n
    bmin = base + bad/(4*max(tp,fn,fp,tn)*n)
    assert bmin > F(1385,20000)  # upper rounding edge for Brier .0692
    return {"threshold":0.5,"AUC":.8267,"Brier":.0692,
            "upper_rounding_AUC":0.82675,"upper_rounding_Brier":.06925,
            "error_only_lower_bound":df(base),
            "within_side_pair_discordance_lower_bound":df(bad),
            "joint_rounding_Brier_lower_bound":df(bmin)}


w=wang_table3()
result={"zhao_table1":zhao_table1(),"zhao_table3":zhao_logit(),"wang_Table3":w,
        "wang_TV_radio_precision":wang_precision_bound(),
        "wang_SVM_joint_bound":wang_brier(w["ceil_33_percent_matches"]["SVM"][0])}
print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2))
