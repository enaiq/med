#!/usr/bin/env python3
"""R112: reproduce the published-aggregate checks, using Python 3 stdlib only."""
import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from math import ceil, comb, erfc, exp, floor, lgamma, log, log1p, sqrt
from pathlib import Path


def accept_count(n, digits, places, scale=1):
    value = Q(str(digits))
    h = Q(1, 2 * 10**places)
    return [k for k in range(n+1) if value-h <= Q(k*scale,n) <= value+h]


def neighbors(n,digits,scale=1):
    k = floor(Q(str(digits))*n/scale)
    return [[i,round(i*scale/n,9)] for i in (k,k+1) if 0<=i<=n]


def betacf(a,b,x):
    # Modified Lentz continued fraction for regularized incomplete beta.
    def nz(v):
        return v if abs(v) > 1e-280 else (1e-280 if v >= 0 else -1e-280)
    d = 1/nz(1-(a+b)*x/(a+1))
    c, h = 1, d
    for m in range(1, 2001):
        coeffs = (m*(b-m)*x/((a+2*m-1)*(a+2*m)),
                  -(a+m)*(a+b+m)*x/((a+2*m)*(a+2*m+1)))
        for u in coeffs:
            d = 1/nz(1+u*d)
            c = nz(1+u/c)
            change = d*c
            h *= change
        if abs(change-1) < 5e-15:
            return h
    raise ArithmeticError("incomplete beta did not converge")


def beta(x,a,b):
    if x in (0,1):
        return float(x)
    z = exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x < (a+1)/(a+b+2):
        return z*betacf(a,b,x)/a
    return 1-z*betacf(b,a,1-x)/b


def significant(value):
    return float(format(value,".12g"))


def t_prob(t,df):
    return beta(df/(df+t*t),df/2,0.5)


def tests(row,precision):
    (n,a,s),(m,b,r)=row["summary"]
    D=abs(a-b)
    tol=0.5*10**(-precision)
    def exact(s,r,mode):
        if mode=="pooled":
            return sqrt((((n-1)*s*s+(m-1)*r*r)/(n+m-2))*(1/n+1/m)),n+m-2
        u,v=s*s/n,r*r/m
        return sqrt(u+v),(u+v)**2/(u*u/(n-1)+v*v/(m-1))
    out={}
    for mode in ("pooled","welch"):
        se,df=exact(s,r,mode)
        lower=max(0,D-2*tol)/exact(s+tol,r+tol,mode)[0]
        upper=(D+2*tol)/exact(s-tol,r-tol,mode)[0]
        out[mode]={"abs_t":round(D/se,9),"df":round(df,9),"two_sided_p":significant(t_prob(D/se,df)),
                   "rounding_envelope_abs_t":[round(lower,9),round(upper,9)]}
    return out


def anova(groups):
    n=sum(int(g[0]) for g in groups)
    v=sum(k*m for k,m,s in groups)/n
    a,b=len(groups)-1,n-len(groups)
    f=(sum(k*(m-v)**2 for k,m,s in groups)/a)/(sum((k-1)*s*s for k,m,s in groups)/b)
    return {"f":round(f,9),"df":[a,b],"upper_p":significant(beta(b/(b+a*f),b/2,a/2))}


def restrict_top(n,mu,sd,cut,places):
    h=Q(1,2*10**places)
    m=Q(str(mu))+h
    s=Q(str(sd))+h
    # Population variance is the more permissive interpretation; sample SD multiplies v by (n-1)/n.
    out={}
    for kind,v in (("sample_sd",s*s*Q(n-1,n)),("population_sd",s*s)):
        d=cut-m
        k=Q(n)*v/(v+d*d)
        out[kind]={"count_real_upper":round(float(k),9),"integer_upper":floor(k)}
    return out


def auc_checks(j):
    jp,jm=j["final"],j["nih"]
    p,n=jp["roc"]
    p2,n2=jm["roc"]
    k=j["facts"]["transferred_ct_mass"]
    assert (p+k,n-k)==(p2,n2)
    assert j["facts"]["transferred_all_flagged_at_published_operating_points"]
    res={}
    for marker in ("aqp1","plin2"):
        z,w=jp[marker],jm[marker]
        h=Q(1,2*10**jp["auc_digits"])
        new_h=Q(1,2*10**jm["auc_digits"])
        H=Q(ceil((Q(z["auc"])-h)*2*p*n),2)
        sp=min(accept_count(n,z["sp"],0,100))
        val=(H-p*k+k*sp)/(p2*n2)
        upper=Q(w["auc"])+new_h
        q={"final_auc_pair_mass_min":float(H), "removed_pair_mass_max":p*k,
           "formal_negative_count_min":sp,"new_pair_mass_min":k*sp,
           "only_relabel_auc_lower":round(float(val),10),
           "nih_auc_rounding_upper":float(upper),
           "separation_lower":round(float(val-upper),10),
           "nih_sensitivity_candidate_count":accept_count(p2,w["se"],0,100),
           "nih_sensitivity_neighbor_points":neighbors(p2,w["se"],100)}
        if marker=="plin2" and j["facts"]["nih_plin2_transferred_highest_ranked_three"]:
            q["strictly_highest_three_auc_lower"]=round(float((H-p*k+k*n2)/(p2*n2)),10)
        assert val>upper and not q["nih_sensitivity_candidate_count"]
        res[marker]=q
    res["joint_nih_single_threshold_92pct"]=accept_count(p2,jm["joint"]["se"],0,100)
    return res


def mo_checks(m,precision,prior):
    x={k:tests(v,precision) for k,v in m["tests"].items()}
    for k in ("age","erb"):
        for v in x[k].values():
            assert not (v["rounding_envelope_abs_t"][0] <= m["tests"][k]["printed_t"] <= v["rounding_envelope_abs_t"][1])
    (a,b),(c,d)=m["sex"]
    n=a+b+c+d
    den=(a+b)*(a+c)*(d+b)*(d+c)
    pear=n*(a*d-b*c)**2/den
    yates=n*max(0,abs(a*d-b*c)-n/2)**2/den
    D=comb(n,a+b)
    f=lambda x: comb(a+c,x)*comb(b+d,a+b-x)
    fisher=Q(sum(f(i) for i in range(max(0,a+b-(b+d)),min(a+b,a+c)+1) if f(i)<=f(a)),D)
    p,q=m["sample_size"]
    tp,=accept_count(p,m["positive_rate"],3)
    tn,=accept_count(q,m["negative_rate"],3)
    pp=tp+q-tn
    zz=p+q
    obs=Q(tp+tn,zz)
    expected=Q(pp*p+(zz-pp)*q,zz**2)
    k=(obs-expected)/(1-expected)
    now=[m["auc"],m["youden"],m["positive_rate"],m["negative_rate"],m["kappa"]]
    old=prior["liu_qiu_2017_ccrcc"]
    assert now==[old["auc"],old["youden"],old["se"],old["sp"],old["kappa"]]
    assert [v[1:] for v in m["tests"]["erb"]["summary"]]==old["means_sd"]
    assert m["sample_size"]==old["n"] and round(Q(old["cutoff"]),2)==Q(m["cutoff"])
    return {"independent_tests":x,
            "sex":{"pearson_x2":round(pear,9),"pearson_p":round(erfc(sqrt(pear/2)),9),
                   "yates_p":round(erfc(sqrt(yates/2)),9),"fisher_p":round(float(fisher),9)},
            "roc":{"tp_fn_tn_fp":[tp,p-tp,tn,q-tn],"youden":round(tp/p+tn/q-1,9),
                   "kappa":round(float(k),9),"kappa_exact":str(k)},
            "prior_print_exact_matches":{"summary_moments":4,"sample_size_cells":2,"roc_numbers_at_2018_precision":6,
                "cutoff_prior_rounded":format(float(round(Q(old["cutoff"]),2)),".2f"),
                "zhang_2019_minus_mo_2018_mean_sd_pg_ml":[[round(q-p,1) for p,q in zip(a,b)] for a,b in
                 zip(old["means_sd"],prior["zhang_2019"]["means_sd"])]}}


def liu_checks(m,precision):
    groups={k:v["summary"] for k,v in m["tests"].items()}
    eps=Q(1,2*10**precision)
    lohi={}
    ns={}
    for k,v in groups.items():
        ns[k]=sum(n for n,_,_ in v)
        mean=sum(n*Q(str(a)) for n,a,_ in v)/ns[k]
        lohi[k]=[mean-eps,mean,mean+eps]
    full=[k for k,v in ns.items() if v==m["roc_n_each"]]
    pairs=[[a,b] for a,b in combinations(full,2)
           if max(lohi[a][0],lohi[b][0])<=min(lohi[a][2],lohi[b][2])]
    tab1={}
    for k,r in m["tests"].items():
        if len(groups[k])==2:
            tab1[k]=tests(r,precision)
        else:
            tab1[k]=anova(groups[k])
        tab1[k]["printed_stat"]=r["printed_stat"]
        tab1[k]["printed_p"]=r["printed_p"]
    tab1["sex"]["two_sided_p_if_printed_t_used_df122"]=significant(t_prob(m["tests"]["sex"]["printed_stat"],122))
    p=m["roc_n_each"]
    se,sp=m["roc_se_pct"],m["roc_sp_pct"]
    tlo=Q(m["roc_threshold"])-Q(1,2*10**2)
    sex_bound=[restrict_top(n,a,s,tlo,precision) for n,a,s in groups["sex"]]
    bound={}
    for kind in sex_bound[0]:
        above=sum(v[kind]["integer_upper"] for v in sex_bound)
        bound[kind]={"max_false_negatives":above,"se_percent_lower":round(100*(p-above)/p,9)}
    assert len(full)==5 and len(pairs)==1
    assert not accept_count(p,se,1,100) and not accept_count(p,sp,1,100)
    rerr={}
    for typ in ("unadjusted","adjusted"):
        res=[]
        for h,l,u,pval in m["cox_"+typ]:
            r={"low":l,"high":u,"hr":h,"printed_p":pval,"ci_geometric_center":round(sqrt(l*u),9),
               "log_symmetric_compatible_at_two_decimals":max(h-.005,sqrt((l-.005)*(u-.005)))<=min(h+.005,sqrt((l+.005)*(u+.005)))}
            res.append(r)
        rerr[typ]=res
    return {"subgroup_implied_grand_mean_rounding_envelopes_and_n":
                {k:{"n":ns[k],"mean":[round(float(t),9) for t in v]} for k,v in lohi.items()},
            "overlapping_envelopes_among_equal_n_pairs":pairs,
            "disjoint_pairs_among_equal_n":comb(len(full),2)-len(pairs),
            "tests_from_printed_cells":tab1,
            "roc":{"se_integer_counts":accept_count(p,se,1,100),"sp_integer_counts":accept_count(p,sp,1,100),
             "se_neighbors":neighbors(p,se,100),"sp_neighbors":neighbors(p,sp,100),
             "cutoff_rounding_lower":float(tlo),"by_sex_cap_on_above_cutoff":sex_bound,
             "se_lower_from_table":bound},
            "cox_ci_centers":rerr}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",nargs="?",type=Path,default=Path(__file__).with_name("aggregate-inputs.json"))
    i=json.loads(parser.parse_args().input.read_text(encoding="utf-8"))
    out=dict(jama_screening=auc_checks(i["jama"]),
             mo_erbB3=mo_checks(i["mo"],i["precision"]["mo_summary_decimals"],i["prior_primary"]),
             liu_miR214=liu_checks(i["liu"],i["precision"]["liu_summary_decimals"]))
    print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False))


if __name__=="__main__":
    main()
