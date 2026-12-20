#!/usr/bin/env python3
"""R149 public aggregate only; exact grids, interval checks and staging bounds."""
import json
from fractions import Fraction as F
from functools import lru_cache
from math import erfc, exp, lgamma, log, log1p, pi, sqrt

# Jin et al., printed Table 2 (stage at baseline and distant metastasis outcome)
MARG = {
    "development":{"metastatic_outcome":102, "no_metastatic_outcome":947,
                   "T":[53,142,456,398], "N":[80,295,508,166], "stage":[74,459,487,29]},
    "external":{"metastatic_outcome":31, "no_metastatic_outcome":313,
                "T":[28,119,121,76], "N":[9,49,226,60], "stage":[27,194,120,3]},
}
# Jin et al., printed Table 5; displays in tenths of a percentage point.
ROWS = [
    ("development","RC",843,837,843,(758,908),(812,860)),
    ("development","R",853,851,853,(769,915),(827,873)),
    ("development","C",628,671,632,(526,721),(640,700)),
    ("external","RC",774,703,768,(589,904),(649,753)),
    ("external","R",710,626,702,(520,858),(570,680)),
    ("external","C",548,591,552,(360,727),(534,646)),
]


def shown(x, q):
    return F(2*q-1,2000) <= x < F(2*q+1,2000)


def tenths(x):
    q = 1000*x+F(1,2)
    return q.numerator//q.denominator


def numerators(n,q):
    return [k for k in range(n+1) if shown(F(k,n),q)]


@lru_cache(None)
def lcomb(n):
    return [lgamma(n+1)-lgamma(i+1)-lgamma(n-i+1) for i in range(n+1)]


def cdf_subset(n, k0, k1, p):
    if p == 0:
        return float(k0 == 0)
    if p == 1:
        return float(k1 == n)
    a,b=log(p),log1p(-p)
    c=lcomb(n)
    return sum(exp(c[i]+i*a+(n-i)*b) for i in range(k0,k1+1))


def solve_eq(f, ascending):
    lo,hi=0.0,1.0
    for _ in range(48):
        mid=(lo+hi)/2
        if (f(mid)<.025)==ascending:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2


def cp(k,n):
    return [0.0 if k==0 else solve_eq(lambda p:cdf_subset(n,k,n,p),True),
            1.0 if k==n else solve_eq(lambda p:cdf_subset(n,0,k,p),False)]


def ci_match(ci, printed):
    return all((2*v-1)/2000 <= x < (2*v+1)/2000 for x,v in zip(ci,printed))


def possible_type7_1000(n, printed, upper):
    # p=.025 or .975, B=1000 valid ordered bootstrap results, same n every time.
    # Quantile is (a+39*b)/(40*n) or (39*a+b)/(40*n), for integers a<=b.
    u,v=(39,1) if upper else (1,39)
    first = (40*n*(2*printed-1)+1999)//2000
    last = (40*n*(2*printed+1)-1)//2000
    for i in range(n+1):
        lo=max(i, (first-u*i+v-1)//v)
        hi=min(n, (last-u*i)//v)
        if lo<=hi:
            return True
    return False


def fit_fraction(n, q, ci):
    k=numerators(n,q)
    mode="point_grid"
    if not k:
        # Exhaust every integer k at this denominator when the point alone fails.
        k=[i for i in range(n+1) if ci_match(cp(i,n),ci)]
        mode="unique_integer_from_both_exact_interval_endpoints"
    # If an individual point supports two fractions, the printed CP bounds
    # identify the integer used here, but code reports all point candidates.
    assert len(k)==1
    k=k[0]
    ints=cp(k,n)
    return k,dict(k=k,n=n,selection=mode,ordinary_point_candidates=numerators(n,q),
                  point_ordinary_tenths=tenths(F(k,n)),cp95_pct=[round(x*100,8) for x in ints],
                  cp_display_match=ci_match(ints,ci),type7_B1000_possible=[
                   possible_type7_1000(n,ci[0],False),possible_type7_1000(n,ci[1],True)])


def audit_rows():
    out=[]
    for cohort,key,se,sp,acc,ics,icp in ROWS:
        n=MARG[cohort]["metastatic_outcome"]
        m=MARG[cohort]["no_metastatic_outcome"]
        a,da=fit_fraction(n,se,ics)
        b,db=fit_fraction(m,sp,icp)
        std=F(a+b,n+m)
        inv=(F(a,n)*m+F(b,m)*n)/(n+m)
        inv_pr=(F(se,1000)*m+F(sp,1000)*n)/(n+m)
        bal=(F(a,n)+F(b,m))/2
        out.append(dict(split=cohort,model=key,sensitivity=da,specificity=db,
                    printed_accuracy_tenths=acc,actual_whole_correct=int(a+b),
                    proper_accuracy_pct=round(float(std)*100,8),
                    proper_accuracy_tenths=tenths(std),
                    reversed_support_exact_rate_pct=round(float(inv)*100,8),
                    reversed_support_exact_rate_tenths=tenths(inv),
                    reversed_support_printed_rate_pct=round(float(inv_pr)*100,8),
                    reversed_support_printed_rate_tenths=tenths(inv_pr),
                    proper_balanced_accuracy_pct=round(float(bal)*100,8),
                    any_whole_numerator_for_printed_accuracy=numerators(n+m,acc)))
    return out


def stage_corr_min(T,Y,stages):
    """Minimum ordinary ordinal Pearson r for T4 a subset of all stage IV."""
    n=sum(T)
    xs=[(i+1,v) for i,v in enumerate(T)]
    ys=[[i,v] for i,v in zip(stages,Y)]
    sx=sum(i*v for i,v in xs)
    sy=sum(i*v for i,v in ys)
    sxx=sum(i*i*v for i,v in xs)
    syy=sum(i*i*v for i,v in ys)
    rest=T[-1]
    prod=0
    for y in ys:
        if y[0]<4:
            continue
        k=min(rest,y[1])
        rest-=k
        y[1]-=k
        prod+=4*y[0]*k
    assert rest==0
    for x,k in xs[:-1]:
        for y in reversed(ys):
            j=min(k,y[1])
            prod+=x*y[0]*j
            k-=j
            y[1]-=j
        assert k==0
    r=(n*prod-sx*sy)/sqrt((n*sxx-sx*sx)*(n*syy-sy*sy))
    df=n-2
    t=r*sqrt(df/(1-r*r))
    C=exp(lgamma((df+1)/2)-lgamma(df/2)-.5*log(df*pi))
    # Tail bound: replace 1 by u/t for u>=t in the Student density integral.
    p_upper=2*C*df/((df-1)*t)*exp(-(df-1)/2*log1p(t*t/df))
    return dict(min_r=round(r,10),best_ordinary_two_sided_P_upper=f"{p_upper:.9g}",
                minimum_cross_product=prod)


def jiang_cells(total,se,sp,acc):
    out=[]
    for p in range(1,total):
        n=total-p
        for tp in numerators(p,se):
            for tn in numerators(n,sp):
                if shown(F(tp+tn,total),acc):
                    out.append([p,n,tp,tn])
    return out


def pearson_2x2(a,b,c,d):
    return float(F((a+b+c+d)*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d)))


def main():
    out=audit_rows()
    cp_n=sum(s["sensitivity"]["cp_display_match"]+s["specificity"]["cp_display_match"] for s in out)
    bootstrap_conflicts=[(s["split"],s["model"],q,i) for s in out
        for q in ("sensitivity","specificity") for i,h in enumerate(s[q]["type7_B1000_possible"])
        if not h]
    exact_inverse_matches=sum(s["reversed_support_exact_rate_tenths"]==s["printed_accuracy_tenths"] for s in out)
    print_inverse_matches=sum(s["reversed_support_printed_rate_tenths"]==s["printed_accuracy_tenths"] for s in out)
    assert (exact_inverse_matches,print_inverse_matches,cp_n,len(bootstrap_conflicts))==(6,5,12,7)
    assert all(s["proper_accuracy_tenths"]!=s["printed_accuracy_tenths"] for s in out)
    cc=[jiang_cells(116,768,733,750), jiang_cells(30,727,632,667)]
    assert [len(x) for x in cc]==[1,1]
    p=sum(x[0][0] for x in cc)
    d=dict(
      table_5=out,
      exact_inverse_matches=exact_inverse_matches,
      displayed_rate_inverse_matches=print_inverse_matches,
      external_proper_fusion_minus_clinical_in_percentage_points=round(100*(244-202)/344,7),
      external_published_fusion_minus_clinical_in_percentage_points=21.6,
      external_predict_all_non_metastatic_pct=round(100*313/344,7),
      target_condition_counts={"stage_IVb":[29,3,32],"N3":[166,60,226],"same_AJCC7_label_gap_on_printed_margins":[137,57,194]},
      matching_printed_sensitivity_specificity_interval_pairs_for_CP=cp_n,
      type7_stratified_boot_B1000_endpoint_conflicts=bootstrap_conflicts,
      staging={
       split:dict(table_2=data,
                  AJCC7_same_system_N3_M0_minus_printed_IVB=data["N"][-1]-data["stage"][-1],
                  fixed_AJCC8_same_time_ordinal=[stage_corr_min(data["T"],data["stage"],st)
                    for st in ([2,3,4,5],[2,3,4,4])])
       for split,data in MARG.items()},
      Jiang_2022=dict(recovered_train_validation_counts_p_n_tp_tn=[x[0] for x in cc],
          recovered_combined=[p,146-p],printed_combined=[72,74],
          printed_gender_counts=[[58,16],[54,20]],
          groups_by_T_stage=[sum((3,13,25,31)),sum((15,35,18,6))],
          groups_by_histology=[sum((6,34,32)),sum((9,35,30))],
          table1_gender_unadjusted_Pearson_chi2_at_printed_counts=round(pearson_2x2(58,16,54,20),9),
          table1_gender_P_ordinary=round(erfc(sqrt(pearson_2x2(58,16,54,20)/2)),9),
          table1_gender_P_from_printed_chi2_only=round(erfc(sqrt(.744/2)),9)),
    )
    print(json.dumps(d,ensure_ascii=False,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
