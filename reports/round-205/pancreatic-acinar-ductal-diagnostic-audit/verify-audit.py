#!/usr/bin/env python3
"""Reproduce aggregate counts, printed precision, and conventional tests offline."""

import json
from fractions import Fraction as F
from math import comb, erfc, exp, lgamma, log, log1p, sqrt
from pathlib import Path


def displayed_percent(k, n, printed, places=1):
    m = F(printed)
    eps = F(1, 2 * 10**places)
    return m-eps <= F(100*k, n) < m+eps


def do_yu(u):
    a,b = [u["patients"][key] for key in ("PACC","PDAC")]
    d = u["printed_percent"]
    usable = []
    for tp in range(a+1):
        for tn in range(b+1):
            fn,fp = a-tp,b-tn
            if tn+fn == 0:
                continue
            if all(displayed_percent(k,n,d[field]) for field,k,n in (
                ("sensitivity",tp,a),("specificity",tn,b),("accuracy",tp+tn,a+b),("NPV",tn,tn+fn))):
                usable.append((tp,fn,tn,fp))
    assert usable == [(16,1,55,7)]
    tp,fn,tn,fp = usable[0]
    ppv = F(tp,tp+fp)
    lo,hi = [F(d["PPV"])/100+sign*F(1,2000) for sign in (-1,1)]
    fractions = [(k,n) for n in range(1,a+b+1) for k in range(n+1) if lo <= F(k,n)<hi]
    assert fractions == [(41,59)] and fractions[0][0] > a
    assert F(25,36)<lo<hi<F(16,23) and 16*36-25*23==1
    nearest = str(F((ppv*1000+F(1,2))//1,10))
    truncated = str(F((ppv*1000)//1,10))
    assert nearest=="348/5" and truncated=="139/2"
    return {
        "common_four_metrics_candidate":{"TP":tp,"FN":fn,"TN":tn,"FP":fp},
        "from_counts_percent":{k:float(v) for k,v in {
            "sensitivity":F(100*tp,a),"specificity":F(100*tn,b),"accuracy":F(100*(tp+tn),a+b),
            "PPV":ppv*100,"NPV":F(100*tn,tn+fn)}.items()},
        "PPV_nearest_display_percent":float(F(nearest)),
        "PPV_truncated_display_percent":float(F(truncated)),
        "usual_PPV_display_fraction_window":[float(lo),float(hi)],
        "all_integer_candidates_with_total_at_most_79":fractions,
        "same_orientation_true_positive_ceiling":a,
    }


def betacf(a,b,x):
    # Continued fraction for the regularized incomplete beta function.
    tiny = 1e-30
    def safe(v):
        return v if abs(v)>tiny else tiny
    qab,qap,qam = a+b,a+1,a-1
    c,d = 1.0,1.0/safe(1-qab*x/qap)
    h = d
    for m in range(1,401):
        m2 = 2*m
        for aa in (m*(b-m)*x/((qam+m2)*(a+m2)),
                   -(a+m)*(qab+m)*x/((a+m2)*(qap+m2))):
            d = 1.0/safe(1+aa*d)
            c = safe(1+aa/c)
            delta = d*c
            h *= delta
        if abs(delta-1)<2e-14:
            return h
    raise ArithmeticError("beta fraction convergence")


def ibeta(a,b,x):
    if x<=0:
        return 0.
    if x>=1:
        return 1.
    t = exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x<(a+1)/(a+b+2):
        return t*betacf(a,b,x)/a
    return 1-t*betacf(b,a,1-x)/b


def t_p(t, df):
    return ibeta(df/2,.5,df/(df+t*t))


def t_pairs(mu1,s1,n1,mu2,s2,n2):
    x,y=s1*s1/n1,s2*s2/n2
    td=abs(mu1-mu2)/sqrt(x+y)
    df=(x+y)**2/(x*x/(n1-1)+y*y/(n2-1))
    pooled_df=n1+n2-2
    pooled_se=sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2)/pooled_df*(1/n1+1/n2))
    tp=abs(mu1-mu2)/pooled_se
    upper_p = t_p((abs(mu1-mu2)-.001)/sqrt((s1+.0005)**2/n1+(s2+.0005)**2/n2),
                  min(n1-1,n2-1))
    return {"groups":[n1,n2],"Welch_t":td,"Welch_df":df,"Welch_P":t_p(td,df),
            "pooled_t":tp,"pooled_df":pooled_df,"pooled_P":t_p(tp,pooled_df),
            "conservative_Welch_P_upper_bound_at_print_precision":upper_p}


def binary_test(a,b,c,d):
    n1,n2,k = a+b,c+d,a+c
    n = n1+n2
    denom = comb(n,k)
    points = [F(comb(n1,i)*comb(n2,k-i),denom)
              for i in range(max(0,k-n2),min(n1,k)+1)]
    obs = F(comb(n1,a)*comb(n2,c),denom)
    p_f = sum(x for x in points if x<=obs)
    chi = n*max(abs(a*d-b*c)-n/2,0)**2/(n1*n2*k*(n-k))
    return {"fisher_two_sided_P":float(p_f),"continuity_corrected_chi_square_df1":chi,
            "continuity_corrected_chi_square_P":erfc(sqrt(chi/2))}


def do_wang(w):
    ac,dc = [w["log_ratio_portal_group_summary"][k] for k in ("PACC","PDAC")]
    g=w["groups"]
    rows = [t_pairs(float(ac["mean"]),float(ac["sd"]),g[k],float(dc["mean"]),float(dc["sd"]),g["PDAC"])
            for k in ("PACC_results_cases","PACC_abstract_patients")]
    assert all(max(r["Welch_P"], r["pooled_P"]) < .001 and
               r["conservative_Welch_P_upper_bound_at_print_precision"] < .01 for r in rows)
    b = binary_test(*w["biliary_y_n"]["PACC"],*w["biliary_y_n"]["PDAC"])
    control = binary_test(*w["comparison_control_pancreatic_duct_y_n"]["PACC"],
                          *w["comparison_control_pancreatic_duct_y_n"]["PDAC"])
    assert b["fisher_two_sided_P"] < .05 < b["continuity_corrected_chi_square_P"]
    assert control["fisher_two_sided_P"] < .000001
    return {"log_portal_group_tests":rows,"biliary_dilation":b,
            "neighboring_pancreatic_duct_dilation":control}


def main():
    s = json.loads((Path(__file__).resolve().parent/"aggregate-inputs.json").read_text(encoding="utf-8"))
    out = {"yu_common_workpoint":do_yu(s["yu_2026"]),
           "wang_comparison_tests":do_wang(s["wang_2016"])}
    print(json.dumps(out,indent=2,ensure_ascii=False))


if __name__ == "__main__":
    main()
