#!/usr/bin/env python3
"""Aggregate-only reproducible checks; no subjects reconstructed, standard library."""
from fractions import Fraction as Q
from itertools import combinations
from math import floor, ceil, sqrt, exp, log, log1p, lgamma
from pathlib import Path
import json

D = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))


def count_hits(pct, den, unit=Q(1, 10)):
    c = Q(pct)
    lo = max(0, ceil(den * (c - unit / 2) / 100))
    hi = min(den, floor(den * (c + unit / 2) / 100))
    return list(range(lo, hi + 1))


def rounded_sum(printed, n):
    a, b = ((Q(printed) + d) * n for d in (-Q(1,200), Q(1,200)))
    return [round(float(a),8), round(float(b),8)], list(range(ceil(a), floor(b)+1))


v = D["deng_2018"]
N = v["table1_n"]
m = list(map(float,v["table2_fab_mean"]))
s = list(map(float,v["table2_fab_sd"]))
mr = [Q(k) for k in v["table2_fab_mean"]]
cols = [rounded_sum(mu,n) for mu,n in zip(mr,N)]
cands = [[n for n in range(2,cap+1) if rounded_sum(a,n)[1]] for a,cap in zip(mr,N)]


def aov(n, mean_slack, sd_slack):
    assert len(n)==3
    df = sum(n)-3
    t = sum(n)
    def ssb(sign):
        return sum(n[i]*n[j]*(max(0,abs(m[i]-m[j])+sign*2*mean_slack))**2/t
                   for i,j in combinations(range(3),2))
    def ssw(sign):
        return sum((a-1)*(b+sign*sd_slack)**2 for a,b in zip(n,s))
    F0 = df*ssb(-1)/(2*ssw(1))
    F1 = df*ssb(1)/(2*ssw(-1))
    tail = lambda F: exp(-df/2 * log1p(2 * F/df))
    return {"df":[2,df],"f":[F0,F1],"p":[tail(F1),tail(F0)]}


a_all = aov(N,0,0)
a_full_wide = aov(N,.005,.005)
sets = [
    ((a,b,c), aov((a,b,c),.005,.005)) for a in cands[0] for b in cands[1] for c in cands[2]
]
p = float(v["p_print"])
best, bound = min(sets, key=lambda d: d[1]["p"][0])
joint = [n for n,b in sets if b["p"][0] <= p + .0005 and b["p"][1] >= p - .0005]
assert all(not j[1] for j in cols) and not joint and len(sets)==200
assert p-.0005 <= a_all["p"][0] <= p+.0005
assert sum(best)==87


def beta_fraction(a,b,x):
    tiny = 1e-290
    nz = lambda k: k if abs(k)>tiny else tiny
    c, d = 1., 1./nz(1-(a+b)*x/(a+1))
    y = d
    for i in range(1,500):
        vals = (i*(b-i)*x/((a+2*i-1)*(a+2*i)),
                -(a+i)*(a+b+i)*x/((a+2*i)*(a+2*i+1)))
        for q in vals:
            d = 1./nz(1+q*d)
            c = nz(1+q/c)
            delta = c*d
            y *= delta
        if abs(delta-1)<3e-14:
            return y
    raise ArithmeticError("beta fraction did not converge")


def reg_beta(a,b,x):
    if x<=0 or x>=1:
        return float(x>=1)
    norm = exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x <= (a+1)/(a+b+2):
        return norm*beta_fraction(a,b,x)/a
    return 1-norm*beta_fraction(b,a,1-x)/b


def t_twosided(t,df):
    return reg_beta(df/2,.5,df/(df+t*t))


def stats(n,means,sds,kind):
    x,y=n
    a,b=sds
    if kind=="pooled":
        df=x+y-2
        se=sqrt(((x-1)*a*a+(y-1)*b*b)/df*(1/x+1/y))
    else:
        z,w=a*a/x,b*b/y
        df=(z+w)**2/(z*z/(x-1)+w*w/(y-1))
        se=sqrt(z+w)
    t=(means[0]-means[1])/se
    return {"t":t,"df":df,"p":t_twosided(t,df),"se":se}


z = D["lin_2020"]
f = z["fab"]
n1,n2=z["n"]
lin = {}
for key in ["fab","moca_control"]:
    b=z[key]
    mus=list(map(float,b["mean"]))
    sd=list(map(float,b["sd"]))
    delta=abs(mus[0]-mus[1])
    fwide={}
    for kind in ["pooled","welch"]:
        full=stats((n1,n2),mus,sd,kind)
        upper_se=stats((n1,n2),mus,[x+.005 for x in sd],kind)["se"]
        lower_se=stats((n1,n2),mus,[x-.005 for x in sd],kind)["se"]
        fwide[kind]={"central":full,"t_abs_wide":[(delta-.010)/upper_se,(delta+.010)/lower_se]}
    lin[key]={"full_group":fwide,"published_t":float(b["t"]),"published_p":float(b["p"]),
              "published_t_as_standard_pooled_t_p":t_twosided(float(b["t"]),n1+n2-2)}

p0,t0=float(f["p"]),abs(float(f["t"]))
fd=[df for df in range(1,n1+n2-1) if t_twosided(t0+.0005,df) <= p0+.0005]
lin_mus=list(map(float,f["mean"]))
lin_sd=list(map(float,f["sd"]))
delta=abs(lin_mus[0]-lin_mus[1])
subset={}
for kind in ["pooled","welch"]:
    # Welch's df <= n1+n2-2, so the largest df is conservative for P at given |t|.
    possible_df=[(i,j) for i in range(2,n1+1) for j in range(2,n2+1) if i+j-2 >= min(fd)]
    bounds=[((delta-.010)/stats(n,lin_mus,[v+.005 for v in lin_sd],kind)["se"],n) for n in possible_df]
    subset[kind]={"subset_sizes_pass_df_necessary_bound_count":len(bounds),
                  "min_abs_t_lower_bound":list(min(bounds)),
                  "matches_both_exhaustive_outer_box_count":sum(b <= t0+.0005 for b,_ in bounds)}
assert all(x["matches_both_exhaustive_outer_box_count"]==0 for x in subset.values())
assert lin["moca_control"]["full_group"]["pooled"]["t_abs_wide"][0] <= 3.636 <= lin["moca_control"]["full_group"]["pooled"]["t_abs_wide"][1]

hk=D["mok_2004"]
ntot=sum(hk["n"].values())
ps=hk["abstract_classification_percents"]
shared=[[i,[count_hits(c,i)[0] for c in ps]]
        for i in range(1,ntot+1) if all(count_hits(c,i) for c in ps)]
assert shared==[[67,[58,54,52]]]


B=D["li_2021"]
def classify(ns):
    return [{"groups":[a,b],"N":ns[a]+ns[b],"printed_pct":c,"hits":count_hits(c,ns[a]+ns[b])}
            for a,b,c in B["rates"]]
bases=classify(B["n"])
one_less={}
for a,n in B["n"].items():
    now={**B["n"],a:n-1}
    one_less[a]=classify(now)
assert sum(bool(item["hits"]) for item in bases)==3
assert [name for name,l in one_less.items() if all(item["hits"] for item in l)]==["naMCI"]
roc_pair_grid=sorted([a,b,len(count_hits(c,2*B["n"][a]*B["n"][b]))] for a,b,c in B["rates"])
assert all(x[2]>0 for x in roc_pair_grid)

out={
    "deng_2018":{
        "full_table1_sizes_score_sum_intervals_and_integer_hits":cols,
        "size_candidates_from_means_only":cands,
        "any_compatible_size_combo_count":len(sets),
        "table1_full_sizes_anova_central":a_all,
        "table1_full_sizes_anova_rounding_boxes":a_full_wide,
        "best_permitted_subset_sizes":best,
        "anova_p_outer_box_for_best_subset":bound,
        "any_subset_size_combo_compatible_with_printed_p":joint,
        "min_reduction_if_same_integer_total":sum(N)-sum(map(max,cands)),
    },
    "lin_2020": {**lin, "admissible_df_necessary_bound_given_published_FAB_t_and_p":fd,"robust_subset_outer_bounds":subset},
    "mok_2004":{
        "abstract_nominal_n":ntot,"numerator_hits_when_full_n":list(map(lambda p:count_hits(p,ntot),ps)),
        "shared_feasible_n_and_counts_for_three_rates":shared,
    },
    "li_2021":{"classification_assuming_pairwise_full_counts":bases,"reducing_exactly_one_printed_group_by_one":one_less,
               "AUC_half_ties_grid_compatible_counts":roc_pair_grid}
}
print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
