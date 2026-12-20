#!/usr/bin/env python3
"""Reproduce the published aggregate comparisons using the standard library."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb, sqrt
import json

SUN_U = {"Table 1":[["Age",846.5,0.859],["Duration",846.5,0.001],["Nurick",411,None],["NDI",736.5,0.781],["VAS",660.5,0.292]],"Table 2":[["Upper sensory",674,0.269],["Lower motor",663,0.293],["Lower sensory",521,0.009],["Trunk sensory",747,0.832],["Bladder",719,0.493]],"Table 3":[["JOA",540.5,0.021],["Nurick",340,None],["VAS",669,0.313],["NDI",742.5,0.826],["JOA improvement",532,0.017],["Nurick improvement",386,None],["NDI improvement",672,0.359]],"Table 4":[["Duration",688,0.398],["NDI",502,0.007],["VAS",761,0.898],["Upper motor",356,None],["Upper sensory",472.5,None],["Lower sensory",351,None]]}
SUN_ROC = [
    ("JOA", "85.29", "42.22", ".666"),
    ("Nurick", "67.65", "75.56", ".731"),
    ("Upper motor", "47.06", "80.00", ".679"),
    ("Lower motor", "79.41", "44.44", ".629"),
    ("Lower sensory", "44.12", "84.45", ".660"),
]
XI_MOM = [
    ("Preoperative JOA", "9.96", "1.34", "8.80", ".91", "10.34", "1.02"),
    ("MCC", "46.87", "6.54", "48.31", "5.47", "42.23", "3.88"),
    ("MSCC", "39.55", "5.40", "42.40", "3.42", "37.30", "2.94"),
]

def matches(a, b, printed, unit=1, digits=3):
    return -F(1, 2 * 10**digits) <= F(a, b) * unit - F(printed) < F(1, 2 * 10**digits)

def fraction_grid(printed, limit, unit=100, digits=2):
    v = F(printed) / unit
    hits = {}
    for den in range(1, limit + 1):
        k = (v * den).numerator // (v * den).denominator
        vals = [num for num in (k, k + 1) if 0 <= num <= den and matches(num, den, printed, unit, digits)]
        if vals:
            hits[den] = vals
    return hits

def u_dist(a, b):
    prev = [[1] for j in range(b + 1)]
    for i in range(1, a + 1):
        curr = [[1]]
        for j in range(1, b + 1):
            counts = [0] * (i*j+1)
            # Ending in a second-group item adds zero; first-group adds j.
            for u, count in enumerate(curr[j-1]):
                counts[u] += count
            for u, count in enumerate(prev[j]):
                counts[u+j] += count
            curr.append(counts)
        prev = curr
    out = prev[b]
    assert sum(out) == comb(a+b, a) and out == out[::-1]
    return out

def small_u_control():
    a, b = 3, 4
    counts = Counter(sum(ri - i for i, ri in enumerate(pos)) for pos in combinations(range(a+b), a))
    assert u_dist(a, b) == [counts[u] for u in range(a*b+1)]

@lru_cache(maxsize=None)
def deviation_tails(a, b):
    h = [0] * (a*b+1)
    for u, count in enumerate(u_dist(a, b)):
        h[abs(2*u-a*b)] += count
    tails = [0] * (len(h)+1)
    moments = [0] * (len(h)+1)
    for c in reversed(range(len(h))):
        tails[c] = tails[c+1] + h[c]
        moments[c] = moments[c+1] + c*h[c]
    return tails, moments

def u_bounds(a, b, u):
    d = abs(2*F(str(u)) - a*b)
    assert d.denominator == 1 and 0 < d <= a*b
    d = int(d)
    tails, moments = deviation_tails(a, b)
    denominator = comb(a+b, a)
    bound, c = min((F(moments[c+1]-c*tails[c+1], denominator*(d-c)), c)
                   for c in range(d))
    return bound, c, F(tails[d], denominator)

def sun_u():
    small_u_control()
    rows = []
    for table, entries in SUN_U.items():
        a, b = (51, 53) if table == "Table 4" else (55, 49)
        for field, u, p in entries:
            bound, c, untied = u_bounds(a, b, u)
            separation = None if p is None else F(str(p))-F(1, 2000) > bound
            rows.append(dict(table=table, field=field, n=[a,b], U=u,
                             printed_p=p, threshold_p=.01 if p is None else None,
                             upper_bound=float(bound), c_for_doubled_distance=c,
                             no_tie_reference_tail=float(untied),
                             printed_p_interval_above_bound=separation))
    assert sum(r["printed_p"] is not None for r in rows) == 17
    assert sum(r["printed_p_interval_above_bound"] is True for r in rows) == 16
    assert next(r for r in rows if r["field"]=="Age")["upper_bound"] == next(r for r in rows if r["printed_p"]==.001)["upper_bound"]
    return rows

def sun_roc():
    rows = []
    se_dens = set(range(1,105)); sp_dens = set(range(1,105))
    two_rate_tol = F(1,20000)
    au_tol = F(1,2000)
    for i,(term,se,sp,auc) in enumerate(SUN_ROC):
        se_grid = fraction_grid(se, 104); sp_grid = fraction_grid(sp, 104)
        se_dens &= set(se_grid)
        if i < 4: sp_dens &= set(sp_grid)
        implied = (F(se)+F(sp))/200
        gap = abs(F(auc)-implied)
        rows.append(dict(target=term, se_pct=float(se), sp_pct=float(sp), published_auc=float(auc),
                         binary_score_auc_from_printed_rates=float(implied),
                         minimum_rounding_aware_gap=float(gap-two_rate_tol-au_tol),
                         se_numerator_at_34=se_grid[34][0],
                         sp_nearest_numerator_at_45=round(F(sp)*45/100),
                         sp_any_exactly_rounded_grid_at_n_le_104=sorted(sp_grid),
                         sp_rounding_matches_at_45=45 in sp_grid))
    pairs = sorted((s,t) for s in se_dens for t in sp_dens if s+t<=104)
    assert pairs == [(34,45)]
    assert all(r["minimum_rounding_aware_gap"]>0 for r in rows)
    assert not rows[-1]["sp_rounding_matches_at_45"]
    nurick = 1-F(411,34*45)
    assert matches(nurick.numerator,nurick.denominator,".731")
    return dict(rows=rows, all_se_denominators=sorted(se_dens),
                first_four_common_sp_denominators=sorted(sp_dens),
                joint_denominator_pairs_with_total_at_most_104=pairs,
                favorable_nurick_auc_using_34_times_45=float(nurick),
                favorable_nurick_auc_using_49_times_55=float(1-F(411,49*55)))

def xi_moments():
    a,b = 115,361
    d = a+b
    tol = F(1,200)
    rows=[]
    for field,pub_mu,pub_sd,mu_a,sd_a,mu_b,sd_b in XI_MOM:
        pub_mu,pub_sd,mu_a,sd_a,mu_b,sd_b=map(F,(pub_mu,pub_sd,mu_a,sd_a,mu_b,sd_b))
        mu=(a*mu_a+b*mu_b)/d
        def variance(sa,sb,delta):
            return ((a-1)*sa**2+(b-1)*sb**2+F(a*b,d)*delta**2)/(d-1)
        delta=abs(mu_a-mu_b)
        vil=variance(sd_a-tol,sd_b-tol,max(F(0),delta-2*tol))
        vih=variance(sd_a+tol,sd_b+tol,delta+2*tol)
        rows.append(dict(field=field,published_mean=float(pub_mu),published_sample_sd=float(pub_sd),
            pooled_unweighted_mean=float(mu), replicate_mean_interval=[float(mu-tol),float(mu+tol)],
            published_mean_interval=[float(pub_mu-tol),float(pub_mu+tol)],
            published_mean_interval_disjoint=abs(pub_mu-mu)>=2*tol,
            pooled_sample_sd=sqrt(variance(sd_a,sd_b,delta)),
            pooled_sample_sd_interval=[sqrt(vil),sqrt(vih)],
            published_sample_sd_interval=[float(pub_sd-tol),float(pub_sd+tol)],
            published_sample_sd_interval_disjoint=(pub_sd+tol)**2<=vil or (pub_sd-tol)**2>=vih))
    assert [r["published_mean_interval_disjoint"] for r in rows]==[False,True,True]
    p=F(a,d); t=F(".775")
    assert p < F(".61") - F(1,200)
    return dict(n_modeling=d,n_same_pool_validation=204,poor_n=a,good_n=b,rows=rows,
        dca=dict(threshold=float(t),weight_for_false_positives=float(t/(1-t)),
                 max_unstandardized_benefit_positive_poor=float(p),published_modeling=.61,
                 published_validation_unchecked=.56),
        published_auc_modeling=.892,published_auc_same_pool_validation=.885)

out = dict(sun_u=sun_u(),sun_roc=sun_roc(),xian=xi_moments(),
           zhou=dict(development=672,improved=369,west_china=31,shanghai_changzheng=27,
                     reduced_model_internal_test_auc=.734,reduced_model_external_auc=.785,
                     outcomes=["3–6 month JOA MCID >=2.5 points"]),
           controls=dict(u_distribution_small="all 35 distinct strict order allocations for 3x4",
                     same_printed_u_age_duration="same tail reference; .001 duration stays below the upper bound",
                     xian_joa_mean="overlapping rounding intervals"))
print(json.dumps(out,indent=2,ensure_ascii=False,sort_keys=True))
