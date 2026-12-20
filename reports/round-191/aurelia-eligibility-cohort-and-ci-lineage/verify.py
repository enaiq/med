#!/usr/bin/env python3
"""Recompute AURELIA checks from published aggregate values; standard library only."""
from fractions import Fraction as F
from pathlib import Path
from math import comb, erfc, sqrt
from json import loads, dumps

d = loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
v = d["as_published"]
c, b = v["randomized"]

def hits(n, p, unit=1000):
    """Count(s) compatible with ordinary rounding to one-decimal percent."""
    return [x for x in range(n+1) if (2*p-1)*n <= 2*unit*x < (2*p+1)*n]

def joint(n, p):
    return [[nc, kc, n-nc, kb] for nc in range(max(1, n-b),min(c,n-1)+1)
            for kc in hits(nc,p[0]) for kb in hits(n-nc,p[1])]

def pp(a,b):
    return round(float(F(100*a,b)),9)

def fisher(nc,kc,nb,kb):
    total = kc+kb
    w = lambda k: comb(nc,k)*comb(nb,total-k)
    return F(sum(w(k) for k in range(max(0,total-nb),min(total,nc)+1)
                 if w(k)<=w(kc)),comb(nc+nb,total))

def rounding_log_midpoint(row):
    hr, lo, hi = map(lambda x:F(str(x)),row)
    delta=F(1,200)
    lower, upper=(lo-delta)*(hi-delta),(lo+delta)*(hi+delta)
    hits=(hr+delta)**2>lower and (hr-delta)**2<upper
    return {"implied_midpoint_lower":round(sqrt(lower),9),
            "implied_midpoint_upper":round(sqrt(upper),9),
            "point_window":[float(hr-delta),float(hr+delta)],"overlap":hits}

rct = joint(v["recist_total"],v["recist_percent_tenths"])
assert rct == [[144,17,143,39]]
nc,kc,nb,kb = rct[0]
def pearson(nc,kc,nb,kb):
    det=kc*(nb-kb)-kb*(nc-kc)
    return erfc(sqrt(float(F((nc+nb)*det**2,nc*nb*(kc+kb)*(nc+nb-kc-kb)))/2))

rv = d["us_registry"]
register_hits = [hits(n,p) for n,p in zip(rv["response_denominators"],rv["response_percent_tenths"])]
assert register_hits == [[18],[40]]
cohorts = [{"label":k["label"],"group_n":k["n"],
            "observed_median_gain_months":float(F(str(k["pfs_months"][1]))-F(str(k["pfs_months"][0]))),
            "unstratified_hr":k["unstratified_hr"][0]} for k in d["exploratory_lba26"]]
assert tuple(map(sum,zip(*(k["n"] for k in d["exploratory_lba26"]))))==(c,b)
main_ci=rounding_log_midpoint(v["os_triplet"])
repeat_ci={k:rounding_log_midpoint(w) for k,w in d["repeated_os_triplets"].items()}
assert main_ci["overlap"] and all(not w["overlap"] for w in repeat_ci.values())
two_count = v["exactly_two_prior_ct"]
cross = d["clinical_coverage"]["followup_crossover"]
res={
    "exactly_two_prior":{"counts":two_count,"total":sum(two_count),
                         "fraction_percent":pp(sum(two_count),c+b),
                         "by_arm_percent":[pp(two_count[0],c),pp(two_count[1],b)]},
    "cohorts":cohorts,
    "rank_by_observed_median_gain_desc":[x["label"] for x in sorted(cohorts,key=lambda y:-y["observed_median_gain_months"])],
    "rank_by_hr_asc":[x["label"] for x in sorted(cohorts,key=lambda y:y["unstratified_hr"])],
    "ordinary_log_wald_window":{"main":main_ci,"repeat":repeat_ci},
    "arm_denominators":{"rct":v["randomized"],"trial_recist":[nc,nb],"registry_recist":rv["response_denominators"]},
    "response_counts":{"trial_recist_reconstructed":[kc,kb],"registry_recist_reconstructed":[h[0] for h in register_hits]},
    "trial_recist_reconstructed_percent":[pp(kc,nc),pp(kb,nb)],
    "trial_recist_candidate_p":{"fisher_probability_order":round(float(fisher(nc,kc,nb,kb)),9),"pearson":round(pearson(nc,kc,nb,kb),9)},
    "published_pfs_events":sum(v["published_pfs_events"]),
    "registry_pfs_events":sum(rv["pfs_event_count_print"]),
    "crossover_recalc_percent":pp(cross[0],c)
}
assert sum(cross)==c and sum(v["published_pfs_events"])==301
print(dumps(res, ensure_ascii=False, sort_keys=True, indent=2))
