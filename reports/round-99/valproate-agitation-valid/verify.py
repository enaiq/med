#!/usr/bin/env python3
"""Recompute rounded-moment and population checks from public printed study aggregates."""
from decimal import Decimal, ROUND_HALF_UP
from itertools import product
from math import comb, erfc, exp, floor, lgamma, log, log1p, sqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
D = Decimal
I = json.loads((HERE / "inputs.json").read_text())
rnd = lambda x: round(x, 10)


def prints(value, digits):
    return str(D(str(value)).quantize(D(10) ** -digits, rounding=ROUND_HALF_UP))


def limits(cell):
    v = D(cell)
    half = D(10) ** v.as_tuple().exponent / 2
    return v - half, v + half


def age_bound(n, age, endpoint_slack):
    # Minimize sample variance for a fixed mean and extremes. The other n−2
    # values coincide at their conditional mean (Cauchy–Schwarz).
    lo, hi = age["range"]
    lo, hi = lo + endpoint_slack, hi - endpoint_slack
    a, b = map(float, limits(age["mean"]))
    m = min(b, max(a, (lo + hi) / 2))
    rest_mean = (n * m - lo - hi) / (n - 2)
    assert lo <= rest_mean <= hi
    ss = (lo-m)**2 + (hi-m)**2 + (n-2)*(rest_mean-m)**2
    s = sqrt(ss / (n - 1))
    sem = s / sqrt(n)
    cutoff = float(limits(age["dispersion"])[1])
    return {"sample_sd_lower_bound": rnd(s), "sample_sem_lower_bound": rnd(sem),
            "printed_dispersion_rounding_upper": cutoff,
            "disjoint_if_sd": cutoff < s, "disjoint_if_sem": cutoff < sem}


def betacf(a, b, x):
    # Continued fraction for the regularized incomplete beta function.
    tiny = 1e-300
    def nonzero(y):
        return y if abs(y) >= tiny else tiny
    qab, qap, qam = a+b, a+1, a-1
    c, d = 1.0, 1.0/nonzero(1.0-qab*x/qap)
    h = d
    for m in range(1, 256):
        m2 = 2*m
        for q in (m*(b-m)*x/((qam+m2)*(a+m2)),
                  -(a+m)*(qab+m)*x/((a+m2)*(qap+m2))):
            d = 1/nonzero(1+q*d)
            c = nonzero(1+q/c)
            delta = d*c
            h *= delta
        if abs(delta-1) < 3e-14:
            return h
    raise ArithmeticError("incomplete beta did not converge")


def ibeta(a, b, x):
    if x in (0, 1):
        return x
    pref = exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x < (a+1)/(a+b+2):
        return pref*betacf(a,b,x)/a
    return 1-pref*betacf(b,a,1-x)/b


def two_t(t, df):
    return ibeta(df/2, .5, df/(df+t*t))


def tstat(mu1, s1, mu2, s2, n1, n2, pooled=False):
    a,b = s1*s1/n1,s2*s2/n2
    if pooled:
        df=n1+n2-2
        se=sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2)/df * (1/n1+1/n2))
    else:
        df=(a+b)**2/(a*a/(n1-1)+b*b/(n2-1))
        se=sqrt(a+b)
    t=abs(mu1-mu2)/se
    return t,df,two_t(t,df)


def t_interval(cell1, cell2, n1, n2, pooled=False):
    m, s = [tuple(map(float,limits(v))) for v in cell1]
    u, q = [tuple(map(float,limits(v))) for v in cell2]
    lower_mean = max(0.0,m[0]-u[1],u[0]-m[1])
    upper_mean = max(abs(m[0]-u[1]),abs(m[1]-u[0]))
    return (tstat(lower_mean,s[1],0,q[1],n1,n2,pooled)[0],
            tstat(upper_mean,s[0],0,q[0],n1,n2,pooled)[0])


def welch_df_interval(x, y, n, m):
    lo1,hi1=map(float,limits(x))
    lo2,hi2=map(float,limits(y))
    a=(lo1/hi2)**2*m/n
    b=(hi1/lo2)**2*m/n
    def f(r): return (r+1)**2/(r*r/(n-1)+1/(m-1))
    vals=[f(a),f(b),f(min(b,max(a,(n-1)/(m-1))))]
    return min(vals),max(vals)


def connected(cell, bounds):
    a,b = map(float,limits(cell))
    return max(a,bounds[0]) <= min(b,bounds[1])


def format_t(vals):
    return {"t":rnd(vals[0]), "df":rnd(vals[1]), "p_two_sided":rnd(vals[2])}


def integer_candidates(cell,n,lo,hi):
    a,b=limits(cell)
    return [i for i in range(max(lo*n,floor(a*n)),min(hi*n,floor(b*n))+1) if a <= D(i)/n < b]


def integer_moment_necessary(cells,ns,lo,hi):
    checks=[]
    for n in ns:
        possible=integer_candidates(cells[0],n,lo,hi)
        sd_lo,sd_hi=limits(cells[1])
        pair=[]
        for s in possible:
            a=D(s*s)/n+(n-1)*sd_lo**2
            b=D(s*s)/n+(n-1)*sd_hi**2
            for q in range(floor(a),floor(b)+1):
                # Each integer x satisfies x² ≡ x (mod 2). These are necessary only.
                if a <= q < b and (q-s)%2 == 0: pair.append([s,q])
        checks.append({"n":n,"possible_sums":possible,"possible_sum_squared_sum_pairs":pair})
    return checks


def requires_abstract_rate(rate, n):
    a,b=limits(rate)
    return [i for i in range(n+1) if a <= 100*D(i)/n < b]


def fisher_two_sided(a,b,c,d):
    n=a+b+c+d
    q=a+c
    k=a+b
    denom=comb(n,k)
    terms=[comb(q,x)*comb(n-q,k-x) for x in range(max(0,k-(n-q)),min(k,q)+1)]
    obs=comb(q,a)*comb(n-q,b)
    return sum(v for v in terms if v<=obs)/denom


f=I["fan"];a,b=f["randomized"]
c,d=[n-x for n,x in zip((a,b),f["discontinued_for_adverse_events"])]
fan={"chinese_english_totals":[f["chinese_abstract_total"],f["english_abstract_total"]],
     "randomized_arm_sum":a+b, "conditional_retained_counts":[c,d],
     "age": [{"as_printed_range": age_bound(n,age,0),
              "with_extremes_rounded_to_whole_year":age_bound(n,age,.5)}
             for n,age in zip((a,b),f["age"])]}
assert all(p["as_printed_range"]["disjoint_if_sd"] and p["with_extremes_rounded_to_whole_year"]["disjoint_if_sem"] for p in fan["age"])
fingerprint={}
score_support_bounds={"MMSE":(0,30),"NPI_total":(0,144),"NPI_agitation":(0,12),"NPI_distress":(0,60)}
discrete={}
for k,row in f["score_tables"].items():
    v,w = row["after"]
    x,s,y,q=map(float,(*v,*w))
    full=tstat(x,s,y,q,a,b)
    complete=tstat(x,s,y,q,c,d)
    flo,fhi=welch_df_interval(v[1],w[1],a,b)
    tlo,thi=map(float,limits(row["t"]))
    p_envelope=(two_t(thi,fhi),two_t(tlo,flo))
    full_compatible=[]; partial_compatible=[]
    for n1,n2 in product(range(c,a+1),range(d,b+1)):
        got=t_interval(v,w,n1,n2)
        if connected(row["t"],got):
            (full_compatible if (n1,n2)==(a,b) else partial_compatible).append([n1,n2])
    fingerprint[k]={
        "published":{"t":row["t"],"p":row["p"]},
        "welch_randomized_n":format_t(full),
        "welch_reproduces_published_t_and_p_four_decimals":[prints(full[0],4)==row["t"],prints(full[2],4)==row["p"]],
        "p_envelope_given_printed_welch_t_and_rounded_sds":list(map(rnd,p_envelope)),
        "p_printed_intersects_conservative_envelope":connected(row["p"],p_envelope),
        "pooled_variance_randomized_n":format_t(tstat(x,s,y,q,a,b,True)),
        "welch_complete_case_fixed_reported_moments":format_t(complete),
        "welch_complete_case_t_rounding_range":list(map(rnd,t_interval(v,w,c,d))),
        "full_sample_possible_t_after_rounding":full_compatible,
        "other_n_pairs_possible_t_after_rounding":partial_compatible
    }
    if k in score_support_bounds:
        lo,hi=score_support_bounds[k]
        discrete[k]={
            "baseline_at_randomized_n":[integer_moment_necessary(cell,[n],lo,hi) for cell,n in zip(row["before"],(a,b))],
            "post_for_n_between_retained_and_randomized":[integer_moment_necessary(cell,range(l,h+1),lo,hi) for cell,l,h in zip(row["after"],(c,d),(a,b))]
        }
fan["welch_fingerprints"]=fingerprint
fan["integer_scores"]=discrete
assert all(x["welch_reproduces_published_t_and_p_four_decimals"][0] for x in fingerprint.values())
assert sum(x["welch_reproduces_published_t_and_p_four_decimals"][1] for x in fingerprint.values()) == 4
assert all(x["p_printed_intersects_conservative_envelope"] for x in fingerprint.values())
assert all(not row["possible_sums"] for group in discrete["MMSE"]["post_for_n_between_retained_and_randomized"] for row in group)
assert all(group[0]["possible_sums"] for group in discrete["MMSE"]["baseline_at_randomized_n"])
fan["agitation_integer_sd_bound_any_n"]=[]
for m,s in f["score_tables"]["NPI_agitation"]["after"]:
    mlo,mhi=map(float,limits(m)); k=floor(mlo); assert k==floor(mhi)
    inf=sqrt(min((z-k)*(k+1-z) for z in (mlo,mhi)))
    fan["agitation_integer_sd_bound_any_n"].append(
        {"mean_rounding_range":[mlo,mhi],"population_sd_lower_bound":rnd(inf),
         "printed_sd_rounding_upper":float(limits(s)[1]),"disjoint":float(limits(s)[1])<inf})
assert all(z["disjoint"] for z in fan["agitation_integer_sd_bound_any_n"])
e,g=f["adverse_affected"]
pec=(a+b)*(e*(b-g)-(a-e)*g)**2/(a*b*(e+g)*(a+b-e-g))
adverse={"percents":[rnd(100*e/a),rnd(100*g/b)],"pearson_chi_square":rnd(pec),
         "pearson_p":rnd(erfc(sqrt(pec/2))),"fisher_p":rnd(fisher_two_sided(e,a-e,g,b-g))}
assert prints(pec,4)==f["adverse_test_printed"][0]
assert prints(adverse["pearson_p"],4)==f["adverse_test_printed"][1]
fan["adverse_positive_control"]=adverse

v=I["valid"]; p,z=v["randomized"]; fl=v["figure1"]
mo24=[i+j for i,j in zip(fl["month24_on_medication"],fl["month24_off_medication"])]
assert v["screened"]-v["not_randomized"]==p+z
assert [i+j for i,j in zip(mo24,fl["pre_month24_lost_follow_up"])]==[p,z]
assert [i+j for i,j in zip(fl["month26_completed"],fl["pre_month26_lost_follow_up"])]==[p,z]
assert fl["month26_completed"]==v["registry_month26_overall_completed"]
assert v["primary_events_registry"]==v["primary_events_publication"]
assert prints(v["primary_hazard_ratio_registry"],2)==v["primary_hazard_ratio_publication"]
out={"runoff":{"month24_with_off_medication":mo24,"month26":sum(fl["month26_completed"])},
     "month12_mmse_above_randomized":[max(0,x-n) for x,n in zip(v["table2_12mo_mmse_n"],(p,z))],
     "primary_crude_percent_only":[rnd(100*x/n) for x,n in zip(v["primary_events_registry"],(p,z))],
     "primary_hr_and_p_as_reported":[v["primary_hazard_ratio_publication"],v["primary_p"]],
     "registry_cmai_below_declared_range":sum(float(y)<v["registration_cmai_range"][0] for period in v["table2_cmai"] for y in period),
     "24mo_registry_to_named_table2_endpoint_comparison":{}}
assert out["month12_mmse_above_randomized"]==[957,0] and out["registry_cmai_below_declared_range"]==10
out["24mo_cmai_shortfall_from_registry_lower_bound_points"]=[rnd(v["registration_cmai_range"][0]-float(x)) for x in v["table2_cmai"][-1]]
out["baseline_npi_domain_means_below_one_count"]=sum(float(y)<1 for period in v["table2_baseline_npi_domain_means"].values() for y in period)
assert out["baseline_npi_domain_means_below_one_count"]==6
for k,x in v["month24_endpoints"].items():
    assert [D(s) for s in x["paper_mean"]]==[D(s) for s in x["registry_mean"]]
    assert [D(s) for s in x["paper_sd"]]==[D(s) for s in x["registry_sd"]]
    out["24mo_registry_to_named_table2_endpoint_comparison"][k]={
        "matching_mean_sd_pairs":2, "study_publication_outcome_n":sum(x["paper_n"]),
        "registry_outcome_n":sum(x["registry_n"]),
        "n_difference_by_arm":[u-w for u,w in zip(x["registry_n"],x["paper_n"])]}
out["imaging_qc_positive_control"]={"paired_in_substudy":v["paired_mri_in_fleisher_abstract"],
    **{k:sum(v[k]) for k in ("valid_hippocampal","valid_whole_brain","valid_ventricular")}}
assert out["imaging_qc_positive_control"]=={"paired_in_substudy":89,"valid_hippocampal":88,"valid_whole_brain":66,"valid_ventricular":71}

q=I["qiu"];n=q["treated"]
assert q["abstract_percent_effective_ineffective_unknown"]==q["poster_percent_effective_ineffective_unknown"]
candidates=[requires_abstract_rate(r,n) for r in q["abstract_percent_effective_ineffective_unknown"]]
assert candidates==[[72],[14],[30]]
i,j,k=[l[0] for l in candidates];assert i+j+k==n
qout={"effective_ineffective_unknown":[i,j,k],"known_status":i+j,
      "conditional_effective_among_recorded_outcomes_percent":rnd(100*i/(i+j)),
      "treated_group_percentage_extremes_under_unresolved_outcome_assignment":[rnd(100*i/n),rnd(100*(i+k)/n)]}
print(json.dumps({"fan":fan,"valid":out,"qiu":qout},ensure_ascii=False,indent=2,sort_keys=True))
