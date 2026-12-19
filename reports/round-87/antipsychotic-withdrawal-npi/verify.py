#!/usr/bin/env python3
"""Recompute reported aggregate constraints without participant data."""
from decimal import Decimal
from itertools import product
from math import comb, erfc, sqrt
from pathlib import Path
import json

J=json.loads((Path(__file__).parent/'inputs.json').read_text(),parse_float=Decimal)
D=Decimal
def outfloat(v): return float(v)
def summ(n,s,q): return (D(q)-D(s*s)/n)/(n-1)
def acceptable(q,center):
    return q>=max(D(0),center-D(".005"))**2 and q<=(center+D(".005"))**2
def rnd(a, digits=8): return round(float(a),digits)
def ratio_pct(a,b): return a/b*100

roc=J["roc"]
def support_scores(xs,nmax):
    out=[{0:{0}}]
    for _ in range(nmax):
        now={}
        for s, qs in out[-1].items():
            for x in xs:
                now.setdefault(s+x,set()).update(q+x*x for q in qs)
        out.append(now)
    return out
def sums_for(n, m):
    return [s for s in range(12*n+1) if abs(D(s)/n-D(m))<=D(".005")]
dp=support_scores(roc["formula_allowed_values"],max(roc["n"]))
means=[]
moments=[]
for arm,(n,label) in enumerate(zip(roc["n"],roc["arms"])):
    for t in (0,1):
        by_domain=[tuple(D(x) for x in vals[arm]) for vals in roc["matrix"][t::2]]
        total=by_domain[0][0]
        subtotal=sum(m for m,_ in by_domain[1:])
        assert abs(total*D(n)-round(total*n))<=n*D(".005")
        s_total=round(total*n)
        s_by_domain=[]
        for name,(m,sd) in zip(roc["domains"][1:],by_domain[1:]):
            sums=sums_for(n,m)
            assert len(sums)==1
            s=sums[0]; s_by_domain.append(s)
            exact=sorted(q for q in dp[n].get(s,set()) if acceptable(summ(n,s,q),sd))
            moments.append(dict(arm=label,time=roc["time_months"][t],domain=name,mean=float(m),
                                sd=float(sd),sum=s,compatible_Q=exact))
        means.append({"arm":label,"month":roc["time_months"][t],
                      "printed_total_average":float(total),"sum_of_printed_domains":float(subtotal),
                      "domains_minus_total_printed":float(subtotal-total),
                      "outside_worst_rounding_band_0.065":abs(subtotal-total)>D(".065"),
                      "integer_score_sum":s_total,"sum_of_integer_domain_sums":sum(s_by_domain),
                      "integer_difference":sum(s_by_domain)-s_total,
                      "integer_difference_using_only_original_10":sum(s_by_domain[:-2])-s_total})
possible_ns=[]
for n in range(2,roc["n"][2]+1):
    for s in sums_for(n,D("1.60")):
        q=max(dp[n][s])
        possible_ns.append(dict(n=n, sum_score=s, max_sum_of_squares=q, max_sample_sd=rnd(sqrt(summ(n,s,q)),6)))
limits={"full_n_continuous_sd_upper_with_rounding":rnd(sqrt(D(20)/19*D("1.605")*(12-D("1.605"))),6),
        "printed_sd_bottom_4.675":4.675,"all_discrete_possibilities":possible_ns,
        "largest_sample_sd_over_possible_n":max(y["max_sample_sd"] for y in possible_ns)}
recovered=[rnd(100*(D(roc["matrix"][0][k][0])-D(roc["matrix"][1][k][0]))/D(roc["matrix"][0][k][0]),5) for k in (1,0,2)]
assert [round(z,1) for z in recovered]==[float(x) for x in roc["guideline_percent"]]

def fish_exact(ns,xs):
    total=sum(xs)
    denom=comb(sum(ns),total)
    observed=1
    for n,x in zip(ns,xs): observed*=comb(n,x)
    numerator=0
    for xs0 in product(*(range(n+1) for n in ns[:-1])):
        last=total-sum(xs0)
        if last<0 or last>ns[-1]:continue
        w=comb(ns[-1],last)
        for n,m in zip(ns[:-1],xs0): w*=comb(n,m)
        if w<=observed:numerator+=w
    return numerator/denom

P=J["patel"]
patel={}
for dur,rows in P['table2_numerator_denominator_by_severity'].items():
    vals=[]
    for published,cont,stop in rows:
        assert [sum(b for a,b in yy) for yy in (cont,stop)]==P["treatment_arm_denoms"]
        assert [sum(a for a,b in yy) for yy in (cont,stop)]==P["event_totals"]
        counts=[(a+c,b+d)for (a,b),(c,d) in zip(cont,stop)]
        n=[b for a,b in counts]; x=[a for a,b in counts]
        p=fish_exact(n,x)
        index=[]
        for lab,values in P["table1_data"][dur].items():
            decimals=3 if values[-1]<D(".01") else 2
            seq=[sum(n[1:]),round(ratio_pct(sum(n[1:]),sum(n)),1)]+[round(ratio_pct(a,b),1) for a,b in counts]+[round(p,decimals)]
            if seq==[float(z) for z in values]:index.append(lab)
        row={"table2_label":published,"table1_matching_label":index,
             "pooled_by_severity_relapses_n":[list(pair)for pair in counts],
             "p_Fisher_3_categories":round(p,9),
             "p_Fisher_binary":round(fish_exact([n[0],sum(n[1:])],[x[0],sum(x[1:])]),9)}
        vals.append(row)
        expected={"sleep":"appetite","appetite":"sleep"}.get(published,published)
        assert index==[expected],row
    patel[dur]=vals

da=J["ADAD"]
rel=[]
for (a,N,b,M) in ((da["period1_events"][2],da["randomized"][2],sum(da["period1_events"][:2]),sum(da["randomized"][:2])),
                    (da["period2_events"][1],da["period2_selected"][1],da["period2_events"][0],da["period2_selected"][0])):
    c,d=N-a,M-b
    chi=(N+M)*(a*d-b*c)**2/(N*M*(a+b)*(c+d))
    rel.append(dict(stop_pct=rnd(ratio_pct(a,N),6),continue_pct=rnd(ratio_pct(b,M),6),
                    crude_RR=rnd((a/N)/(b/M)),crude_Fisher_two_sided=rnd(fish_exact([N,M],[a,b])),
                    crude_Pearson_chi_square=rnd(chi),crude_Pearson_two_sided=rnd(erfc(sqrt(chi/2)))))
assert sum(da["corrected_first_placebo_clinical_relapses_and_counted_death"])==da["period1_events"][2]
V=J["vigen"]
def ci_triplet(q):
    x,a,b=q
    mid=(a+b)/2
    return [float(x),float(a),float(b),float(mid),float(abs(mid-x)),abs(mid-x)<=D(".01")]
vr={"table3_active":ci_triplet(V["active"]),"placebo":ci_triplet(V["placebo"]),
    "comparison_active_minus_placebo":float(V["active"][0]-V["placebo"][0]),
    "same_table_controls":[ci_triplet(t) for t in V["controls"]],
    "hypothetical_upper_sign_flip_center":float((V["active"][1]-V["active"][2])/2)}
assert not vr["table3_active"][-1] and vr["placebo"][-1] and all(t[-1] for t in vr["same_table_controls"])
assert len([x for x in means if x["outside_worst_rounding_band_0.065"]])==5
assert all(x["integer_difference"] for x in means)
assert len([x for x in means if x["integer_difference_using_only_original_10"]])==5
assert len([x for x in moments if not x["compatible_Q"]])==10
assert limits["largest_sample_sd_over_possible_n"]<4.675
assert [x["n"] for x in limits["all_discrete_possibilities"]]==[5,10,15,20]
assert rel[0]["crude_Fisher_two_sided"] > float(P["reported_overall_P_less_than"])
f_hall=next(x["p_Fisher_3_categories"] for x in patel["baseline"] if x["table2_label"]=="hallucination")
print(json.dumps({"Rocca":{"reported_pct_from_printed_total":recovered,"aggregate_closure":means,
     "joint_mean_SD_compatible_n":len([x for x in moments if x["compatible_Q"]]),
     "joint_mean_SD_incompatible_cells":[x for x in moments if not x["compatible_Q"]],
     "appetite_maximum":limits},"Patel":{"reciprocal_rows_and_controls":patel,"baseline_hallucination_P_times_12":round(f_hall*12,8),
     "example_week16_absence_vs_present_RR":round((43/90)/(4/20),8)},
     "ADAD":{"crude_only":rel,"published_MH":[float(x) for x in da["p_MH"]],
             "published_Cox":[float(x) for x in da["p_Cox"]]},
     "Vigen":vr}, indent=2,ensure_ascii=False))
