#!/usr/bin/env python3
"""Reproduce the two published-cohort checks using aggregate data only."""
import json
from fractions import Fraction as F
from pathlib import Path

d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
du=d["du_2024"]
liao=d["liao_2023"]
z=F("1.959963984540054")

def interval(v, scale):
    return (F(2*v-1,2*scale),F(2*v+1,2*scale))

def round_grid(v, n, scale=10000):
    return [k for k in range(n+1) if abs(2*scale*k-2*v*n) <= n]

def trunc_grid(v, n):
    return [k for k in range(n+1) if v*n <= 10000*k < (v+1)*n]

def min_grid(v, f):
    for n in range(1,10001):
        hits=f(v,n)
        if hits:
            return {"numerators":hits,"denominator":n}
    raise RuntimeError("grid search exhausted")

def nearest(v,n):
    dist=min(abs(F(k,n)-F(v,10000)) for k in range(n+1))
    return [{"numerator":k,"denominator":n,"percentage":round(100*k/n,8)}
            for k in range(n+1) if abs(F(k,n)-F(v,10000))==dist]

def pp(x):
    return [round(float(t),10) for t in x]

def wald_witness(pt,se,low,high):
    al,ah=interval(pt,1000)
    sl,sh=interval(se,1000)
    ll,lh=interval(low,1000)
    hl,hh=interval(high,1000)
    # Constraints on (A, SE) as halfplanes, allowing clipped upper endpoint.
    c=[
        (1,0,ah),(-1,0,-al),(0,1,sh),(0,-1,-sl),
        (1,-z,lh),(-1,z,-ll),(-1,-z,-hl)]
    if high<1000:
        c.append((1,z,hh))
    vertices=set()
    for i,(a,b,e) in enumerate(c):
        for u,v,w in c[:i]:
            det=a*v-b*u
            if not det:
                continue
            (a_,s_)=(F(e*v-b*w)/det,F(a*w-e*u)/det)
            if all(u_*a_+v_*s_<=w_ for u_,v_,w_ in c):
                vertices.add((a_,s_))
    if not vertices:
        return None
    n=len(vertices)
    a,s=(sum(x[i] for x in vertices)/n for i in range(2))
    return pp((a,s,max(0,a-z*s),min(1,a+z*s)))

by_dir={}
by_trunc={}
positive,negative=du["published_class_recurrence_pp"]
N=du["published_total"]
for label,p,n in (("recurrence_positive",positive,negative),("PP_positive",negative,positive)):
    by_dir[label]={name:[round_grid(se,p),round_grid(sp,n)]
                   for name,_,_,_,_,se,sp in du["table_3"]}
    by_trunc[label]={name:[trunc_grid(se,p),trunc_grid(sp,n)]
                     for name,_,_,_,_,se,sp in du["table_3"]}

_,A,SE,L,H,sev,spv=du["table_3"][-1]
minimum=[min_grid(v,round_grid) for v in (sev,spv)]
amin,amax=interval(A,1000)
smin,smax=interval(SE,1000)
wald_low_bounds=pp((max(0,amin-z*smax),max(0,amax-z*smin)))
wald_hi_bounds=pp((min(1,amin+z*smin),min(1,amax+z*smax)))
w={name:wald_witness(A0,s,lo,hi) for name,A0,s,lo,hi,_,_ in du["table_3"]}
num_pair=positive*negative
def hits_auc(v, twice):
    den=num_pair*(2 if twice else 1)
    return round_grid(v,den,1000)

def icc_distance(pt,low,hi):
    (p0,p1),(l0,l1),(h0,h1)=map(lambda b:interval(b,1000),(pt,low,hi))
    return max(F(0),l0-p1,p0-h1)

I={lab:round(float(icc_distance(pt,lo,hi)),10)
   for lab,pt,lo,hi in liao["ICC_milli"]}
assert positive+negative == N
assert sum(t["denominator"] for t in minimum) == 272
assert all(not hits for table in by_dir.values() for pair in table.values() for hits in pair)
assert w["combined"] is None and all(w[name] is not None for name, *_ in du["table_3"][:-1])
assert I["D*"] == 0.139 and all(v==0 for k,v in I.items() if k!="D*")

out = {
  "du_joint": {
      "largest_allowed_single_class_n": N,
      "Se_Sp_unique_first_denominator_witnesses_at_nearest_rounding": minimum,
      "Se_Sp_minimum_combined_n":sum(k["denominator"] for k in minimum),
      "Se_Sp_truncation_first_denominator_witnesses":[min_grid(v,trunc_grid) for v in (sev,spv)],
      "Se_Sp_closest_at_printed_recurrence_positive_margins":[nearest(sev,positive),nearest(spv,negative)],
      "AUC_clipped_Wald_print_rounding_allowed_bound_endpoints":[wald_low_bounds,wald_hi_bounds],
      "AUC_grid_pair_denominator":num_pair,
      "AUC_rounded_988_rank_numerators_no_ties":hits_auc(A,False),
      "AUC_rounded_988_twice_rank_numerators_with_half_ties":hits_auc(A,True)
  },
  "du_table3":{
      "threshold_rates_count_rounding_solutions_at_printed_margins":by_dir,
      "threshold_rates_count_truncation_solutions_at_printed_margins":by_trunc,
      "Wald_joint_witnesses":w
  },
  "liao_ICC":{
      "point_interval_minimal_gap_after_rounding":I,
      "D_star_label_in_methods_for_printed_estimate":"poor",
      "D_star_label_in_methods_for_entire_printed_interval":"fair",
      "number_of_six_coherent_after_rounding":sum(v==0 for v in I.values()),
      "source_and_CN_citation_alpha_AUC_same":liao["AUC_source_and_CN_review_alpha_milli"][0] == liao["AUC_source_and_CN_review_alpha_milli"][1]
  }
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
