#!/usr/bin/env python3
"""Aggregate paper consistency checks (no external dependencies or data links)."""
import itertools as it
import json, math
from decimal import Decimal as D
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

V=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
def f9(a): return round(float(a),9)
def halfpct(x): return (Q(str(x))-Q(1,20),Q(str(x))+Q(1,20))
def percentages(r): return {f9(100*x) for x in r}
@lru_cache(None)
def km_values(n):
    """One first event per participant, no delayed entry, no weights.
    A tied drop d/r telescopes into d successive factors at r,...,r-d+1.
    All right censoring patterns are represented by descending subsets."""
    values={Q(1):()}
    for rr in range(n,0,-1):
        step={p*Q(rr-1,rr):t+(rr,) for p,t in values.items()}
        values.update((p,t) for p,t in step.items() if p not in values)
    return values
A=V["chen_stratified"]
res={}; ar=[]
for row in A["table3"]:
    n=row["n"]
    values=km_values(n)
    rec={"n":n,"label":row["label"],"distinct_values":len(values)}
    for end in ("os","pfs"):
        x=Q(str(row[end]))
        lo,hi=halfpct(row[end])
        hit=[q for q in values if lo<=100*q<=hi]
        p=min(values,key=lambda k:(abs(100*k-x),k))
        rec[end]={"printed":float(x),"solutions":len(hit),"closest_percent":f9(p*100),"one_closest_risk_set_sequence":values[p],
                  "nearest_gap_pp":f9(abs(100*p-x))}
    ar.append(rec)
res["chen_table3"]={"subgroup_results":ar,"compatible_all":sum(item[e]["solutions"]>0 for item in ar for e in ("os","pfs")),
 "n7_first_event_ceiling_pct":f9(Q(6,7)*100)}
ns=[r["n"] for r in A["table3"]]; n=sum(ns)
for j,end in enumerate(("os","pfs")):
    m=[r[end] for r in A["table3"]]
    disp=[r["plus_minus"][j] for r in A["table3"]]
    bss=lambda radius:sum(ns[i]*ns[k]*(abs(m[i]-m[k])+radius)**2/n for i,k in it.combinations(range(4),2))
    def fcalc(b,e,s):
        return (b/3)/(sum((q-1)*v*(u+s)**2 for q,v,u in zip(ns,e,disp))/28)
    b=bss(0)
    res["chen_table3"][end+"_ordinary_F_if_displayed_SD"]={
      "rounded_means":f9(sum(x*q for x,q in zip(m,ns))/n),
      "computed":f9(fcalc(b,[1]*4,0)), "round_envelope":[f9(fcalc(bss(-.1),[1]*4,.05)),f9(fcalc(bss(.1),[1]*4,-.05))],
      "computed_if_SE":f9(fcalc(b,ns,0)), "published_F":A["guards"]["f_printed"][j]}

def dist_chi(x,df):
    a=x/2
    if df%2: cur=.5; p=math.erfc(math.sqrt(a))
    else: cur=1; p=math.exp(-a)
    while cur<df/2:
        p+=math.exp(cur*math.log(a)-a-math.lgamma(cur+1)) if a else 0
        cur+=1
    return p
def contingency(mat):
    rows=[sum(r) for r in mat]; cols=[sum(c) for c in zip(*mat)]; nn=sum(rows); df=(len(rows)-1)*(len(cols)-1)
    chi=g=0
    for i,row in enumerate(mat):
        for j,k in enumerate(row):
            E=rows[i]*cols[j]/nn
            chi+=(k-E)**2/E
            if k: g+=2*k*math.log(k/E)
    return rows,cols,{"df":df,"pearson":f9(chi),"pearson_p":f9(dist_chi(chi,df)),"g2":f9(g),"g2_p":f9(dist_chi(g,df))}
def allocations(m,cs):
    if len(cs)==1:
        if 0<=m<=cs[0]: yield (m,)
        return
    for k in range(max(0,m-sum(cs[1:])),min(m,cs[0])+1):
        for a in allocations(m-k,cs[1:]): yield (k,)+a
def gen_p_tables(rows,cols):
    if len(rows)==1:
        if sum(cols)==rows[0] and min(cols)>=0: yield (tuple(cols),)
        return
    for a in allocations(rows[0],cols):
        diff=tuple(h-k for h,k in zip(cols,a))
        for t in gen_p_tables(rows[1:],diff): yield (a,)+t
def mweight(mat):
    w=1
    for row in mat:
        s=sum(row)
        for x in row:
            w*=math.comb(s,x)
            s-=x
    return w
def from_alive(alive,n):
    return [[a,b-a] for a,b in zip(alive,n)]
def ctl(mat):
    rows,cols,o=contingency(mat)
    base=mweight(mat)
    ws=[mweight(g) for g in gen_p_tables(rows,cols)]
    tail=sum(w for w in ws if w<=base)
    o.update({"exact_non_asymptotic_two_sided":f9(Q(tail,sum(ws))),"exact_fraction":str(Q(tail,sum(ws))),"table_count":len(ws)})
    return o
B=V["chen_individualized"]
co=[]
for entry in B["table3"]+B["table4"]:
    mat=entry.get("cells") or from_alive(entry["alive"],entry["n"])
    z=ctl(mat)
    z.update({"name":entry["name"],"print_chi2":entry["chi2"],"print_p":entry["p"]})
    z["p_matches_rounded"]=abs(z["exact_non_asymptotic_two_sided"]-entry["p"])<.0005
    z["pearson_stat_matches_rounded"]=abs(z["pearson"]-entry["chi2"])<.0005
    co.append(z)
res["chen_other_paper"]={"overall_from_table4":[f9(100*sum(e["alive"])/sum(e["n"])) for e in B["table4"]],
 "exact_controls":co,"low_vs_high_fixed_count_3yr":ctl(from_alive([9,10],[9,11])),
 "low_vs_high_fixed_count_5yr":ctl(from_alive([9,7],[9,11]))}
assert all(z["p_matches_rounded"] and not z["pearson_stat_matches_rounded"] for z in co)
assert res["chen_table3"]["compatible_all"]==0

C=V["liu_frontiers_new_fields"]
lf={"baseline_print":[]}
for row in C["base"]:
    _,_,o=contingency(row["data"])
    o.update({"name":row["name"],"printed_p":row["p"],"significance_under_plain_pearson":o["pearson_p"]<.05})
    lf["baseline_print"].append(o)
labels=list(C["recurrent_multivariable_table"])
swap={k:[i for i,v in C["recurrent_multivariable_table"].items() if v[:3]==C["recurrent_multivariable_text"][k]] for k in labels}
assert all(swap[k]==[z for z in labels if z!=k] for k in labels)
lf["prose_to_table_triplet_matches"]=swap

def band(x):
    q=D(x)
    step=D(1).scaleb(q.as_tuple().exponent)/2
    return float(q-step),float(q+step)
zcrit=1.959963984540054
def wald(hr,l,u):
    se=math.log(u/l)/(2*zcrit)
    center=math.sqrt(l*u)
    p=math.erfc(abs(math.log(hr)/se)/math.sqrt(2))
    pcenter=math.erfc(abs(math.log(center)/se)/math.sqrt(2))
    return se,center,p,pcenter
lf["conditional_chr6p"]={}
for k,vals in C["chr6p_table2_1"].items():
    h,l,u,p=vals
    bounds=list(it.product(*map(band,(h,l,u))))
    fits=[wald(*b) for b in bounds]
    se,center,p_hr,p_ctr=wald(*map(float,(h,l,u)))
    lf["conditional_chr6p"][k]={"printed_hr":float(h),"printed_p":float(p), "geometric_midpoint":f9(center),"CI_implied_se":f9(se),
       "p_using_printed_hr_and_CI":f9(p_hr),"p_using_midpoint_and_CI":f9(p_ctr),
       "midpoint_rounded_envelope":[f9(min(t[1] for t in fits)),f9(max(t[1] for t in fits))],
       "p_at_printed_hr_round_envelope":[f9(min(t[2] for t in fits)),f9(max(t[2] for t in fits))],
       "p_at_center_round_envelope":[f9(min(t[3] for t in fits)),f9(max(t[3] for t in fits))]}
j=C["cited_jakacki"]
lf["jakacki_minmax_match"]=[[min(c),max(c)] for c in zip(*j["rates_original"])]==j["rates_reused_as_ranges"]
res["liu_new_fields"]=lf
print(json.dumps(res,ensure_ascii=False,indent=2))
