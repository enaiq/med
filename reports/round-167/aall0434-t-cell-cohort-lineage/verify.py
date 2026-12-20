#!/usr/bin/env python3
"""Reproduce printed trial scope signatures and Fisher exact checks from aggregate sources."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

d=json.loads(Path(__file__).with_name("source-values.json").read_text())
cn=d["guangzhou"]; p=d["aall0434"]; f=d["aall1231"]; t=d["hangzhou"]; c=d["ningde"]
h,m,w,a=(p[k] for k in ["hayashi","dunsmore","winter","asco2018"])
signature=lambda e: tuple(e["efs_plusminus"]+e["os_plusminus"])
assert h["year"]==cn["reference_aall0434_year"] and signature(cn)==signature(h)
assert cn["literal_aall0434_label"]!=h["disease"]
assert len([i for i,j in zip(signature(cn),signature(m)) if i==j])==0
assert f["year"]==cn["reference_aall1231_year"]
assert f["tall_efs_plusminus"]==cn["ref_aall1231_efs_plusminus"] and f["tall_os_plusminus"]==cn["ref_aall1231_os_plusminus"]
assert h["estimate_n"]+m["n"]==f["historical_compared_aall0434_n"]==1844
assert sum(m["randomized"])==sum(a["randomized"])==659
assert m["randomized"]==a["randomized"] and a["year"]==4 and m["year"]==5
assert sum(w["randomized"])==1031 and f["tall_n"]+f["tll_n"]==f["n"]
assert [m["dfs_rates"],m["cns_rates"],m["dfs_p"],m["cns_p"]]==[t["ref1_dfs_rates"],t["ref1_cns_rates"],t["ref1_dfs_p"],t["ref1_cns_p"]]
num,den,pct=f["induction_response_tll"]
q=100*F(num,den)
assert den-num==f["induction_nonresponse_count"]==2
assert F(9895,100)<=q<F(9905,100) and q<F("99.85")

def fisher(n1,n2,s1,s2):
    N=n1+n2
    S=s1+s2
    lo=max(0,S-n2)
    hi=min(S,n1)
    mass=lambda k:comb(n1,k)*comb(n2,S-k)
    p0=mass(s1)
    Z=comb(N,S)
    return (sum((F(mass(k),Z) for k in range(lo,hi+1) if mass(k)<=p0),F(0)),
            min(sum((F(mass(k),Z) for k in range(lo,s1+1)),F(0)),
                sum((F(mass(k),Z) for k in range(s1,hi+1)),F(0))))

g=c["groups"]; items=[]
assert sum(x[1] for x in g)==c["n"] and all(x[2]+x[3]==x[4] for x in g)
for row,printrow in zip(g,c["printed_percentages"]):
    assert all(abs(F(str(v))-100*F(x,row[1]))<=F(".05") for x,v in zip(row[2:],printrow))
for i,j,ps in c["comparisons"]:
    for qx,tag in enumerate(c["fields"]):
        s1,s2=g[i][qx+2],g[j][qx+2]
        n1,n2=g[i][1],g[j][1]
        p_exact,p_min=fisher(n1,n2,s1,s2)
        ink=F(str(ps[qx])); last=F(".0005")
        assert p_min>ink+last and p_exact>ink+last
        items.append(dict(groups=g[i][0]+g[j][0],endpoint=tag,
            counts=[[s1,n1],[s2,n2]],printed_p=float(ink),fisher_two_sided=float(p_exact),
            smallest_one_sided=float(p_min)))
assert len(items)==9
r={
 "cohort": {"guangzhou_aall0434_position_matches_to_tll":4,
 "guangzhou_aall0434_position_matches_to_five_year_tall":0,
 "aall0434_tll_enrolled_evaluable":[h["entered"],h["estimate_n"]],
 "aall0434_tall_evaluable":m["n"],"aall0434_mtx_randomized":sum(w["randomized"]),
 "aall0434_nelarabine_randomized":sum(m["randomized"]),
 "historical_comparison_population_sum":h["estimate_n"]+m["n"],
 "aall0434_nelarabine_dfs_difference_pp_by_year":[
 [row["year"],float(F(str(row["dfs_rates"][0]))-F(str(row["dfs_rates"][1])))] for row in [a,m]],
 "aall1231_tll_induction_percent_recomputed":float(q),
 "aall1231_tll_induction_percent_printed":pct},
 "ningde_table2":{"stable_percent_cells":12,"two_sided_fisher_matches":0,
 "lower_one_sided_matches":0,"details":items},"status":"PASS"}
print(json.dumps(r,ensure_ascii=False,indent=2))
