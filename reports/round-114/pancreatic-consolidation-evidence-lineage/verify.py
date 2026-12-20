#!/usr/bin/env python3
"""Offline verification of the published aggregates recorded in evidence.json."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from math import comb, erfc, exp, sqrt
from pathlib import Path
import json

d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

def rounded(x, places=0):
    x = x if isinstance(x, Decimal) else Decimal(str(x))
    return x.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)

def pct(x, n):
    return Decimal(100) * x / n

def two_sided_fisher(count, n):
    x, y = count
    n1, n2 = n
    m = x + y
    # Common normalization cancels in ranking; exact integer comparison of hypergeometric weight.
    terms = {i: comb(n1, i)*comb(n2, m-i) for i in range(max(0,m-n2),min(n1,m)+1)}
    return Fraction(sum(t for t in terms.values() if t <= terms[x]), comb(n1+n2,m))

def pearson(table, yates=False):
    rs = [sum(r) for r in table]
    cs = [sum(c) for c in zip(*table)]
    total = sum(rs)
    return sum((max(0, abs(o - e) - 0.5) if yates else o - e)**2/e
               for row,n in zip(table,rs)
               for o,e in zip(row,(n*t/total for t in cs)))

co = d["conko_asco"]
print("CONKO-007 2022: row, published P, Fisher(all randomized), Fisher(operated)")
for row in co["rows"]:
    na, nb = co["n_randomized"], co["n_surgery"]
    if row["row"] == "Surgery":
        ns = [float(two_sided_fisher(row["count"], na)), None]
    else:
        ns = [float(two_sided_fisher(row["count"], n)) for n in [na,nb]]
    obs = Decimal(row["print_p"])
    places = -obs.as_tuple().exponent
    matches = [x for x,p in zip(["n_randomized","n_surgery"],ns) if p is not None and rounded(p,places)==obs]
    assert matches == [row["matching_denominator"]], (row["row"], matches)
    for x,n,pct_obs in zip(row["count"],na,row["print_pct"]):
        assert (x==0 if pct_obs is None else rounded(pct(x,n),1)==Decimal(str(pct_obs)))
    print(row["row"], str(obs), *(f"{p:.9f}" if p is not None else "-" for p in ns))
assert [x+y for x,y in zip(co["rows"][0]["count"],co["rows"][1]["count"])] == co["rows"][4]["count"]

cf=d["conko_final"]
assert sum(cf["n_randomized"]) == 336 and sum(co["n_randomized"]) == 335
assert cf["induction_folfirinox"] + cf["induction_gem"] == cf["induction_started"] == 495
for k,n,e in [("r0_randomized",cf["n_randomized"],cf["r0"]),
              ("r0_surgery",cf["n_surgery"],cf["r0"]),
              ("surgery",cf["n_randomized"],cf["n_surgery"])]:
    p=float(two_sided_fisher(e,n))
    obs=Decimal(cf["print_p"][k])
    assert rounded(p,-obs.as_tuple().exponent)==obs
    print("CONKO-007 2025", k, f"{p:.9f}")

ci = d["conko_interim"]
vb,va=sum(ci["before_ballots"]),sum(ci["after_ballots"])
after=ci["after_ballots"][0]
assert vb==113 and va==58
assert rounded(pct(after,ci["after_denominator_abstract"]),1)==Decimal("35.4")
assert rounded(pct(after,va),1)==Decimal("29.3")
minimum=ci["after_patients"]*ci["minimum_per_patient_caption"]
print("Review decisions:", f"{after}/{ci['after_denominator_abstract']}", f"{after}/{va}",
      "percentage-point difference", f"{pct(after,48)-pct(after,va):.6f}", "caption minimum", minimum)
assert minimum==72 and minimum-va==14
q=ci["exploration"]+ci["r1_r2_rx_resection"]
assert q==11 and q+ci["r0"]==ci["surgery"]
assert rounded(pct(q,ci["enrolled"]),1)==Decimal("6.1")
assert rounded(pct(q,ci["randomized"]),1)==Decimal("8.7")
print("Exploration + R1/R2/Rx:", f"{pct(q,ci['randomized']):.6f}%", f"{pct(q,ci['enrolled']):.6f}%")

lap=d["lap07"]
assert sum(lap["first_ct_groups"])==lap["first_randomized"]
assert sum(lap["second_randomized"])+lap["first_randomized_no_second"]==lap["first_randomized"]
assert lap["first_randomized"]-lap["recorded_progression_before_second"]==340
assert lap["enrolled"]-sum(lap["second_randomized"])==180
pg=lap["progression_total"]
local,met=lap["locoregional"],lap["metastatic"]
solutions=[]
for crt in range(1,lap["second_randomized"][0]+1):
    ct=pg-crt
    if not 1 <= ct <= lap["second_randomized"][1]:
        continue
    grp=[crt,ct]
    if all(rounded(pct(k,n))==obs for vec,ps in [(local,lap["print_local_pct"]),(met,lap["print_metastatic_pct"])]
           for k,n,obs in zip(vec,grp,ps)):
        solutions.append(grp)
assert solutions==[[111,125]]
grp=solutions[0]
unknown=[n-x-y for n,x,y in zip(grp,local,met)]
assert sum(unknown)==lap["unknown_progression_total"]
tab3=[list(x) for x in zip(local,met,unknown)]
tab2=[[a,n-a] for a,n in zip(local,grp)]
assert all(v>=0 for row in tab3 for v in row)
p_pearson=exp(-pearson(tab3)/2)
p_yates=erfc(sqrt(pearson(tab2,True)/2))
p_fisher=float(two_sided_fisher(local,grp))
assert rounded(p_pearson,2)==Decimal(str(lap["body_progression_p"]))
assert rounded(p_yates,2)==Decimal(str(lap["abstract_local_p"]))
print("LAP07 progression rows CRT/CT:", tab3,
      "2x3 Pearson",f"{p_pearson:.9f}", "2x2 Yates", f"{p_yates:.9f}",
      "2x2 Fisher",f"{p_fisher:.9f}")
for xs in [grp,lap["second_randomized"]]:
    print("Known local events per denominator:", *(f"{pct(x,n):.6f}%" for x,n in zip(local,xs)))

assert sum(lap["table1_gem_grade"])==lap["table1_gem_n"]
poor=lap["table1_gem_grade"][2]
printed=Decimal(str(lap["table1_gem_poor_pct"]))
assert rounded(pct(poor,lap["table1_gem_n"]),1)==Decimal("8.1")
# Every possible denominator must be in the rounding interval; its real bounds straddle no integer.
nmin=Decimal(100)*poor/(printed+Decimal("0.05"))
nmax=Decimal(100)*poor/(printed-Decimal("0.05"))
assert not [x for x in range(int(nmin),int(nmax)+2) if rounded(pct(poor,x),1)==printed]
crt_n,ct_n=lap["second_randomized"]
ns=lap["table1_crt_nodes"]
assert sum(ns)==crt_n
calc=[rounded(pct(x,crt_n),1) for x in ns]
assert calc==list(map(Decimal,["57.9","40.6","1.5"]))
assert [rounded(pct(x,ct_n),1) for x in ns[:2]]==[Decimal(str(v)) for v in lap["table1_crt_node_pct"][:2]]
assert rounded(pct(lap["table1_second_ct_who_ps1"],ct_n),1)==Decimal(str(lap["table1_second_ct_who_ps1_print_pct"]))
print("LAP07 Table 1 printed vs correct-arm nodes:", lap["table1_crt_node_pct"], list(map(str,calc)))
print("All assertions passed.")
