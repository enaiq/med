"""Integer and exact-binomial checks of published study aggregates only."""
import json
from fractions import Fraction
from math import comb
from pathlib import Path

E = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
D = E["data"]
Z, U, A, R = (D[k] for k in ["zhao", "du", "aza", "preview_2024"])


def rate(k, n):
    return 100*k/n


def compatible(k, n, pct, digits=0):
    center = Fraction(str(pct))
    half = Fraction(1, 2 * 10**digits)
    return center - half <= Fraction(100*k,n) < center + half


def counts(n, pct, digits=0):
    return [k for k in range(n+1) if compatible(k,n,pct,digits)]


def denominators(k, pct, digits=0):
    """All integer denominators, with a finite upper bound implied by a positive rate."""
    center = Fraction(str(pct))
    half = Fraction(1, 2 * 10**digits)
    assert k > 0 and center > half
    cap = int(Fraction(100*k,1)/(center-half))
    return {n for n in range(k,cap+1) if compatible(k,n,pct,digits)}


def cdf(k,n,p):
    return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(k+1))


def cdf_root(k,n,a):
    lo,hi=0.0,1.0
    for _ in range(65):
        m=(lo+hi)/2
        if cdf(k,n,m)>a:
            lo=m
        else:
            hi=m
    return (lo+hi)/2


assert Z["fas"] == Z["safety_declared"] == U["n"] == 72
H=Z["du_col_table2"]
I=U["investigator_iwg2000"]
S0=U["sponsor_iwg2000"]
S6=U["sponsor_iwg2006"]
assert H["cr"]+H["pr"]==H["cr_pr"]==9
assert H["cr"]+H["pr"]+H["sd"]==77>H["n"]
assert [counts(72,I[key]) for key in ("cr_pct","pr_pct","sd_pct","cr_pr_sd_pct")]==[[5],[4],[42],[51]]
assert H["sd"]==S0["sd"]
assert S0["cr"]+S0["pr"]+S0["sd"]==S6["cr"]+S6["pr"]+S6["sd"]==69
assert H["hi"]==counts(72,I["sd_pct"])[0] and [S0["hi"],S6["hi"]]==[38,31]
print("Zhao Table 2 Du column: 5+4+68=77, printed combined 51; reconstructed "
      "investigator 5+4+42=51; sponsor IWG2000 1+0+68=69; sponsor HI 38 vs 31 "
      "across versions. 42 is the reconstructed investigator SD count only.")

for table_name,dp in (("own_table4",0),("own_table5",1)):
    T=Z[table_name]
    c=[denominators(row["k"],row["pct"],dp) for row in T["rows"]]
    assert set.intersection(*c)=={76}
    if table_name=="own_table4":
        assert all(not compatible(row["k"],T["printed_n"],row["pct"],dp) for row in T["rows"])
    print(f"Zhao {table_name}: field denominator candidates {[sorted(x) for x in c]}, "
          f"unique common N=76 (display only).")

assert Z["aza_table4_head"]==179 and U["aza_table3_head"]==A["azacitidine_safety"]==175
hist=[]
for row in A["safety_3_4"]:
    k=row["k"]
    c=denominators(k,row["pct_cn_du"])
    hist.append(c)
    assert 175 not in c and 179 not in c
    assert compatible(k,175,row["pct_dailymed"],1)
    print(f"AZA-001 {row['label']}: copied count {k}, historical percentage candidate "
          f"denominators {sorted(c)}, DailyMed {k}/175={rate(k,175):.6f}%.")
assert hist==[{117,118},{120},{42}]
assert set.intersection(*hist)==set()

for key in ["rbc","plt"]:
    k,n=U["ti"][key]
    assert Z["historical_du_transfusion"][key]==[k,n]
    z_k,z_n=Z["own_transfusion"][key]
    lo,hi=cdf_root(k-1,n,.975),cdf_root(k,n,.025)
    print(f"Du {key}: {k}/{n}={rate(k,n):.6f}%, exact95 [{100*lo:.6f}%,"
          f"{100*hi:.6f}%]; Zhao own {z_k}/{z_n}={rate(z_k,z_n):.6f}%.")
assert sum(U["ti"]["plt"][1:]+U["ti"]["baseline_non_dependent"][1:])==72

assert A["randomized_itt"]==[179,179]
for j,n in enumerate(A["randomized_itt"]):
    i,r=A["investigator"],A["irc"]
    assert i["cr"][j]+i["pr"][j]==i["cr_pr_list"][j]
    assert i["cr_pr_list"][j]+i["sd"][j]==i["cr_pr_sd_list"][j]
    assert r["cr_pr_list"][j]+r["sd"][j]==r["cr_pr_sd_list"][j]
    k,n_hi=A["hi"][j]
    print(f"AZA-001 arm {j+1}: HI {k}/{n_hi}={rate(k,n_hi):.6f}%, investigator "
          f"CR+PR {rate(i['cr_pr_list'][j],n):.6f}%, investigator CR+PR+SD "
          f"{rate(i['cr_pr_sd_list'][j],n):.6f}%, IRC CR+PR "
          f"{rate(r['cr_pr_list'][j],n):.6f}%.")
assert compatible(*A["hi"][0],R["intro_efficacy_percent"])
assert U["median_os_all_months"]>R["later_range_months"][1]

assert round(A["os"]["medians"][0],1)==R["intro_os_months"]
assert A["transformation_alone_ema"]["strat_hr"][-1]>1
assert A["transformation_or_death"]["ci"][-1]<1
print("PASS")
