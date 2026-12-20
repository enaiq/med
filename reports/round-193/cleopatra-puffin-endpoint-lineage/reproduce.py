"""Offline checks of public trial-level results only; Python standard library."""
import json
from math import erfc, log, sqrt
from pathlib import Path
from fractions import Fraction
from statistics import NormalDist

E = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
C, P = E["cleopatra"], E["puffin"]


def rate(k, n):
    return 100*k/n


def candidates(n, pct, dp=1):
    q = Fraction(str(pct))
    h = Fraction(1, 2 * 10**dp)
    return [k for k in range(n+1) if q-h <= Fraction(100*k,n) < q+h]


def compare_rounds(counts, n, percentages):
    return [candidates(d, p) == [k] for k,d,p in zip(counts,n,percentages)]


OS15=C["prespecified_os_2015"]
assert OS15["csco_ci_mo"][1][1] == OS15["ci_mo"][0][0] == 49.3
assert OS15["ci_mo"][1] == [35.8,48.3]
assert OS15["csco_ci_mo"][1][1] - OS15["ci_mo"][1][1] == 1.0
print("CLEOPATRA printed 2015 control CI upper 49.3 vs original/EMA 48.3; 49.3 is trial arm lower.")
assert sum(C["randomized"])==808
assert sum(C["terminal_safety_as_reported"])==804
assert sum(OS15["deaths"])==389
assert sum(C["os_end_descriptive_2020"]["deaths"])==515
assert round(OS15["medians_mo"][0]-OS15["medians_mo"][1],1)==15.7
assert round(C["os_end_descriptive_2020"]["medians_mo"][0]-C["os_end_descriptive_2020"]["medians_mo"][1],1)==16.3
print("CLEOPATRA 389 vs 515 total OS events; distinct median increments 15.7 vs 16.3 months.")
med=C["primary_pfs_irf"]["medians_mo"]
assert round(med[0]-med[1],1)==6.1
assert C["pfs_investigator_2015"]["increment_mo"]==6.3
base=C["primary_pfs_irf"]["hr"]
threshold=1-(1-base)*P["initial"]["target_relative_retention"]
assert abs(threshold-P["initial"]["target_consistency_hr"])<1e-12
print(f"Bridge HR reference retaining half of the CLEOPATRA hazard reduction: {threshold:.2f}.")

ITT=P["randomized_itt"]
SAFE=P["actually_treated_safety"]
A=P["initial"]
F=P["final"]
assert ITT==[122,121] and SAFE==[122,120]
assert sum(ITT)==243 and sum(SAFE)==242
assert compare_rounds(A["count_pfs"],ITT,A["published_pfs_pct"])==[True,True]
assert compare_rounds(F["published_pfs_counts"],ITT,F["published_pfs_pct"])==[True,True]
assert compare_rounds(F["published_pfs_counts"],F["published_pfs_fraction_denominators"],
                      F["published_pfs_pct"])==[True,False]
assert candidates(120,81.8)==[]
assert candidates(121,81.8)==[99]
assert compare_rounds(F["os_deaths"],ITT,F["os_pct"])==[True,True]
assert candidates(120,41.3)==[]
print(f"PUFFIN final PFS control rate: 99/120={rate(99,120):.9f}%, 99/121={rate(99,121):.9f}%; "
      f"candidates at N=120 for 81.8%: {candidates(120,81.8)}.")
print(f"Positive controls: final PFS 84/122={rate(84,122):.9f}%; final OS "
      f"40/122={rate(40,122):.9f}%, 50/121={rate(50,121):.9f}%; "
      f"primary PFS 71/121={rate(71,121):.9f}%.")
S=F["grade_at_least_3_safety_pct"]
assert [candidates(n,p) for n,p in zip(SAFE,S)]==[[90],[83]]
print("PUFFIN safety-rate one-decimal integer candidates at n122/120: [90], [83].")

Q=F["pfs_stratified"]
assert abs(Q["results_p"]/Q["abstract_p"]-10)<1e-12
assert F["pfs_unstratified"]["results_p"] not in [Q["results_p"],Q["abstract_p"]]
assert F["os_stratified"]["ci"][0]<1<F["os_stratified"]["ci"][1]
assert F["os_stratified"]["p"]>0.05
z95=NormalDist().inv_cdf(0.975)
h=Q["hr"]
a,b=Q["ci"]


def p_from_logwald(H,L,U):
    se=(log(U)-log(L))/(2*z95)
    return erfc(abs(log(H))/(se*sqrt(2)))


# Wider than a joint rounding constraint: gives conservative min/max.
low=p_from_logwald(h-.005,a+.005,b-.005)
high=p_from_logwald(h+.005,a-.005,b+.005)
central=p_from_logwald(h,a,b)
assert low<central<high
assert low<Q["abstract_p"]<high<Q["results_p"]
print(f"Conditional log-Wald only: point P={central:.9f}; rounded-input envelope [{low:.9f},{high:.9f}].")
print("PASS")
