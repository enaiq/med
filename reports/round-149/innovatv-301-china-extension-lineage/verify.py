#!/usr/bin/env python3
"""Recalculate only the published aggregate extent and diagnostic statistics."""
import json
from math import comb, erfc, log, exp, sqrt
from datetime import date
from pathlib import Path
import sys
e = json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(
    Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
g=e["global"]
c=e["china"]
review=e["ceog_claim"]
def pct(k, n):
    return 100.0*k/n
def cp(k,n):
    def inv(a, target):
        lo, hi = 0.0, 1.0
        for _ in range(65):
            p=(lo+hi)/2
            t=sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(a,n+1))
            if t<target:
                lo=p
            else:
                hi=p
        return 50*(lo+hi)
    return inv(k,.025),inv(k+1,.975)
def wald_diagnostic(ratio):
    mid,lo,hi=ratio
    se=log(hi/lo)/(2*1.959963984540054)
    return se, erfc(abs(log(mid)/se)/sqrt(2))

world = sum(g["itt"])
mainland = sum(c["itt"])
common = g["mainland_in_global"]
ext = c["mainland_from_extension"]
assert world==review["global_n"]==502
assert mainland==review["chinese_in_that_global_n"]==74==common+ext
assert world+mainland-common == world+ext == 568
assert [g["prior_lines_1"],g["prior_lines_2"],g["prior_lines_unknown"]]==[308,193,1]
assert sum(g[x] for x in ("prior_lines_1","prior_lines_2","prior_lines_unknown"))==world
print("Global %d; common mainland %d; extension-only %d; mainland analysis %d; distinct randomizations %d" %
      (world,common,ext,mainland,world+ext))
print("Global-origin mainland fraction %.6f%%; printed attribution implies %.6f%%; ratio %.2f; expansion share in the mainland set %.6f%%" %
      (pct(common,world),pct(mainland,world),mainland/common,pct(ext,mainland)))
print("Systemic regimens at global baseline: exact 1=%d, exact 2=%d (%.6f%%), unknown=%d." %
      (g["prior_lines_1"],g["prior_lines_2"],pct(g["prior_lines_2"],world),g["prior_lines_unknown"]))
assert c["itt"]==[35,39] and c["safety"]==[35,35]
assert c["death_events"]==[13,20] and g["safety"]==[250,239]

k=[]
for n,r,w in zip(c["itt"],c["orr_rates_percent"],c["orr_arm_ci_percent"]):
    candidates=[i for i in range(n+1) if round(pct(i,n),1)==r]
    assert len(candidates)==1
    v=candidates[0];k.append(v)
    assert [round(a,1) for a in cp(v,n)]==w
    print("China confirmed ORR: %d/%d -> %.6f%%; exact CI [%.6f, %.6f]."%(v,n,pct(v,n),*cp(v,n)))
n1,n2=c["itt"]
a,b=k
tot=a+b
weights=[comb(n1,k)*comb(n2,tot-k) for k in range(max(0,tot-n2),min(n1,tot)+1)]
obs=comb(n1,a)*comb(n2,b)
p=sum(w for w in weights if w<=obs)/comb(n1+n2,tot)
assert sum(weights)==comb(n1+n2,tot)
odds=(a*(n2-b))/(b*(n1-a))
print("Unadjusted probability-ordered Fisher P=%.9f, crude OR=%.6f; formal comparative OR %s."%(p,odds,c["orr_adjusted_or"]))
print("Conservative rounding: published PFS upper endpoint 1.03 denotes a limit >=1.025 at two decimals.")
assert c["pfs_hr"][2]-.005>1 and c["orr_adjusted_or"][1]+.05<1
for label, ratio in (("China early OS",c["os_hr"]),("China early PFS",c["pfs_hr"]),("China ORR model",c["orr_adjusted_or"]),("China later OS as quoted",review["late_os_hr"])):
    se, pw=wald_diagnostic(ratio)
    print("%s rough log-Wald SE=%.6f, two-sided P≈%.6f (not trial report)."%(label,se,pw))

s=e["phase2"]
assert s["enrolled"]==102 and s["treated_analyzed"]==101
assert round(pct(s["cr"]+s["pr"],s["treated_analyzed"]),1)==s["orr_percent"]
print("Phase II 204 comparison: enrollment %d, analyzed %d, IRC ORR %d/%d=%.6f%%."%
      (s["enrolled"],s["treated_analyzed"],s["cr"]+s["pr"],s["treated_analyzed"],pct(s["cr"]+s["pr"],s["treated_analyzed"])))
assert date.fromisoformat(e["approval_dates"]["HK_registration"]) > date.fromisoformat(review["hk_printed_month"]+"-30")
assert e["pk_study"]["record"]!=e["sources"]["REG301"]["id"] and e["pk_study"]["actual_enrolled"]==19
