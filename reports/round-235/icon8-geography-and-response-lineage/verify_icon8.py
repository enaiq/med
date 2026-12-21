"""Audit the published aggregate numbers only; uses just Python standard library."""
import json
from pathlib import Path
from datetime import date
from decimal import Decimal as D, ROUND_HALF_UP
try:
    obj = INPUT
except NameError:
    obj = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

g=obj["geography"]
s=g["site_counts"]
eu=s["UK"]+s["Ireland"]
other=sum(s.values())-eu
assert sum(s.values()) == g["site_total"] == 117
assert (eu,other) == (93,24)
assert sum(obj["trial"]["same_trial_os_group_counts"]) == g["sample"] == 1566
print(f"Recruiting sites: {eu} European, {other} non-European, {eu+other} total")
print(f"At one distinct enrollee per site minimum: at least {other} recruited in non-European locations")

def pct(k,n):
    return 100*D(k)/D(n)

def whole(p):
    return int(p.quantize(D("1"),rounding=ROUND_HALF_UP))

e=obj["exploratory"]
p0=pct(e["planned_author_and_cn_hospital"],e["all_parent"])
p1=pct(e["planned_media"],e["all_parent"])
assert whole(p0) == e["planned_author_whole_pct"] == 50
assert whole(p1) == 51 and whole(p1) != e["planned_media_whole_pct"]
delta=(date.fromisoformat(e["start_media"])-date.fromisoformat(e["start_author_and_cn_hospital"])).days
assert (e["planned_media"]-e["planned_author_and_cn_hospital"],delta)==(20,5)
print(f"Author planned: {p0:.6f}% -> {whole(p0)}%; media count: {p1:.6f}% -> {whole(p1)}%")
print(f"Media minus author count=20; start date +{delta} days")
assert whole(pct(e["RECIST_response"],e["RECIST_evaluable"]))==62
assert whole(pct(e["CA125_response"],e["CA125_evaluable"]))==84
print("Post-hoc response rate checks: 62%, 84%, each with its own evaluable denominator")
