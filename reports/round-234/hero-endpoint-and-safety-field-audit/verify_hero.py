"""Reproduce selected HERO adult group arithmetic using published counts."""
import json
from pathlib import Path
from decimal import Decimal as D, ROUND_HALF_UP

try:
    obj = INPUT
except NameError:
    obj = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

def percent(k,n):
    return D(100)*D(k)/D(n)

def pct1(k,n):
    return percent(k,n).quantize(D("0.1"),rounding=ROUND_HALF_UP)

c = obj["counts"]
r, t = c["first_randomized"], c["first_treated"]
assert (sum(r),sum(t),[x-y for x,y in zip(r,t)]) == (934,930,[2,2])
assert c["domestic_trial_inclusion_phrase"] == sum(t)
assert c["domestic_evaluable"] == t
assert [ti-hi for ti,hi in zip(t,c["baseline_mace_history"])] == c["mace_no_history_n"]
print(f"First analysis: randomized {r} ({sum(r)}), treated {t} ({sum(t)})")

for e, n, p in zip(c["mace_no_history_count"],c["mace_no_history_n"],c["mace_no_history_pct"]):
    sols = [k for k in range(n+1) if pct1(k,n) == D(p)]
    assert sols == [e]
    print(f"No MACE history: {e}/{n} = {percent(e,n):.8f}% -> {p}%; unique compatible numerator")
assert [pct1(e,n) for e,n in zip(c["mace_all"],t)] == [D("2.9"),D("6.2")]
assert [pct1(e,n) for e,n in zip(c["hot_flush"],t)] == list(map(D,c["hot_flush_pct"]))
print(f"Hot flush percentages: {[str(pct1(e,n)) for e,n in zip(c['hot_flush'],t)]}")

a=c["ALT_grade3_4"]
n0,n1=a["domestic_A_evaluable_range"]
rates=[percent(a["domestic_A_count"],n) for n in range(n0,n1+1)]
assert all(rate.quantize(D("0.1"),rounding=ROUND_HALF_UP) == D(a["fda_table_pct_A"]) for rate in rates)
assert not any(rate.quantize(D("1"),rounding=ROUND_HALF_UP) == D(a["domestic_print_pct_A"]) for rate in rates)
print(f"ALT 3–4: {min(rates):.8f}% to {max(rates):.8f}% -> 0.3%")
p=obj["endpoints"]
assert D(p["estimates_pct"][0])-D(p["estimates_pct"][1]) == D(p["difference_pp"])
print(f"Sustained suppression estimate difference: {p['difference_pp']} percentage points")
