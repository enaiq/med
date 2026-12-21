"""Check RECOURSE published aggregate labels and the conditional HR interval."""
import json
from decimal import Decimal
from pathlib import Path

if "INPUT" not in globals():
    INPUT = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
d = Decimal
f = INPUT["fields"]
mother = f["mother_os"]
fda = f["fda_os"]
assert mother["hr"] == fda["hr"] == "0.68"
for x in f["submission_occurrences"]:
    assert x["hr"] == "0.76"
    for key in ("os_months", "ci95"):
        assert x[key] == mother[key] == fda[key]
    assert x["p_bound"] == mother["p_bound"]
delta = d(f["submission_occurrences"][0]["hr"]) - d(mother["hr"])
assert delta == d("0.08")

# If the exact published interval is log-symmetric and both limits were
# rounded to 0.01, the geometric midpoint has this conditional range.
lo, hi = map(d, mother["ci95"])
step = d("0.005")
gmin = ((lo-step) * (hi-step)).sqrt()
gmax = ((lo+step) * (hi+step)).sqrt()
h = d(mother["hr"])
assert max(gmin, h-step) < min(gmax, h+step)
assert gmax < d("0.76") - step

n = INPUT["trial"]["randomized_itt_by_arm"]
assert f["fda_age"]["n"] == f["pathology_age"]["n"] == f["sage_age"]["n"] == n
assert f["fda_age"]["mean_display"] == [62, 62]
assert f["fda_age"]["median"] == f["sage_age"]["printed"] == [63, 63]
assert d(f["pathology_age"]["printed"]) == d("63.0")
japan, other = f["fda_geography"]["printed_strata"].values()
assert [x+y for x,y in zip(japan, other)] == n
assert sum(japan) == 266 and sum(other) == 534
assert sum(japan)+sum(other) == f["sage_geography"]["n"] == 800
print(f"OS HR: submission 0.76 twice, NEJM/FDA 0.68; difference {delta:.2f}.")
print(f"Conditional log-symmetric center: [{gmin:.5f}, {gmax:.5f}).")
print("FDA age: means 62/62, medians 63/63; Japan 266/800 (33.25%).")
