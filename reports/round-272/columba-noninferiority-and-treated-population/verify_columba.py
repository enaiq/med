from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

t = e["trial"]
dom = e["domestic"]["medsci"]
assert sum(t["randomized"]) == 522 and sum(t["received"]) == 518
assert [r - s for r, s in zip(t["randomized"], t["received"])] == t["did_not_receive"]
assert dom["reported_n"] == t["randomized"] and dom["reported_n"] != t["received"]
orr = t["primary"]["orr"]
rates = [(Decimal(100) * k / n).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
         for k, n in zip(orr["response_counts"], t["randomized"])]
assert rates == [Decimal(str(x)) for x in dom["orr_percent"]]
assert rates == [Decimal(str(x)) for x in orr["printed_percent"]]
for key in ["primary", "final"]:
    v = t[key]
    ci = v["pfs"]["ci95"]
    assert ci[0] < 1 < ci[1]
    print(f"{v['median_follow_up_months']} months: PFS HR={v['pfs']['hr']}; CI={ci} covers 1.")
print(f"Randomized {t['randomized']}; received {t['received']}; ORR {[str(x) for x in rates]}%.")
