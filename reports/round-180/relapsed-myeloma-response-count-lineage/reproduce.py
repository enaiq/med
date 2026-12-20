"""Recompute integer and nesting checks from adjacent evidence.json, without a network."""

from decimal import Decimal, ROUND_HALF_UP
from json import loads
from pathlib import Path


D = Decimal
E = loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def rate(k, n):
    return D(k) * 100 / D(n)


def eligible(n, printed):
    p = D(printed)
    q = D(1).scaleb(p.as_tuple().exponent)
    return [k for k in range(n + 1) if rate(k, n).quantize(q, ROUND_HALF_UP) == p]


b = E["boston"]
cn = b["chinese_consensus_first_relapse"]
source = b["author_published_first_prior_line"]
ours = [eligible(n, p) for n, p in zip(cn["n"], cn["orr_pct"])]
authors = [eligible(n, p) for n, p in zip(source["n"], cn["orr_pct"])]
assert ours == [[], []] and authors == [[80], [65]]
assert source["n"] == b["same_year_guideline_first_relapse"]["n"]
assert [x+y for x, y in zip(source["n"], b["other_lines"])] == b["randomized"]
print(f"BOSTON first prior line: printed {cn['n']} gives {ours}; source {source['n']} gives {authors}.")
print("BOSTON overall ORR:", [f"{rate(k, n):.4f}%" for k, n in zip(b["full_orr_counts"], b["randomized"])])
for row in b["neighboring_chinese_boston_rows"]:
    v = [eligible(n, p) for n, p in zip(row["n"], row["orr_pct"])]
    assert all(v)
    print(f"BOSTON neighboring {row['name']}: {v}")
late = b["later_first_prior_line"]
assert [eligible(n, p) for n, p in zip(late["n"], late["orr_pct"])] == [[80], [66]]

d = E["dreamm8"]
strict = [x+y for x, y in zip(d["ema_sCR"], d["ema_CR"])]
deep = [x+y for x, y in zip(strict, d["ema_VGPR"])]
assert strict == [62, 24] and deep == d["ema_at_least_VGPR"]
assert deep == d["cn_vgpr_or_better_pct_as_printed"] == d["ajh_2024_and_2026_vgpr_pct_as_printed"]
cn_orr = [eligible(n, p) for n, p in zip(d["n"], d["cn_orr_pct"])]
cn_deep = [eligible(n, p) for n, p in zip(d["n"], d["cn_vgpr_or_better_pct_as_printed"])]
assert max(cn_orr[0]) < min(cn_deep[0])
assert all(a <= k <= min(ks) for a, k, ks in zip(strict, deep, cn_orr))
r = [rate(k, n) for k, n in zip(deep, d["n"])]
print(f"DREAMM-8: VGPR+ {deep} for {d['n']} = {r[0]:.4f}%/{r[1]:.4f}%, difference {r[0]-r[1]:.4f} pp.")
print(f"DREAMM-8 published percentages imply ORR counts {cn_orr} and VGPR+ counts {cn_deep}.")

s = E["storm"]
k = s["published_best_response_counts"]
n = s["primary_efficacy_n"]
sums = [sum(k.values()), sum(k.values()) - k["PD_or_NE"] + s["alternative_existing_text_persistent_PD_or_NE"]["n"]]
orr = k["sCR"] + k["VGPR"] + k["PR"]
cbr = orr + k["MR"]
assert sums == [128, n] and (orr, cbr) == (32, 48)
print(f"STORM best response published sum {sums[0]}; with alternate last count {sums[1]}, stated n={n}.")
print(f"STORM ORR {orr}/{n}={rate(orr,n):.4f}%, clinical benefit {cbr}/{n}={rate(cbr,n):.4f}%.")
print(f"STORM five-drug-refractory subset: {rate(s['penta_refractory_response_n'],s['penta_refractory_n']):.4f}%.")
