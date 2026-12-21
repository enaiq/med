"""Reconcile public NIVOPOSTOP group-level percentages and headcounts."""
import json
from decimal import Decimal
from pathlib import Path

if "INPUT" not in globals():
    INPUT = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
f = INPUT["published_fields"]
correct = f["asco_landmark"]
media = f["media_landmark"]
hospital = f["hospital_landmark"]
positive = f["entd_positive_control"]
assert correct["order"] == media["order"] == hospital["order"] == ["B", "A"]
assert positive["order"] == ["A", "B"]
assert media["rates_pct"] == correct["rates_pct"][::-1] == positive["rates_pct"]
assert hospital["rates_pct"] == correct["rates_pct"]
assert f["lancet_whole_dfs"]["hr"] == media["hr"]
assert f["lancet_whole_dfs"]["ci95"] == media["ci95"]
for value, (lo, hi) in zip(correct["rates_pct"], correct["ci95_pct"]):
    assert Decimal(lo) < Decimal(value) < Decimal(hi)

def diff(row):
    first, second = map(Decimal, row["rates_pct"])
    return first - second

assert diff(correct) == Decimal("10.6")
assert diff(media) == Decimal("-10.6")
assert diff(correct) - diff(media) == Decimal("21.2")

cutoff = f["count_cutoff"]
total = f["count_total"]
assert cutoff["order"] == total["order"] == correct["order"]
assert sum(cutoff["n"]) == cutoff["total"] == 666
assert sum(total["n"]) == total["total"] == 680
assert [all_n - cut_n for all_n, cut_n in zip(total["n"], cutoff["n"])] == [7, 7]
assert total["total"] - cutoff["total"] == 14

print(f"3-year DFS B-A: published source {diff(correct):+.1f} pp; media ordered {diff(media):+.1f} pp")
print("Randomized all: B=339, A=341, n=680; cutoff DFS: B=332, A=334, n=666")
print("Institutional and journal direction controls reproduce; aggregate arithmetic only.")
