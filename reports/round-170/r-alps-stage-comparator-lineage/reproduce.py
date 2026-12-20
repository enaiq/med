#!/usr/bin/env python3
"""R-ALPS publication numbers, trial stages, and version-compatible rounding only."""
from datetime import date
from decimal import Decimal
from pathlib import Path
import json
import sys

if sys.argv[1:] == ["--stdin"]:
    d = json.load(sys.stdin)
elif not sys.argv[1:]:
    d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
else:
    raise SystemExit("Usage: python3 reproduce.py [--stdin]")


def D(x):
    return Decimal(str(x))


def joint_display_interval(a, qa, b, qb):
    da, db = D(a), D(b)
    ha, hb = D(qa)/2, D(qb)/2
    lo, hi = max(da-ha,db-hb), min(da+ha,db+hb)
    assert lo < hi
    return f"[{lo}, {hi})"


t=d["trial"]
old=d["domestic"]["early_report"]
new=d["domestic"]["later_report"]
v=t["chronology"]
n1,n2=t["stage1_all_arms"],t["stage2_active_only"]
n_a,n_b,n_p=t["total_arm_counts"]
active=n_a+n_b
assert sum(t["total_arm_counts"])==n1+n2==t["total_randomized"]==553
assert n1==new["stage1_all_arms"]==390 and n2==new["stage2_active_arms"]==163
assert n_p==132 and (n1-n_p)+n2==active
print(f"Placebo-comparison stage (all three arms) {n1}; active-only added {n2}; whole trial {n1+n2}.")
print(f"Active arms: {n1-n_p} in first stage plus {n2} added = {active}; "
      f"added fraction {100*n2/active:.6f}%.")
tp=t["protocol_targets"]
ini,rev=tp["original_n_each"],tp["revised_n_each"]
assert sum(ini)==372 and sum(rev)==534
assert [b-a for a,b in zip(ini,rev)]==[81,81,0]
assert sum(rev)-sum(ini)==sum(tp["added_active_planned_each"])==162
assert n1-sum(ini)==18 and n2-(sum(rev)-sum(ini))==1
print(f"Planned sample sizes {sum(ini)} → {sum(rev)}, active-only addition {sum(rev)-sum(ini)}; "
      f"actual {n1}+{n2}.")
assert v["published_protocol_version_date"][:7]==v["placebo_accrual_completed_month"]
end1=date.fromisoformat(v["active_accrual_completed"])
v4=date.fromisoformat(v["published_protocol_version_date"])
lock1=date.fromisoformat(t["stage1_cutoff"])
lock2=date.fromisoformat(t["pooled_arms_cutoff"])
assert v4<end1<lock1<lock2
print(f"Completion of active accrual precedes first formal data cutoff by {(lock1-end1).days} days; "
      f"v4 precedes first cutoff by {(lock1-v4).days} days.")
cf=t["conference_pooled_active"]
paper=t["journal_pooled_active"]
assert cf["HR"]==paper["HR"] and cf["CI95"]==paper["CI95"]
assert D(cf["p_log_rank"])>D(tp["published_protocol_primary_alpha_two_sided"])
assert D(cf["CI95"][0])<1<D(cf["CI95"][1])
assert round(cf["p_log_rank"],2)==paper["p"]==new["p_direct_rounded"]
ac,pc=map(D,cf["medians_months"])
print(f"Direct active-arm descriptive median difference: {ac-pc:.2f} months, "
      f"HR={cf['HR']:.2f}, p={cf['p_log_rank']:.4f}")
a,p=t["conference_stage1"]["combined_vs_placebo"]["medians_months"]
b,pp=t["conference_stage1"]["mono_vs_placebo"]["medians_months"]
assert p==pp and old["stage1_points_prior"]==t["journal_stage1"]["medians_months"]
print("Original equality across printed precision (shown stage 1, then active comparison):")
for x,y in zip([a,b,p]+cf["medians_months"],t["journal_stage1"]["medians_months"]+paper["medians_months"]):
    print(f"  {x} vs {y}: {joint_display_interval(x,'.01',y,'.1')}")
