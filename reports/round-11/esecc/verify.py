#!/usr/bin/env python3
"""Reproduce the ESECC extract by printed data; Python 3 standard library only."""
import json
from math import erfc, log, sqrt
from pathlib import Path
e=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))["observations"]
assert [n-k for n,k in zip(e["baseline_enrollment"],e["baseline_history_of_cancer_exclusions"])]==e["analysis"]
assert e["performed_endoscopy"]-e["screened_and_timely_subset"]==50
assert round(100*e["performed_endoscopy"]/e["analysis"][0],1)==88.7
assert sum(e["analysis"])==33847
zcrit=1.959963984540054
for row in e["appendix_s2"]:
    rates=[100000*row["event_"+g]/row["py_"+g] for g in ("screen","control")]
    assert [round(v,1) for v in rates]==row["reported_rates"]
    lo,hi=row["reported_ci"]
    se=(log(hi)-log(lo))/(2*zcrit)
    p=erfc(abs(log(row["reported_hr"])/se)/sqrt(2))
    assert (p<.05)==(row["reported_adjusted_p"]<.05)
    print(row["outcome"]," rates (screen/control)",*[f"{x:.6f}" for x in rates],
          "crude IRR",f"{rates[0]/rates[1]:.6f}",
          "HR-based approximate Wald p",f"{p:.6f}",
          "reported adjusted p", row["reported_adjusted_p"])
