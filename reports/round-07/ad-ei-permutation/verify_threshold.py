#!/usr/bin/env python3
"""Verify published significance membership summaries from aggregate results."""
from pathlib import Path
from math import comb
import json

root=Path(__file__).resolve().parent
src=json.loads((root/"results.json").read_text())
counts=dict(strict_threshold=float(src["alpha_strict"]),cells=0,pairs=0,
            cross_threshold_inversions=0,both=0,adjusted_only=0,raw_only=0,
            different_counts=[],holm_positive_counts=[])
for table,t in src["tables"].items():
    for family,x in t["families"].items():
        n=x["rows"]
        # Complete pair coverage certifies no ties in the ranking statistic.
        assert x["pairwise_checks"]==comb(n,2)
        assert x["p_raw_inversions"]==x["crossing_significance_threshold"]==0
        a,b=x["significant_p_fwer"],x["significant_p_raw"]
        counts["cells"]+=n
        counts["pairs"]+=x["pairwise_checks"]
        counts["both"]+=min(a,b)
        counts["adjusted_only"]+=max(a-b,0)
        counts["raw_only"]+=max(b-a,0)
        if a!=b:
            counts["different_counts"].append(dict(table=table,family=family,reported_adjusted=a,analytical_raw=b))
        if x["significant_holm_from_raw"]:
            counts["holm_positive_counts"].append(dict(table=table,family=family,count=x["significant_holm_from_raw"]))
counts["neither"]=counts["cells"]-sum(counts[k] for k in ("both","adjusted_only","raw_only"))
assert counts==json.loads((root/"threshold-results.json").read_text())
print(json.dumps(counts,indent=2))
