#!/usr/bin/env python3
"""Verify published counts and conditional follow-up bounds."""
import json
from pathlib import Path
d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
subtotals=[sum(g["counts"]) for g in d["source_groups"]]
rows=[x for g in d["source_groups"] for x in g["counts"]]
assert len(rows)==15 and sum(rows[:-1])==130 and rows[-1]==1
assert sum(rows)==d["header_n"]==131
s=d["cited_schmatz"]
assert sorted(r["n"] for r in d["printed_schmatz_groups"])==sorted(s["same_four_labels_n"])
minimum,maximum=s["overall_range_months"]
rr=[]
for g in d["printed_schmatz_groups"]:
    a,b=g["months"]
    rr.append({"subgroup_n":g["n"],"range_months":g["months"],
               "months_below_cited_overall_lower_if_same_clock_and_subset":max(0,minimum-a),
               "months_above_cited_overall_upper_if_same_clock_and_subset":max(0,b-maximum)})
assert [r["months_below_cited_overall_lower_if_same_clock_and_subset"] for r in rr]==[6,0,0,2]
assert d["labels"]["ICDO_3_2"].endswith("/3") and d["labels"]["ICDO_4"].endswith("/3")
print(json.dumps({"header_count":d["header_n"],"rows":len(rows),"table_count":sum(rows),
                  "last_row_count":rows[-1],"counts_by_source":subtotals,
                  "four_cited_subgroups_n":sum(s["same_four_labels_n"]),"cited_overall_n":s["n"],
                  "cited_overall_range_months":[minimum,maximum],"range_checks":rr,
                  "printed_labels_and_registry_terms":d["labels"]},ensure_ascii=False,indent=2))
