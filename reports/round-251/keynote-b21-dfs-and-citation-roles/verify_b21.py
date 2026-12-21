"""Check the published adult KEYNOTE-B21 aggregate transcription."""
import json
from decimal import Decimal
from pathlib import Path

d = INPUT if "INPUT" in globals() else json.loads(
    Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")
)
a = d["data"]
s = d["sources"]
assert sum(a["group_n"]) == a["itt_n"] == 1095
assert sum(a["dmmr_group_n"]) == a["dmmr_n"] == 281
assert a["dmmr_n"] + a["pmmr_n"] == a["itt_n"]
assert s["chinese_journal"]["printed_itt_dfs2_percent"] == a["itt_dfs2_percent"]
assert s["chinese_journal"]["printed_itt_hr"] == a["itt_dfs_hr"]["value"]
assert s["chinese_journal"]["printed_dmmr_hr"] == a["dmmr_dfs_hr"]["value"]
assert s["chinese_journal"]["printed_reference"] == 22
assert s["chinese_journal"]["printed_reference_doi"] != s["main"]["doi"]
assert s["chinese_interview"]["printed_endpoint"] != s["subgroup"]["endpoint"]
x, y = (Decimal(str(v)) for v in a["dmmr_dfs2_percent"])
delta = x - y
assert delta == Decimal("12.2")
print(f"ITT {a['itt_n']}; subgroups {a['dmmr_n']} + {a['pmmr_n']}; dMMR 2-year DFS difference {delta} pp.")
print("Reference [22] differs from the B21 DOI; interview says PFS, author report says DFS.")
