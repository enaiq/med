"""Recalculate the reported subset nesting and verify source roles."""
import json
from decimal import Decimal
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

t, s, c = (evidence[k] for k in ("trial", "sources", "calculations"))
j, f = (s[k] for k in ("jtd", "fda"))
assert j["actual_reference_doi"] == s["crpt"]["actual_reference_doi"] == t["main_doi"]
assert j["quoted_estimate"]["median_months_AB"] == s["orig"]["adenocarcinoma_os_medians_AB"] == f["adenocarcinoma"]["os_AB"]
assert j["quoted_estimate"]["ci"] == f["adenocarcinoma"]["ci"] != f["non_squamous"]["ci"]
assert j["quoted_estimate"]["hr"] == f["adenocarcinoma"]["hr"] == f["non_squamous"]["hr"]
h = s["hta"]
assert s["crpt"]["pfs"]["median_AB"] == h["adeno_or_large_cell"]["pfs_AB"]
assert s["crpt"]["os_internal_control"]["median_AB"] == f["adenocarcinoma"]["os_AB"]
narrow = f["adenocarcinoma"]["n"] + f["large_cell"]["n"]
broad = narrow + f["nos"]["n"]
assert narrow == c["adeno_plus_large"] == h["adeno_or_large_cell"]["n"] == 1000
assert broad == c["all_nonsquamous"] == f["non_squamous"]["n"] == h["non_squamous_all"]["n"] == 1252
assert broad + f["squamous"]["n"] == sum(t["randomized_AB"]) == c["all_randomized"] == 1725
delta = Decimal(str(h["non_squamous_all"]["pfs_AB"][1])) - Decimal(str(h["adeno_or_large_cell"]["pfs_AB"][1]))
assert delta == Decimal(str(c["control_arm_pfs_scope_difference_months"]))
print("847 adenocarcinoma + 153 large-cell = 1000; + 252 NOS = 1252; + 473 squamous = 1725")
print("OS: equal printed HR, different confidence intervals and medians")
print("PFS: 0.3 months difference in B by non-squamous scope")
