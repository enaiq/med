import json
from decimal import Decimal
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

c, r, p = e["domestic"], e["linked_work"], e["corail_final"]
assert c["reference_number"] == 76
assert c["linked_doi"] == r["doi"] != p["doi"]
assert "CORAIL" in c["reference_title"] and "CORAIL" in p["title"]
assert "follicular lymphomas" in r["title"] and r["title"] != c["reference_title"]
assert c["reference_year"] < p["publication_year"]
assert e["corail_congress"]["abstract_number"] == "932O"
assert sum(p["control_counts"].values()) == p["control"] == p["experimental"]
assert p["experimental"] + p["control"] == p["randomized_total"]
assert Decimal(p["median_pfs_months"][0]) < Decimal(p["median_pfs_months"][1])
print("Reference 76 link DOI:", r["doi"], "=> PMID", r["pmid"])
print("CORAIL final:", p["doi"], "randomized:", p["randomized_total"], "control:", p["control_counts"])
