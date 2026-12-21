import json
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

t, src = e["trial"], e["references"]
rand, elig, primary = [t[k] for k in ["randomized", "protocol_eligible_before_central_review", "primary_analysis"]]
assert [sum(seq) for seq in (rand, elig, primary)] == [144, 136, 133]
assert [a - b for a, b in zip(elig, primary)] == [0, 3]
pfs, update, os = t["endpoints"]
assert t["phase"] == 2 and src["cn"]["study_label_phase"] == 3
assert src["cn"]["ref_doi"] == t["doi"] and src["cn"]["median_pfs"] == pfs["median_months"]
assert src["international"]["ref_doi"] == src["asco2022"]["doi"]
assert src["international"]["os_median_months"] == os["median_months"]
assert src["international"]["os_parenthetical_hr"] == pfs["hr"] != os["hr"]
assert update["cutoff"] == os["cutoff"] != pfs["cutoff"]
for endpoint in [pfs, update, os]:
    print(f"{endpoint['name']} {endpoint['cutoff']}: {endpoint['median_months']} months; HR {endpoint['hr']}.")
print(f"Randomized {sum(rand)}; eligible before central review {sum(elig)}; primary analysis {sum(primary)}.")
