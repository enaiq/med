#!/usr/bin/env python3
"""Recompute from the direct transcriptions and optionally verify original files."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

parser = argparse.ArgumentParser()
parser.add_argument('--sources', action='store_true')
parser.add_argument('--directory', type=Path)
args = parser.parse_args()
record = json.loads(Path(__file__).with_name('evidence.json').read_bytes())
if args.sources or args.directory:
    for filename, spec in record["source_files"].items():
        b = (args.directory / filename).read_bytes() if args.directory else urlopen(spec["url"], timeout=60).read()
        assert len(b) == spec["bytes"] and hashlib.sha256(b).hexdigest() == spec["sha256"], filename
t, f = record["tris"], record["fars"]
a, b, table = t["figure4a_at_risk_zero"], t["figure4b_at_risk_zero"], t["table1_regimens"]
fig = {k: a[k] + b[k] for k in a}
orig = {"triplet": table["EOX"] + table["EOF"], "doublet": table["XELOX"] + table["TX"]}
assert fig == orig and sum(fig.values()) == f["panels"]["1c_zero_n"]
lln_alone = f["illustrative_other_terms"]
uln_alone = lln_alone + f["coefficient"]
assert lln_alone < f["cutoff"] < uln_alone
print(json.dumps({"Figure4a_text": t["text_figure4a_n"], "Figure4a_plot_n": sum(a.values()),
                  "Figure4b_plot_n": sum(b.values()), "Figure4a_plot_minus_text": sum(a.values())-t["text_figure4a_n"],
                  "started_at_risk_across_figures": fig, "table_1_regimens_grouped": orig,
                  "illustrative_scores_LLN_ULN": [lln_alone, uln_alone]}, indent=2))
