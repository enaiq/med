#!/usr/bin/env python3
"""A conditional set-capacity check, not a reconstruction of MD-Syn's rosters."""
import argparse
import collections
import csv
import hashlib
import io
import json

p=argparse.ArgumentParser()
p.add_argument("labels_csv")
args=p.parse_args()
raw=open(args.labels_csv,"rb").read()
rows=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"),newline="")))
def key(r):
    return (*sorted((r["drug_a_name"].strip(),r["drug_b_name"].strip())),r["cell_line"].strip())
counts=collections.Counter(map(key,rows))
reported_training,reported_merck=13243,12411
def bound(universe):
    n=max(0,reported_training+reported_merck-universe)
    return {"maximum_union":universe,"minimum_intersection":n,
            "minimum_share_of_12411":round(n/reported_merck,8)}
print(json.dumps({
 "sources":{"MD-Syn":"https://doi.org/10.3389/fphar.2025.1564339",
            "DeepSynergy release":"https://ml.jku.at/software/DeepSynergy/labels.csv"},
 "source_sha256":hashlib.sha256(raw).hexdigest(),
 "author_release_rows":len(rows),
 "unique_unordered_name_cell_keys":len(counts),
 "keys_multiplicity_hist":dict(sorted(collections.Counter(counts.values()).items())),
 "cell_lines":len({k[2] for k in counts}),"drug_names":len({a for k in counts for a in k[:2]}),
 "paper_reported":{"training_unique":reported_training,"merck":reported_merck,"overlap":0.0},
 "bound_if_both_are_unique_subsets_of_whole_release_rows":bound(len(rows)),
 "bound_if_both_are_unique_subsets_of_canonical_release_keys":bound(len(counts)),
},indent=2,sort_keys=True))
