#!/usr/bin/env python3
"""Extract aggregate audit inputs from versioned public JATS files."""
import json
from pathlib import Path
import sys
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent

def text(x):
    return ' '.join(''.join(x.itertext()).split())

def table(path, label):
    r = ET.parse(path)
    node = next(w for w in r.findall('.//table-wrap')
                if w.find('label') is not None and text(w.find('label')).rstrip('.').lower() == label)
    return [[text(d) for d in row] for row in node.findall('.//tbody/tr')]

def extract(root):
    z = table(root/'PMC4932506.1.xml', 'table 2')
    b = table(root/'PMC5944104.1.xml', 'table 2')
    e = table(root/'PMC13394939.2.xml', 'table 1')
    g = table(root/'PMC13394939.2.xml', 'table 3')
    h = table(root/'PMC13394939.2.xml', 'table 5')
    a = table(root/'PMC11615965.1.xml', 'table 3')
    out = {
        "zhejiang_table2": [[*r[:1],*[s.rstrip('%') for s in r[1:3]],r[-1]] for r in z],
        "beijing_table2_totals": {r[0]: r[1:].count('+') for r in b},
        "beijing_gerstmann_any_and_all_counts": [
            sum(any(x) for x in zip(*(tuple(c == '+' for c in r[1:]) for r in b
                                      if r[0] in ('Right–left indistinction','Agraphia','Finger agnosia','Acalculia')))),
            sum(all(x) for x in zip(*(tuple(c == '+' for c in r[1:]) for r in b
                                      if r[0] in ('Right–left indistinction','Agraphia','Finger agnosia','Acalculia'))))
        ],
        "asia_n_groups": list(map(lambda s:int(s.split()[0]), e[0][1:5])),
        "asia_table3": [[r[0],r[-1]] for r in g],
        "asia_table5": [[r[0],r[-1]] for r in h],
        "chapleau_primary_non_ad_aggregate": {}
    }
    for r in a:
        if len(r) < 6:
            continue
        label = r[3]
        typ = r[0]
        if label not in ('PCA plus','PCA pure','-'):
            continue
        out["chapleau_primary_non_ad_aggregate"].setdefault(typ, {})
        d = out["chapleau_primary_non_ad_aggregate"][typ]
        d[label] = d.get(label,0)+1
    return out

if __name__ == '__main__':
    print(json.dumps(extract(Path(sys.argv[1] if len(sys.argv)>1 else '..')),
                     ensure_ascii=False,indent=2,sort_keys=True))
