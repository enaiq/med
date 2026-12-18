#!/usr/bin/env python3
"""Apply the same count test on independent, explicitly labelled discovery/validation sets."""
import argparse
from collections import defaultdict
from decimal import Decimal
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from urllib.request import urlopen

from verify import xml_workbook
from verify_totals import intersect, total_bound

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC7608385.1/"
NAMES = {
    "S4": ("41422_2020_355_MOESM16_ESM.xlsx","3b2acbae684934fdb2e9d91e2090c89e7e88b8388de90f29b389c65acd04e1f0"),
    "S5": ("41422_2020_355_MOESM17_ESM.xlsx","35fe001774fce7c77478a328bba2169b64f67eeb9b50f4eca8d86d361fd4bb15"),
}
S4_ROWS = {
    "T-NK-cell": (7,16), "B-cell": (20,27), "Myeloid cell": (31,40),
    "Dentritic cell": (44,48), "Endothelial": (52,56), "Fibroblast": (60,70),
    "Mast cell": (74,76), "Alveolar": (83,87), "CRC_epithelial": (92,99),
}

def read(p, key):
    name, digest = NAMES[key]
    if p is None:
        with urlopen(BASE + name,timeout=40) as r:
            data=r.read()
    else:
        data=(p/name).read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Source revision mismatch: {name}")
    return data

def run(p):
    s4 = dict(dict(xml_workbook(read(p,"S4")))["cell subtype"])
    s5 = dict(xml_workbook(read(p,"S5")))
    data = {}
    for sheet, (first,last) in S4_ROWS.items():
        cnt = {}
        for i in range(first,last+1):
            r=s4[i]
            totals = {k: int(r.get(c,0)) for k,c in (("CRC","D"),("LC","H"),("OvC","L"),("BC","N")) if c=="D" or last<=76}
            cnt[r["A"]] = dict(S4_row=i, cell_counts=totals)
        summary = {}
        rows = defaultdict(dict)
        for i,r in s5[sheet]:
            if i>1 and isinstance(r.get("C"),Decimal) and isinstance(r.get("F"),str) and isinstance(r.get("G"),str):
                assert r["F"] in cnt
                assert r["G"] not in rows[r["F"]]
                rows[r["F"]][r["G"]] = (i,{"pct.1":r["C"],"pct.2":r["D"]})
        for bc in (False,True):
            mode = "adding_BC_validation" if bc else "discovery"
            count = {cl: sum(n for k,n in rec["cell_counts"].items() if k!="BC" or bc) for cl,rec in cnt.items()}
            N=sum(count.values())
            res, total, overlap, impossible_pairs = [],0,0,0
            invalid = []
            for cl,genes in rows.items():
                for g,(i,values) in genes.items():
                    if total_bound(count[cl],N,values) is None:
                        invalid.append(dict(cluster=cl,gene=g,row=i))
            for a,b in combinations(rows,2):
                for g in sorted(rows[a].keys() & rows[b].keys()):
                    total+=1
                    x=total_bound(count[a],N,rows[a][g][1])
                    y=total_bound(count[b],N,rows[b][g][1])
                    if intersect(x,y) is None:
                        impossible_pairs += x is None or y is None
                        res.append(dict(gene=g, first_cluster=a,first_row=rows[a][g][0],first_total=x,
                                        second_cluster=b,second_row=rows[b][g][0],second_total=y))
                    else:
                        overlap+=1
            summary[mode]=dict(universe=N, shared_gene_pairs=total, overlapping=overlap,
                incompatible=len(res), disjoint=len(res)-impossible_pairs, infeasible_pairs=impossible_pairs,
                infeasible_single_rows=len(invalid), first_incompatible=res[:1])
        data[sheet]=dict(counts=cnt,marker_rows=sum(len(x) for x in rows.values()),stats=summary)
    both={mode:{k:sum(x["stats"][mode][k] for x in data.values()) for k in ("shared_gene_pairs","incompatible","disjoint","infeasible_pairs","infeasible_single_rows")}
          for mode in ("discovery","adding_BC_validation")}
    assert both["discovery"] == dict(shared_gene_pairs=451,incompatible=0,disjoint=0,infeasible_pairs=0,infeasible_single_rows=0)
    assert both["adding_BC_validation"]["incompatible"]==340
    return dict(doi="10.1038/s41422-020-0355-0",sources={k:{"url":BASE+n,"sha256":h} for k,(n,h) in NAMES.items()},
        discovery_text="https://pmc.ncbi.nlm.nih.gov/articles/PMC7608385/#Par6",
        validation_text="https://pmc.ncbi.nlm.nih.gov/articles/PMC7608385/#Sec11",
        scope="Nine S5 sheets with target cluster counts mapped to the S4 cell subtype worksheet. Out of scope: Functional annotation, capillary EC, and mixed Other.",
        results=both, compartments=data)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path,help="Local directory holding Qian et al. S4/S5 XLSX files; default is public download.")
    print(json.dumps(run(p.parse_args().source_dir),ensure_ascii=False,indent=2))
