#!/usr/bin/env python3
"""Read-only replication of the published CD8 marker tables; Python 3.9+ stdlib."""
import argparse
from collections import defaultdict
from decimal import Decimal
from hashlib import sha256
from io import BytesIO
from itertools import combinations
import json
from pathlib import Path
import posixpath
from urllib.request import urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC8149399.1/"
SOURCES = {
    18: ("S5", "78c31246db57e253afa30af5f670c5213cc2a3e637d6b0fd3be8801691448b22"),
    19: ("S6", "577df08f58bc576c1d9e1a8e75d5a0595703fe7caf9297859f14c2fc38e7416a"),
    23: ("S10", "b1a6aac4ba8b7d5cbb5b3656ed4e77e8d4e814e0bfa34238665b3388ff9d691a"),
    25: ("S12", "bf1d3c540fd109720c1d8e3e487d679ce9db513fe193c0e7d1eccb11c484721c"),
    27: ("S14", "d20e7bd3be5bc2ade73d979549e87c6afa63a31dd85a6874548ccc8c43c17750"),
}
FIELDS = ("p_val", "avg_logFC", "pct.1", "pct.2", "p_val_adj")
SUMMARY = FIELDS[1:4]

def load(source_dir, name, expected_hash):
    if source_dir is None:
        with urlopen(BASE + name, timeout=35) as response:
            data = response.read()
    else:
        data = (source_dir / name).read_bytes()
    digest = sha256(data).hexdigest()
    if digest != expected_hash:
        raise ValueError(f"Source revision mismatch: {name}: {digest}")
    return data

def xml_workbook(data):
    with ZipFile(BytesIO(data)) as z:
        rels = {x.get("Id"): x.get("Target") for x in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        strings = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")):
                strings.append("".join(t.text or "" for t in si.findall(".//{*}t")))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        for s in wb.findall(".//{*}sheet"):
            rid = next(v for k, v in s.attrib.items() if k.endswith("}id"))
            dest = rels[rid]
            name = dest.lstrip("/") if dest.startswith("/") else posixpath.join("xl", dest)
            vals = []
            for _, row in ET.iterparse(BytesIO(z.read(name)), events=("end",)):
                if not row.tag.endswith("}row"):
                    continue
                rv = {}
                for c in row.findall("{*}c"):
                    value, typ = c.findtext("{*}v"), c.get("t")
                    col = c.get("r").rstrip("0123456789")
                    if typ == "inlineStr":
                        rv[col] = "".join(t.text or "" for t in c.findall(".//{*}t"))
                    elif value is not None:
                        rv[col] = strings[int(value)] if typ == "s" else (Decimal(value) if typ in (None, "n") else value)
                vals.append((int(row.get("r")), rv))
                row.clear()
            yield s.get("name"), vals

def extract(rows):
    header = None
    for i, row in rows:
        if i > 4:
            break
        if all(k in row.values() for k in FIELDS):
            cells = list(row.items())
            p = next(j for j, (_, v) in enumerate(cells) if v == "p_val")
            columns = {"p_val": cells[p][0]}
            columns.update({key: next(col for col, val in cells[p+1:] if val == key) for key in FIELDS[1:]})
            header = i
            break
    if header is None:
        return []
    out = []
    for n, row in rows:
        gene = row.get("A")
        sig = [row.get(columns[k]) for k in SUMMARY]
        if n > header and isinstance(gene, str) and gene and all(isinstance(x, Decimal) for x in sig):
            out.append((gene, n, {k: row.get(col) for k, col in columns.items()}))
    return out

def fingerprint(rows):
    out = defaultdict(set)
    for gene, _, data in rows:
        out[gene].add(tuple(data[k] for k in SUMMARY))
    return out

def run(source_dir):
    tables, mappings, labels, widths, excluded = {}, {}, {}, {}, {}
    for suffix, (table_num, digest) in SOURCES.items():
        name = f"41421_2021_271_MOESM{suffix}_ESM.xlsx"
        data = load(source_dir, name, digest)
        mappings[table_num] = dict(url=BASE+name, sha256=digest, bytes=len(data))
        for title, rows in xml_workbook(data):
            markers = extract(rows)
            if markers:
                key = (table_num, title)
                tables[key] = markers
                labels[key] = (rows[0][1].get("A") if rows and rows[0][0] == 1 else None)
                if key in (("S12", "Table S12-3"), ("S12", "Table S12-4")):
                    numeric = [(i, row) for i, row in rows if all(isinstance(row.get(c), Decimal) for c in "BCDEF")]
                    widths[key] = len(numeric)
                    text_rows = {i for _, i, _ in markers}
                    excluded[key] = [dict(gene_cell=f"A{i}", stored_value=row.get("A"))
                                     for i, row in numeric if i not in text_rows]
    fp = {key: fingerprint(rows) for key, rows in tables.items()}
    pos, comparable, gene_links = [], 0, 0
    for (one, a), (two, b) in combinations(fp.items(), 2):
        shared = set(a) & set(b)
        comparable += bool(shared)
        gene_links += len(shared)
        both = sorted(g for g in shared if a[g] & b[g])
        if both:
            pos.append(dict(left=one, right=two, common_gene_count=len(shared), triad_matches=both))
    a, b = ("S12", "Table S12-3"), ("S12", "Table S12-4")
    lhs, rhs = tables[a], tables[b]
    right = {g: (rank, i, row) for rank, (g, i, row) in enumerate(rhs, 1)}
    left_genes, right_genes = [g for g, *_ in lhs], [g for g, *_ in rhs]
    assert len(set(left_genes)) == len(lhs) and len(right) == len(rhs)
    matches = []
    for rank, (g, i, row) in enumerate(lhs, 1):
        r_rank, j, other = right[g]
        matches.append(dict(gene=g, left_row=i, right_row=j, right_rank=r_rank, left=row, right=other))
    equal = {k: sum(m["left"][k] == m["right"][k] for m in matches) for k in FIELDS}
    ratios = [m["right"]["p_val"]/m["left"]["p_val"] for m in matches]
    cut = [g for g, i, row in rhs if row["avg_logFC"] >= Decimal("0.25")]
    assert len(lhs) == 15 and len(rhs) == 3743 and len(cut) == 15 and set(cut) == set(left_genes)
    assert equal == dict(zip(FIELDS, (0, 15, 15, 15, 0)))
    assert len(tables) == 43 and len(pos) == 1 and pos[0]["left"] == a and pos[0]["right"] == b
    s12_n = sum(k[0]=="S12" for k in tables)
    return dict(
        doi="10.1038/s41421-021-00271-4", sources=mappings, tables=dict(
        left=dict(sheet=a[1], label=labels[a], numeric_data_rows=widths[a], text_gene_rows=len(lhs), dropped_from_text_join=excluded[a]),
        right=dict(sheet=b[1], label=labels[b], numeric_data_rows=widths[b], text_gene_rows=len(rhs), dropped_from_text_join=excluded[b])),
        equal_counts=equal, marker_rows=matches, right_p_over_left_p=dict(min=min(ratios),max=max(ratios)),
        right_high_logFC=dict(descriptive_cutoff=Decimal("0.25"), count=len(cut), exact_gene_set=set(cut)==set(left_genes)),
        same_order_prefix=next((i for i,(g,h) in enumerate(zip(left_genes,right_genes)) if g!=h),len(lhs)),
        controls=dict(total_tables=len(tables), total_pairs=len(tables)*(len(tables)-1)//2,
        same_supplement_tables=s12_n, same_supplement_pairs=s12_n*(s12_n-1)//2,
        tables_by_supplement={k:sum(a[0]==k for a in tables) for k in mappings},
        pairs_with_shared_genes=comparable, sum_shared_gene_counts=gene_links,
        matching_pairs=pos))

if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-dir", type=Path, help="Use the five publisher XLSX files from this directory instead of fetching them.")
    args = parser.parse_args()
    print(json.dumps(run(args.source_dir), ensure_ascii=False, indent=2, default=str))
