#!/usr/bin/env python3
"""Reproduce all P_FWER ordering checks on the public article's original S3–S5."""
import argparse
from collections import defaultdict
import csv
from decimal import Decimal
from hashlib import sha256
from io import BytesIO, StringIO
from itertools import combinations
import json
from pathlib import Path
from urllib.request import urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13853813.1/"
SOURCES = {
    "S3": ("40035_2026_603_MOESM2_ESM.csv", "bbba906ed7150f24d01c65fc2ef1ecbb07d9e76dba097729e1f83405221989c1"),
    "S4": ("40035_2026_603_MOESM3_ESM.xlsx", "1b99c64f74c17490328d9c8338c251d93c398269f055782697174626caa93775"),
    "S5": ("40035_2026_603_MOESM4_ESM.xlsx", "df4cc1db91440d395a72dfa3b380620eb3c485bdeaaf29f9c1ffd414aa521d98"),
}
THRESHOLD = Decimal("0.05")

def load(key, src_dir):
    name, digest=SOURCES[key]
    if src_dir:
        b=(src_dir/name).read_bytes()
    else:
        with urlopen(BASE+name,timeout=35) as r:
            b=r.read()
    if sha256(b).hexdigest() != digest:
        raise ValueError(f"Source revision mismatch: {name}")
    return b

def xlsx(b):
    with ZipFile(BytesIO(b)) as z:
        strings=[]
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")):
                strings.append("".join(x.text or "" for x in si.findall(".//{*}t")))
        s=ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        for row in s.findall(".//{*}row"):
            values={}
            for c in row.findall("{*}c"):
                col=c.get("r").rstrip("0123456789"); v=c.findtext("{*}v"); kind=c.get("t")
                if kind=="inlineStr":
                    values[col]="".join(x.text or "" for x in c.findall(".//{*}t"))
                elif v is not None:
                    values[col]=strings[int(v)] if kind=="s" else (Decimal(v) if kind in (None,"n") else v)
            yield int(row.get("r")),values

def cf(row, abs_transform):
    return abs(row["statistic"]) if abs_transform else row["statistic"]

def comparisons(rows, abs_transform, p="p_fwer"):
    ordered=sorted(rows,key=lambda x:cf(x,abs_transform))
    checked, inversion = 0,[]
    for a,b in combinations(ordered,2):
        if cf(a,abs_transform)==cf(b,abs_transform):continue
        checked+=1
        if b[p]>a[p]:
            inversion.append(dict(less_extreme=a,more_extreme=b,p_increase=b[p]-a[p]))
    return checked,inversion

def min_changes_nonincreasing(rows, abs_transform):
    ordered=sorted(rows,key=lambda x:cf(x,abs_transform))
    assert len({cf(x,abs_transform) for x in ordered}) == len(ordered)
    best=[]
    for j,b in enumerate(ordered):
        best.append(1+max((best[i] for i in range(j) if ordered[i]["p_fwer"]>=b["p_fwer"]),default=0))
    return len(ordered)-max(best)

def holm_count(rows):
    raw=sorted(x["p_raw"] for x in rows)
    n=0
    for i,p in enumerate(raw):
        if p*(len(raw)-i)>=THRESHOLD:break
        n+=1
    return n

def extract(key, contents):
    g=defaultdict(list)
    header=dict(xlsx(contents))[1]
    assert header["A"]=="Region" and header["B"]=="Variable"
    assert header["C"]==("R" if key=="S4" else "F_stat")
    assert (header["D"],header["E"])==("P_uncorrected","P_FWER") if key=="S4" else (header["E"],header["F"])==("P_uncorrected","P_FWER")
    for i,r in xlsx(contents):
        if i<2: continue
        cr,cp = ("D","E") if key=="S4" else ("E","F")
        if cr not in r or cp not in r:continue
        g[r["B"]].append(dict(region=r["A"],xlsx_row=i,statistic=r["C"],p_raw=r[cr],p_fwer=r[cp]))
    assert len(g)==(3 if key=="S4" else 13)
    assert all(len(v)==len({r["region"] for r in v})==104 for v in g.values())
    return g

def summarize(key, rows):
    useabs=key=="S4"
    comparisons_n, inv=comparisons(rows,useabs)
    _, rawinv=comparisons(rows,useabs,"p_raw")
    signed = len(comparisons(rows,False)[1]) if useabs else None
    severe=sorted(inv,key=lambda x:x["p_increase"],reverse=True)
    sig=[x for x in rows if x["p_fwer"]<THRESHOLD]
    tested_sig,significant_inversions=comparisons(sig,useabs)
    return dict(
        rows=len(rows), pairwise_checks=comparisons_n, p_fwer_inversions=len(inv), p_raw_inversions=len(rawinv),
        signed_ranking_inversions=signed, p_fwer_gap_at_least_point01=sum(x["p_increase"]>=Decimal(".01") for x in inv),
        p_fwer_min_rows_removed_to_restore_order=min_changes_nonincreasing(rows,useabs),
        p_fwer_below_raw=sum(x["p_fwer"]<x["p_raw"] for x in rows),
        p_fwer_outside_permutation_grid=sum(abs(x["p_fwer"] * 1000 - (x["p_fwer"] * 1000).to_integral_value()) > Decimal("1e-10") for x in rows),
        crossing_significance_threshold=sum(x["less_extreme"]["p_fwer"]<THRESHOLD<=x["more_extreme"]["p_fwer"] for x in inv),
        significant_p_fwer=sum(x["p_fwer"]<THRESHOLD for x in rows),
        significant_p_raw=sum(x["p_raw"]<THRESHOLD for x in rows), significant_holm_from_raw=holm_count(rows),
        minimum_raw_p=min(x["p_raw"] for x in rows),
        highest_inversions=severe[:3],
        significant_pairwise_checks=tested_sig, significant_subset_inversions=len(significant_inversions))

def s3_control(raw):
    results={}
    for r in csv.DictReader(StringIO(raw.decode("utf-8-sig"))):
        if r["SelectedRegions"]=="None":
            results[r["Score"]]=dict(regions=0,paired=0,inversions=0)
            continue
        locs=r["SelectedRegions"].split(", ")
        xs=[Decimal(x) for x in r["Coefficients"].split(", ")]
        ps=[Decimal(x) for x in r["FWER_pvals"].split(", ")]
        assert len(locs)==len(xs)==len(ps)
        n,bad=comparisons([dict(region=d,statistic=a,p_fwer=b) for d,a,b in zip(locs,xs,ps)],True)
        results[r["Score"]]=dict(regions=len(locs),paired=n,inversions=len(bad))
    return results

def synthetic():
    null=[Decimal(i) for i in range(1,1001)]
    obs=[Decimal(i) for i in (1,4,90,175,336,620,999)]
    ok=[dict(statistic=x,p_fwer=Decimal(sum(z>x for z in null))/len(null)) for x in obs]
    pairs,hits=comparisons(ok,False)
    assert not hits
    wrong=[dict(r) for r in ok]
    wrong[3]["p_fwer"],wrong[4]["p_fwer"]=wrong[4]["p_fwer"],wrong[3]["p_fwer"]
    bad_n=len(comparisons(wrong,False)[1])
    assert bad_n==1
    return dict(shared_maxima_count=len(null),negative_control_pairs=pairs,negative_control_inversions=0,
                swapped_neighboring_labels_inversions=bad_n)

def run(src_dir):
    inputs={k:load(k,src_dir) for k in SOURCES}
    found={}
    for key in ("S4","S5"):
        families={name:summarize(key,rows) for name,rows in extract(key,inputs[key]).items()}
        summary={k:sum(x[k] for x in families.values()) for k in
                 ("rows","pairwise_checks","p_fwer_inversions","p_raw_inversions","p_fwer_gap_at_least_point01",
                  "p_fwer_min_rows_removed_to_restore_order","p_fwer_below_raw","p_fwer_outside_permutation_grid",
                  "crossing_significance_threshold","significant_p_fwer","significant_p_raw","significant_holm_from_raw")}
        summary["families_with_inversions"]=sum(v["p_fwer_inversions"]>0 for v in families.values())
        found[key]=dict(summary=summary,families=families)
    assert found["S4"]["summary"]["p_fwer_inversions"]==280
    assert found["S5"]["summary"]["p_fwer_inversions"]==2475
    assert found["S5"]["families"]["Braak"]["significant_subset_inversions"]==10
    braak={z["xlsx_row"]:z for z in extract("S5",inputs["S5"])["Braak"]}
    fig3b_explicit_pair=[braak[141],braak[144]]
    assert len(comparisons(fig3b_explicit_pair,False)[1])==1
    assert all(x["summary"]["p_raw_inversions"]==0 for x in found.values())
    assert sum(x["summary"]["p_fwer_min_rows_removed_to_restore_order"] for x in found.values())==558
    return dict(
        doi="10.1186/s40035-026-00603-y",
        main_text="https://link.springer.com/article/10.1186/s40035-026-00603-y",
        method_locator="https://pmc.ncbi.nlm.nih.gov/articles/PMC13853813/#Sec22",
        sources={k:dict(url=BASE+s[0],sha256=s[1],bytes=len(inputs[k])) for k,s in SOURCES.items()},
        test="Within the same predictor, a single common null distribution of maximum statistics makes P_FWER a non-increasing function of observed test strength; Table S4 ranks by abs(R), also testing the signed ranking separately; Table S5 by F.",
        alpha_strict=THRESHOLD, synthetic_controls=synthetic(), s3_coefficients_control=s3_control(inputs["S3"]),
        tables=found,
        published_figure_3b_example=dict(
          figure="https://pmc-oa-opendata.s3.amazonaws.com/PMC13853813.1/40035_2026_603_Fig3_HTML.webp",
          figure_sha256="51e1ec9919a3902a62b19b1bfe73c5a371999a9184972c421e48fbde9de994e6",
          matched_S5_rows=fig3b_explicit_pair))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path,help="Local directory holding supplementary CSV/XLSX files instead of public downloads.")
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    s=json.dumps(run(a.source_dir),ensure_ascii=False,indent=2,default=str)
    if a.output: a.output.write_text(s+"\n")
    else: print(s)
