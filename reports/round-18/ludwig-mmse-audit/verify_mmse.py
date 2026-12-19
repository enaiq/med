#!/usr/bin/env python3
"""Match each published correlation with the official per-feature case count."""
import argparse
from decimal import Decimal
import csv
import hashlib
import json
import os
from pathlib import Path
import urllib.request
import xml.etree.ElementTree as ET

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq
import xlrd

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC6943763.1/"
SHA = {
    "PMC6943763.1.xml": "ba36f85d96dfe66e9ea5b5d8741b37fec35f00de132b6872dc86cb69750a9fc6",
    "mmc2.xls": "ed6bfc93b9115d5caaef09c7cf61514fcb53535e24b4414daaafbc86267fa74b",
    "mmc3.xls": "6ddb4f747990caae1ed31d2d99533f1231cde953774b301299734ba62321f215",
}
PERMUTATIONS = 99999


def fetch(name, source_dir):
    if source_dir:
        path = source_dir / name
        if not path.exists() and name == "PMC6943763.1.xml":
            path = source_dir / "ludwig.xml"
        b = path.read_bytes()
    else:
        with urllib.request.urlopen(BASE + name, timeout=25) as f:
            b = f.read()
    h = hashlib.sha256(b).hexdigest()
    if h != SHA[name]:
        raise ValueError(f"{name}: expected {SHA[name]}, got {h}")
    return b


def sheet(blob):
    return xlrd.open_workbook(file_contents=blob).sheet_by_index(0)


def table_s1(blob):
    s = sheet(blob)
    assert "Table S1" in s.cell_value(0, 0) and "RNU48" in s.cell_value(1, 0)
    assert s.nrows == 468 and s.ncols == 26
    d = pd.DataFrame([s.row_values(i) for i in range(3,s.nrows)],columns=s.row_values(2))
    assert len(d) == 465
    return d


def table_s2(blob):
    s = sheet(blob)
    assert s.name == "cor-res-full"
    assert s.cell_value(2, 1) == "Age" and s.cell_value(2, 7) == "MMSE"
    assert s.row_values(4)[7:13] == ["PCC", "P value", "adj P value", "SCC", "P value", "adj P value"]
    return {s.cell_value(i,0):(i+1,s.row_values(i)[1:13]) for i in range(5,s.nrows)}


def complete_xy(x, y, subset=None):
    mask = x.notna() & y.notna()
    if subset is not None:
        mask &= subset
    return x[mask].to_numpy(), y[mask].to_numpy()


def p_of_r(r, n):
    return float(2*stats.t.sf(abs(r)*np.sqrt((n-2)/(1-r*r)), n-2))


def implied_n(r,p):
    # A real-valued diagnostic under the conventional bivariate t test, not a new sample count.
    f = lambda n:p_of_r(r,n)-p
    if f(3) < 0 or f(1000000000) > 0:
        return None
    return float(brentq(f, 3, 1000000000))


def estimate(x,y,kind):
    u = stats.pearsonr(x,y) if kind=="pearson" else stats.spearmanr(x,y)
    return {"n":int(len(x)),"r":float(u.statistic),"p_raw":float(u.pvalue)}


def permute_fixed_spearman(x,y,seed, draws=PERMUTATIONS):
    # Observed ties use average ranks; permutations keep the original multiset of MMSE ranks.
    a = stats.rankdata(x, method="average")
    b = stats.rankdata(y, method="average")
    a = a - np.mean(a)
    b = b - np.mean(b)
    s = abs(np.dot(a,b))
    cutoff = s - 1e-12 * (1 + s)
    rng = np.random.default_rng(seed)
    count = 0
    for i in range(0,draws,1024):
        n = min(1024,draws-i)
        py = rng.permuted(np.broadcast_to(b,(n,len(b))),axis=1)
        count += int(np.sum(abs(py @ a) >= cutoff))
    return (count+1)/(draws+1)


def adjusted(records, pkey="p_raw", output="p_bh"):
    a = stats.false_discovery_control([d[pkey] for d in records])
    for d,b in zip(records,a):
        d[output] = float(b)


def age_control(all_columns, panel, x, y):
    output = {}
    for k,i in (("pearson",0),("spearman",3)):
        r = []
        for g in all_columns:
            _,par = panel[g]
            a,b = complete_xy(x[g],y)
            n = len(a)
            p_calc = p_of_r(par[i],n)
            r.append({"feature":g,"n":n,"published_r":par[i],"published_p":par[i+1],"p_from_r_and_n":p_calc})
        error = [abs(q["p_from_r_and_n"]-q["published_p"]) for q in r]
        assert max(error) < 1e-12
        output[k] = {"n_range":[min(q["n"] for q in r),max(q["n"] for q in r)],
                     "matched":sum(n<1e-12 for n in error),"max_abs_p_error":max(error),
                     "marker_checks":r}
    return output


def calculate(data, reference, draws):
    biomarkers = list(data.columns[5:])
    raw = data[biomarkers].apply(pd.to_numeric, errors="coerce")
    centered = raw.sub(raw.mean(axis=1),axis=0)
    expression = np.exp2(centered)
    age=pd.to_numeric(data["Age"],errors="coerce")
    mmse=pd.to_numeric(data["MMSE"],errors="coerce")
    eligible=data["Biogroup"].isin(("AD","MCI"))
    full=mmse.notna()
    assert int(full.sum())==292 and int((full&eligible).sum())==161
    by = (data.assign(available=full)
         .groupby(["Cohort","Biogroup"])["available"].agg(["count","sum"]).reset_index())
    cols = [tuple(t) for t in by[["Cohort","Biogroup","count","sum"]].itertuples(index=False,name=None)]
    cohort = [{"site":s,"group":g,"number_in_table_s1":int(n),"number_with_mmse":int(m)} for s,g,n,m in cols]
    common = expression.notna().all(axis=1)
    groups = {
        "all_available":full,
        "AD_and_MCI_available":full&eligible,
        "all_21_markers_complete":full&common,
        "AD_and_MCI_all_21_markers_complete":full&eligible&common,
    }
    records = []
    for k,offset,letter in [("pearson",6,"H"),("spearman",9,"K")]:
        subsection=[]
        for ix,g in enumerate(biomarkers):
            row,val=reference[g]
            xr,yr=complete_xy(expression[g],mmse)
            R,P,B = val[offset:offset+3]
            val_calc=p_of_r(R,len(xr))
            rec = {
                "marker":g,"type":k,
                "table_s2_r_cell":f"{letter}{row}",
                "published_r":R,"published_raw_p":P,"published_BH_p":B,
                "p_from_published_r_at_observed_pooled_n":val_calc,
                "p_lower_bound_at_hypothetical_full_N465":p_of_r(R,465),
                "p_below_bound_465":P<p_of_r(R,465),
                "hypothetical_n_implied_by_p_and_r":implied_n(R,P),
                "analysis":{},
            }
            for j,(a,subset) in enumerate(groups.items()):
                v,w=complete_xy(expression[g],mmse,subset)
                st = estimate(v,w,k)
                if k=="spearman" and draws:
                    st["p_permutation_raw"] = permute_fixed_spearman(v,w,20261219+1000*j+ix,draws)
                rec["analysis"][a]=st
            subsection.append(rec)
        calc_bh = stats.false_discovery_control([r["published_raw_p"] for r in subsection])
        assert max(abs(a-r["published_BH_p"]) for a,r in zip(calc_bh,subsection)) < 1e-12
        for a in groups:
            ls=[r["analysis"][a] for r in subsection]
            adjusted(ls)
            if k=="spearman" and draws:
                adjusted(ls,pkey="p_permutation_raw",output="p_permutation_bh")
        records.extend(subsection)
    outcomes = {}
    for k in ("pearson","spearman"):
        sel=[b for b in records if b["type"]==k]
        sr={r["marker"] for r in sel if r["published_BH_p"]<.05}
        er=max(abs(r["published_r"]-r["analysis"]["all_available"]["r"]) for r in sel)
        assert er < 1e-11
        assert not any(abs(r["published_raw_p"]-r["analysis"]["all_available"]["p_raw"])<1e-10 for r in sel)
        outcomes[k] = {
            "exact_pooled_r_matches_at_1e_minus_11":len(sel),
            "max_pooled_r_error":er,
            "p_inconsistent_at_as_printed_with_pooled_n":len(sel),
            "raw_p_below_full_N465_lower_limit_of_t_formula":sum(r["p_below_bound_465"] for r in sel),
            "published_BH_significant_markers":sorted(sr),
            "analyses":{},
        }
        for a in groups:
            sg={r["marker"] for r in sel if r["analysis"][a]["p_bh"]<.05}
            ns = [r["analysis"][a]["n"] for r in sel]
            grp={
                "n_range":[min(ns),max(ns)],"significant":sorted(sg),
                "overlap_with_published_significant":sorted(sr&sg),
                "classified_as_significant_only_in_print":sorted(sr-sg),
                "classified_as_significant_only_on_recalculation":sorted(sg-sr),
            }
            if k=="spearman" and draws:
                grp["spearman_permutation_BH_significant"] = sorted(
                    r["marker"] for r in sel if r["analysis"][a]["p_permutation_bh"]<.05)
            outcomes[k]["analyses"][a]=grp
    return {"cohort_mmse_counts":cohort,"s1_metadata_rows":len(data),
            "age_same_table_p_from_reported_r_and_actual_n_positive_control":age_control(biomarkers,reference,expression,age),
            "per_analysis_mmse_participant_counts_before_marker_missingness":{k:int(v.sum()) for k,v in groups.items()},
            "permutation_draws_per_marker_and_cohort":draws,
            "permutation_seed_base":20261219,
            "results":outcomes,
            "all_markers":records}


def write_csv(result, p):
    rows=[]
    for rec in result["all_markers"]:
        row={k:v for k,v in rec.items() if k!="analysis"}
        for k,cols in rec["analysis"].items():
            row.update({f"{k}_{a}":b for a,b in cols.items()})
        rows.append(row)
    cols=list(dict.fromkeys(k for r in rows for k in r))
    with p.open("w",newline="",encoding="utf-8") as f:
        w = csv.DictWriter(f,fieldnames=cols,lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main_table_check(reference):
    path = Path(__file__).with_name("table1-mmse-print.csv")
    with path.open(newline="", encoding="utf-8") as f:
        main = list(csv.DictReader(f))
    assert len(main) == 21
    checks = []
    for row in main:
        k = row["marker"]
        _, vals = reference[k]
        a = []
        for col, i in [("raw_p_as_printed", 7), ("bh_p_as_printed", 8)]:
            value = Decimal(row[col])
            half = (Decimal(10) ** value.as_tuple().exponent) / 2
            original = Decimal(str(vals[i]))
            assert abs(value-original) <= half, (k, col, value, original)
            a.append(True)
        checks.append(k)
    return {"paper_pdf_page_zero_index":4,"paper_printed_page":434,
            "manual_print_transcription":"table1-mmse-print.csv",
            "matches_to_available_print_precision":len(checks)*2,
            "values_compared":len(checks)*2,
            "original_pdf":BASE+"PMC6943763.1.pdf",
            "original_pdf_sha256":"0014ccfc0e9b8c109e58a428b1f66bd0bd675c107276890360333ad8578bc7c6"}


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path,help="Cached version-of-record sources")
    p.add_argument("--comparisons",type=Path,help="Write one aggregate row per marker and method")
    p.add_argument("--skip-permutation",action="store_true")
    a=p.parse_args()
    xml=ET.fromstring(fetch("PMC6943763.1.xml",a.source_dir))
    text=" ".join(" ".join(xml.itertext()).split())
    assert "in case of AD and MCI with the MMSE" in text
    assert "ten miRNAs were significantly correlated with the MMSE value" in text
    d=table_s1(fetch("mmc2.xls",a.source_dir))
    v=table_s2(fetch("mmc3.xls",a.source_dir))
    result={"source_sha256":{BASE+k:x for k,x in SHA.items()}, "published_main_table1_mmse_crosscheck":main_table_check(v), **calculate(d,v,0 if a.skip_permutation else PERMUTATIONS)}
    if a.comparisons:
        write_csv(result,a.comparisons)
    print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
