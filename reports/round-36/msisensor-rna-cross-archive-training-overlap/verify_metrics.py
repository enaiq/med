#!/usr/bin/env python3
"""Reproduce all primary continuous and binary-input AUCs in Tables S7 and S9."""
import argparse
import hashlib
import io
import json
import statistics
import urllib.request
from collections import defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from openpyxl import load_workbook

HERE = Path(__file__).resolve().parent
META = json.loads((HERE / "metric-sources.json").read_text(encoding="utf-8"))
POS = "MSI-H"


def load(key, directory):
    src = META["files"][key]
    if directory:
        raw = (directory / src["name"]).read_bytes()
    else:
        with urllib.request.urlopen(src["url"], timeout=70) as response:
            raw = response.read()
    assert hashlib.sha256(raw).hexdigest() == src["sha256"], key
    return raw


def xls(sup, n):
    with ZipFile(io.BytesIO(sup)) as z:
        raw = z.read(f"Table S{n}-done.xlsx")
    w = load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
    try:
        return [(i, r) for i, r in enumerate(w.active.values, 1) if i >= 4 and r[0] is not None]
    finally:
        w.close()


def summary(rs, truth, label, score):
    assert set(r[truth] for r in rs) == {"MSI-H", "MSS"}
    assert all(r[label] in {"MSI-H", "MSS"} for r in rs)
    p = [r for r in rs if r[truth] == POS]
    n = [r for r in rs if r[truth] != POS]
    tp, tn = sum(x[label] == POS for x in p), sum(x[label] != POS for x in n)
    fp, fn = len(n) - tn, len(p) - tp
    sens, spec = tp / len(p), tn / len(n)
    pred = (lambda x: x[label] == POS) if score is None else (lambda x: x[score])
    v1, v0 = [pred(r) for r in p], [pred(r) for r in n]
    auc = (sum(a > b for a in v1 for b in v0) + 0.5 * sum(a == b for a in v1 for b in v0)) / (len(p)*len(n))
    hard_auc = (sens + spec) / 2
    if score is None:
        assert abs(auc - hard_auc) < 1e-14
    return dict(N=len(rs), TP=tp, TN=tn, FP=fp, FN=fn, AUC=auc, HardAUC=hard_auc,
                Accuracy=(tp + tn) / len(rs), F1=2*tp/(2*tp + fp + fn),
                Specificity=spec, Sensitivity=sens, Precision=tp/(tp+fp) if tp+fp else None)


def compare(row, observed):
    keys = ("AUC", "F1", "Accuracy", "Specificity", "Sensitivity", "Precision")
    for pos, k in enumerate(keys, 4):
        if observed[k] is None:
            assert row[pos] == "NA"
        else:
            assert abs(row[pos] - observed[k]) < 1e-12


def averages(rs):
    out = {}
    for m in ("AUC", "HardAUC", "Accuracy", "F1", "Sensitivity", "Specificity", "Precision"):
        ns = [r[m] for r in rs if r[m] is not None]
        out[m] = statistics.mean(ns) if ns else None
    return out


def main(directory):
    art = ET.fromstring(load("article", directory))
    p = ["".join(t.itertext()) for t in art.findall(".//body//p")]
    a = next(t for t in p if t.startswith("For microarray data, we computed"))
    b = next(t for t in p if t.startswith("To evaluate the performance using bulk RNA-seq data, we compared"))
    assert "0.628 in PreMSIm-split mode and an AUC value of 0.912 in PreMSIm-all mode" in a
    ap = {"sensitivity": [0.968, 0.912, 0.384], "specificity":[0.843, 0.912, 0.873]}
    bp = {"sensitivity": [0.951,0.973,0.834,0.250], "specificity":[1.000,0.923,0.906,0.750]}
    for t, z in ((a,ap),(b,bp)):
        assert all(f"{v:.3f}" in t for vs in z.values() for v in vs)
    old = load("premsim_code", directory).decode().splitlines()
    assert "prob = TRUE" in old[35] and "MSI_status = knn.pred" in old[36]
    sup = load("supplement", directory)
    s6 = defaultdict(list)
    for _,r in xls(sup,6):
        s6[r[4]].append(r)
    a_cols = {"MSIsensor-RNA":(7,6), "PreMSIm-split":(8,None), "PreMSIm-all":(9,None)}
    b_cols = {"MSIsensor-RNA (tumor-specific model)":(7,6), "MSIsensor-RNA (MSI-popular model)":(9,8),
              "PreMSIm-split":(10,None), "PreMSIm-all":(11,None)}
    counts = defaultdict(int)
    a_res = defaultdict(list)
    detail = []
    a_table = {}
    for number,r in xls(sup,7):
        if number >= 40:
            a_table[r[2]] = {k:r[i] for k,i in (("AUC",4),("Specificity",7),("Sensitivity",8))}
            continue
        acc = r[0].split("_")[0]
        model = r[2]
        label, score = a_cols[model]
        result = summary(s6[acc], 3, label, score)
        compare(r, result)
        assert r[1] == result["N"]
        counts[f"S7_{'binary' if score is None else 'numeric'}_verified"] += 1
        detail.append(dict(table="S7",row=number,cohort=acc,method=model,metrics=result))
        a_res[model].append((acc,result))
    b_res = defaultdict(list)
    s8 = defaultdict(list)
    b_table = {}
    for _,r in xls(sup,8):
        s8[r[3],r[2]].append(r)
    pooled = []
    for number,r in xls(sup,9):
        if number >= 32:
            model, = [x for x in b_cols if x in r[0]]
            b_table[model] = {k:r[i] for k,i in (("AUC",4),("Specificity",7),("Sensitivity",8))}
            continue
        cohort,_,model,cancer,*_ = r
        label,score = b_cols[model]
        result = summary(s8[cohort,cancer],4,label,score)
        compare(r,result)
        assert r[1] == result["N"]
        counts[f"S9_{'binary' if score is None else 'numeric'}_verified"] += 1
        detail.append(dict(table="S9",row=number,cohort=cohort,cancer=cancer,method=model,metrics=result))
        if cohort != "TCGA":
            b_res[model].append(result)
    for model,(label,score) in b_cols.items():
        val = [r for (cohort,_),rs in s8.items() if cohort!="TCGA" for r in rs]
        pooled.append(dict(model=model,metrics=summary(val,4,label,score)))
    a_avg = {k: averages([r for _,r in v]) for k,v in a_res.items()}
    a_omit = {k: averages([r for acc,r in v if acc != "GSE39084"]) for k,v in a_res.items()}
    b_avg = {k: averages(rs) for k,rs in b_res.items()}
    for restored, printed in ((a_avg,a_table),(b_avg,b_table)):
        for m,vs in printed.items():
            for k,v in vs.items():
                assert abs(restored[m][k]-v)<1e-12
    assert dict(counts)=={"S7_binary_verified":24,"S7_numeric_verified":12,"S9_binary_verified":14,"S9_numeric_verified":14}
    return dict(metric_matches=counts, S7_each_study=detail[:36], S9_each_stratum=detail[36:],
                S7_unweighted_mean=a_avg, S7_unweighted_mean_without_GSE39084=a_omit,
                S9_unweighted_mean_over_four_external_strata=b_avg, S9_external_pool=pooled,
                body_Microarray=dict(order=list(a_cols),reported_AUC=[.952,.628,.912],**ap),
                body_BulkRNA=dict(order=list(b_cols),reported_AUC=[.997,.985,.870,.500],**bp))

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    a=p.parse_args()
    print(json.dumps(main(a.source_dir),sort_keys=True,indent=2))
