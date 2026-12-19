#!/usr/bin/env python3
"""Audit released digital benchmark tables; never downloads raw biological samples.
Run: python3 verify-audit.py dsim-source.zip. See REPORT.md for pinned upstream.
"""
import argparse
import collections
import csv
import hashlib
import io
import json
from decimal import Decimal
from statistics import median, mean
from zipfile import ZipFile

import numpy as np
import pandas as pd
from sklearn.metrics import accuracy_score, balanced_accuracy_score, mean_squared_error, roc_auc_score
from sklearn.model_selection import GroupKFold, GroupShuffleSplit, KFold, StratifiedKFold

parser = argparse.ArgumentParser()
parser.add_argument("archive")
args = parser.parse_args()
z = ZipFile(args.archive)
prefix = z.namelist()[0].split("/")[0] + "/"
checks = {}

def get(p):
    b = z.read(prefix + p)
    checks[p] = {"size": len(b), "sha256": hashlib.sha256(b).hexdigest()}
    return b

def read(p):
    return csv.reader(io.StringIO(get(p).decode("utf-8-sig"), newline=""))

def ids(path):
    f = read(path)
    next(f)
    return {row[0] for row in f if row}

data_prefix = "Code/Data/"
drugs = ids(data_prefix + "TRAIN/drug_smiles.csv")

def records(path, cell_path):
    cells = ids(data_prefix + cell_path)
    f = read(data_prefix + path)
    assert next(f) == ["Drug1", "Drug2", "Cell_line", "Loewe"]
    rows = [tuple(row[:3]) + (Decimal(row[3]),) for row in f if row]
    assert all(x[3].is_finite() for x in rows)
    ready = [r for r in rows if r[0] in drugs and r[1] in drugs and r[2] in cells]
    return rows, ready

def key(r):
    a, b, c, _ = r
    return (*sorted((a, b)), c)

def rev(r):
    a, b, c, s = r
    return b, a, c, s

def state(s):
    return 1 if s > 10 else 0 if s < 0 else -1

def source_summary(rows, ready):
    count = collections.Counter(key(r) for r in ready)
    return {
        "file_rows": len(rows), "id_ready_rows": len(ready),
        "drugs": len({d for r in ready for d in r[:2]}),
        "cell_lines": len({r[2] for r in ready}),
        "unordered_keys": len(count), "unordered_key_loewes": len({(key(r), r[3]) for r in ready}),
        "distinct_ordered_rows": len(set(ready)),
        "symmetric_self_rows": sum(r[0] == r[1] for r in ready),
        "rows_by_state": dict(sorted(collections.Counter(state(r[3]) for r in ready).items())),
        "unordered_key_multiplicity_hist": dict(sorted(collections.Counter(count.values()).items())),
    }

t0, t = records("TRAIN/train_synergy.csv", "TRAIN/train_cell_exp.csv")
d0, d = records("DRUGCOMB/drugcomb_synergy.csv", "DRUGCOMB/drugcomb_cell_exp.csv")
a0, a = records("AZ_DREAM/AZ_DREAM_synergy.csv", "AZ_DREAM/AZ_DREAM_cell_exp.csv")
for p in ("README.md", "Code/Model Classification/main.py", "Code/Model Regression/main.py",
          "Code/Model Classification/process_data.py", "Code/Model Regression/process_data.py", "requirements.txt"):
    get(p)
n = len(t)//2
same_half_reverse = sum(rev(t[i]) == t[n+i] for i in range(n))
reverse_rows = set(t)
assert t0 == t and len(t) % 2 == 0

# The getData ID encoding is a one-to-one relabeling. Pandas/sklearn select row
# positions only; neither the integer ID values nor molecular features enter here.
raw = pd.DataFrame({"rid": range(len(t)), "Loewe": [float(r[3]) for r in t]})
canonical = ["|".join(key(r)) for r in t]
cls = raw[raw.Loewe.lt(0) | raw.Loewe.gt(10)].copy()
cls["Loewe"] = cls["Loewe"].gt(10).astype(int)

def split(frame, mode):
    if mode == "regression":
        pool = frame.sample(frac=.9, random_state=0)
        hold = frame.drop(pool.index)
        folds = list(KFold(n_splits=5, shuffle=True, random_state=42).split(pool.index))
    else:
        pos, neg = (frame[frame.Loewe.eq(c)] for c in (1, 0))
        ip, ineg = (r.sample(frac=.9, random_state=0) for r in (pos, neg))
        pool = pd.concat([ineg, ip]).sample(frac=1, random_state=0).reset_index(drop=True)
        hold = pd.concat([neg.drop(ineg.index), pos.drop(ip.index)]).sample(frac=1, random_state=0).reset_index(drop=True)
        folds = list(StratifiedKFold(n_splits=5, shuffle=True, random_state=42).split(pool.index, pool.Loewe))
    return pool, hold, folds

def filt_stat(fit, evaluate, mode, metrics=True):
    fr = fit.rid.to_numpy()
    er = evaluate.rid.to_numpy()
    seen_rows = {t[i] for i in fr}
    seen_exact = {(key(t[i]), t[i][3]) for i in fr}
    table = collections.defaultdict(list)
    for i, score in zip(fr, fit.Loewe):
        table[canonical[i]].append(score)
    rows = [t[i] for i in er]
    can = [canonical[i] for i in er]
    known = np.array([r in table for r in can])
    result = {
        "fit_rows": len(fit), "evaluation_rows": len(evaluate),
        "evaluation_unique_triplets": len(set(can)),
        "eval_rows_fit_unordered_key": int(known.sum()),
        "eval_rows_fit_unordered_key_equal_score": sum((key(r), r[3]) in seen_exact for r in rows),
        "eval_rows_fit_reversed_equal_score": sum(r[0] != r[1] and rev(r) in seen_rows for r in rows),
        "eval_rows_fit_ordered_equal_score": sum(r in seen_rows for r in rows),
        "evaluation_only_triplets": len(set(can) - set(table)),
    }
    if metrics and known.any():
        collate = median if mode == "regression" else mean
        fold_values = {k: float(collate(v)) for k, v in table.items()}
        fallback = float(collate(fit.Loewe))
        pred = np.array([fold_values.get(k, fallback) for k in can])
        ground = evaluate.Loewe.to_numpy()
        for title, mask in (("seen_only", known), ("whole_with_train_fallback", np.ones(len(known), dtype=bool))):
            y, p = ground[mask], pred[mask]
            if mode == "regression":
                stat = {"MAE": round(float(np.abs(p-y).mean()), 8),
                        "RMSE": round(float(mean_squared_error(y, p)**.5), 8),
                        "Pearson_r": round(float(np.corrcoef(y, p)[0][1]), 8)}
            else:
                stat = {"AUROC": round(float(roc_auc_score(y, p)), 8),
                        "accuracy_at_gt_half": round(float(accuracy_score(y, p > .5)), 8),
                        "balanced_accuracy_at_gt_half": round(float(balanced_accuracy_score(y, p > .5)), 8)}
            result["lookup_" + title] = stat
    return result

def make_split(frame, mode):
    pool, hold, folds = split(frame, mode)
    res = {"pool_vs_holdout": filt_stat(pool, hold, mode), "folds": []}
    for k, (fi, vi) in enumerate(folds, 1):
        f, v = pool.iloc[fi], pool.iloc[vi]
        res["folds"].append({"fold": k, "fit_vs_validation": filt_stat(f, v, mode),
                             "fit_vs_holdout": filt_stat(f, hold, mode)})
    groups = [canonical[i] for i in frame.rid]
    fit_idx, hold_idx = next(GroupShuffleSplit(n_splits=1, test_size=.10, random_state=0)
                             .split(frame, groups=groups))
    pool_g, hold_g = frame.iloc[fit_idx], frame.iloc[hold_idx]
    inner_groups = [canonical[i] for i in pool_g.rid]
    res["group_split_control"] = {"pool_vs_holdout": filt_stat(pool_g, hold_g, mode, False),
                                   "folds": []}
    for k, (fi, vi) in enumerate(GroupKFold(n_splits=5).split(pool_g, groups=inner_groups), 1):
        f, v = pool_g.iloc[fi], pool_g.iloc[vi]
        res["group_split_control"]["folds"].append({"fold": k,
            "fit_vs_validation": filt_stat(f, v, mode, False),
            "fit_vs_holdout": filt_stat(f, hold_g, mode, False)})
    return res

def ext_eval(train, ext):
    by_key = collections.defaultdict(set)
    ordered = collections.defaultdict(set)
    for r in train:
        by_key[key(r)].add(r[3])
        ordered[r[:3]].add(r[3])
    control = collections.Counter()
    shared = set()
    C = collections.Counter()
    pred, obs = [], []
    for r in ext:
        k, s = key(r), r[3]
        state_x = state(s)
        C[(state_x, "total")] += 1
        if k not in by_key:
            continue
        shared.add(k)
        C[(state_x, "shared_unordered")] += 1
        vals = by_key[k]
        if r[:3] in ordered: control["shared_ordered_key"] += 1
        if r[0] != r[1] and (r[1],r[0],r[2]) in ordered: control["shared_reverse_key"] += 1
        if s in vals:
            control["equal_exact_decimal_score"] += 1
            C[(state_x, "exact_score_match")] += 1
        if s in ordered.get(r[:3], ()):
            control["equal_exact_decimal_score_same_order"] += 1
        if r[0] != r[1] and s in ordered.get((r[1],r[0],r[2]), ()):
            control["equal_exact_decimal_score_reverse_order"] += 1
        nearest = min(abs(s-v) for v in vals)
        for cutoff in ("0.005", "0.05", "0.1", "0.5", "1"):
            if nearest <= Decimal(cutoff):
                control["delta_at_most_" + cutoff] += 1
        if state_x in (0,1):
            compatible = set(state(v) for v in vals) - {-1}
            if compatible:
                control["shared_both_binary_evaluable"] += 1
                if state_x in compatible: control["shared_same_binary_class_available"] += 1
                if 1-state_x in compatible: control["shared_opposite_binary_class_available"] += 1
        obs.append(float(s))
        pred.append(float(np.median([float(v) for v in vals])))
    missing = set(key(r) for r in ext) - shared
    cols = ["shared_ordered_key", "shared_reverse_key", "equal_exact_decimal_score",
            "equal_exact_decimal_score_same_order", "equal_exact_decimal_score_reverse_order",
            "shared_both_binary_evaluable", "shared_same_binary_class_available", 
            "shared_opposite_binary_class_available"] + ["delta_at_most_" + c for c in ("0.005", "0.05", "0.1", "0.5", "1")]
    result = {
        "shared_unordered_keys": len(shared), "external_only_unordered_keys": len(missing),
        "shared_unordered_ext_rows": len(obs),
        "external_only_rows": len(ext)-len(obs),
        "match_counts": {col: control[col] for col in cols},
        "ext_binary_and_neutral": {c: {typ: C[(c,typ)] for typ in 
                                   ("total", "shared_unordered", "exact_score_match")} for c in (-1,0,1)}
    }
    pairs = {k[:2] for k in by_key}
    result["external_only_pair_rows"] = sum(key(r)[:2] not in pairs for r in ext)
    if obs:
        x,y = np.asarray(obs), np.asarray(pred)
        result["shared_score_descriptives_train_median_by_key"] = {
            "Pearson_r": round(float(np.corrcoef(x,y)[0,1]),8),
            "MAE": round(float(np.abs(x-y).mean()),8),
            "RMSE": round(float(np.sqrt(np.square(x-y).mean())),8)
        }
    return result

result = {
    "release_origin": "hanjunwei-lab/DsimSynergy@79cd8da05757f4ccdf82a23bb70d55bcaa3b4caf",
    "inputs": checks,
    "table_sizes": {"training": source_summary(t0,t), "DrugComb": source_summary(d0,d), "AZ-DREAM": source_summary(a0,a)},
    "orientation_augmentation": {
        "half_rows": n, "row_i_and_i_plus_half_exact_reversed_equal_score": same_half_reverse,
        "any_reverse_exact_rows_excluding_self": sum(r[0] != r[1] and rev(r) in reverse_rows for r in t),
        "first_half_ordered_equals_unordered_lexical": sum(r[:2] == key(r)[:2] for r in t[:n]),
    },
    "regression": make_split(raw, "regression"),
    "classification": make_split(cls, "classification"),
    "external_vs_full_released_training": {"DrugComb": ext_eval(t, d), "AZ-DREAM": ext_eval(t, a)},
}
for mode, frame in (("regression",raw), ("classification",cls)):
    pool, hold, folds = split(frame, mode)
    result[mode]["external_by_fit"] = {}
    for label, ext in (("DrugComb", d), ("AZ-DREAM", a)):
        target = ext if mode == "regression" else [r for r in ext if state(r[3]) >= 0]
        states = []
        for fi, _ in folds:
            train = [t[i] for i in pool.iloc[fi].rid]
            seen = {key(r) for r in train}
            exact = {(key(r), r[3]) for r in train}
            states.append({"external_target_rows": len(target), 
                           "seen_key_rows": sum(key(r) in seen for r in target),
                           "equal_exact_score_rows": sum((key(r),r[3]) in exact for r in target)})
        result[mode]["external_by_fit"][label] = states
print(json.dumps(result, ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))
