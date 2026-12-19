#!/usr/bin/env python3
"""Audit the published inMTSCCA simulation and signed score of the BioCode demo."""
import argparse
from collections import Counter
import hashlib
import io
import json
import os
from pathlib import Path
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

# One BLAS thread is enough for the short reference calculation.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy.io import loadmat
from scipy.linalg import solve
from scipy.special import betaln

ARCHIVE_SHA = "ceaa710cbf4c01af335172a4a0e6685520fc30f3866ec64798cd16364272b7a6"
XML_LINK = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10634656.1/PMC10634656.1.xml"
XML_SHA = "5dc3661e6ce25fc053beec12052fcd92564b39fd81be7517d55137821950b68f"
FILES = {
    "example.m": "05d62d79ceddd72c1e28d2afd89798b69cd25cd171dc2bba49733838fd4619a1",
    "hocMTSCCA.m": "628bb2fe8f1d19e35e5026c79c5c1ab6ca80542e261fe7f6e31ccef27f262c6e",
    "pcMTSCCA.m": "c58f8c7b534e5464460a14347f7633b9a3f54270e2e368d5b18b44a428b5b937",
    "Synthetic_Data.mat": "932d65232750f377a0bbdd6e2fa78557770193450323acb16c93efb463aa7906",
}
BLOCKS = {
    "dataset1_and_2": [
        (0, 50, 1, 50, 0, 50, -1, 50, 0, 50),
        (0, 30, -1, 40, 0, 50),
        (0, 50, 1, 50, 0, 50),
        (0, 40, 2, 60, 0, 100),
    ],
    "dataset3": [
        (0, 40, -1, 50, 0, 110, 1, 50),
        (0, 40, 1, 40, 0, 40),
        (0, 40, 2, 50, 0, 60),
        (0, 50, 3, 100, 0, 50),
    ],
    "dataset4": [
        (0, 200, -1, 200, 0, 400),
        (0, 300, 1, 150, 0, 150),
        (0, 200, -2, 200, 0, 400),
        (0, 300, 1, 300, 0, 300),
    ],
}


def check(blob, sha):
    got = hashlib.sha256(blob).hexdigest()
    if got != sha:
        raise ValueError(f"Expected {sha}, got {got}")
    return blob


def archive_files(path):
    z = zipfile.ZipFile(io.BytesIO(check(path.read_bytes(), ARCHIVE_SHA)))
    return {
        f: check(z.read(next(n for n in z.namelist() if n.endswith("/" + f) and
                              "/tensor_toolbox-master/" not in n)), s)
        for f, s in FILES.items()
    }


def parse_table1(xml):
    t = ET.fromstring(xml).find(".//table-wrap[@id='t0005']")
    rows = []
    for tr in t.findall(".//tr"):
        row = [" ".join("".join(c.itertext()).split()) for c in tr if c.tag in ("td", "th")]
        if row:
            rows.append(row)
    count = 0
    for i, row in enumerate(rows):
        if row[0] == "Testing sets":
            count = i
            break
    assert count > 0
    out = {}
    for row in rows[count + 1:]:
        vals = [float(re.match(r"[0-9.]+", v).group()) for v in row[1:]]
        assert len(vals) == 12
        out[row[0]] = {
            "dataset1": vals[:3], "dataset2": vals[3:6],
            "dataset1_minus_dataset2": [round(a - b, 4) for a, b in zip(vals[:3], vals[3:6])],
        }
    assert len(out) == 5
    return out


def weights(blocks):
    return [np.repeat(v[::2], v[1::2]) for v in blocks]


def fit_column_stats(x):
    mean = x.mean(axis=0)
    scale = np.linalg.norm(x - mean, axis=0) + np.finfo(float).eps
    return mean, scale


def normalize(x):
    mean, scale = fit_column_stats(x)
    return (x - mean) / scale


def adjacent_completion(innovations, u):
    """One fixed PSD covariance completion: Markov construction with the stated adjacent entries."""
    x = innovations.copy()
    rho = np.exp(-abs(np.diff(u)))
    for j, c in enumerate(rho, 1):
        x[:, j] = c * x[:, j - 1] + np.sqrt(1 - c**2) * x[:, j]
    return x


def explained(parts):
    return [float(np.sum(s*s) / np.sum(e*e)) for s,e in parts]


def generate_1_2():
    n = 200
    r = np.random.default_rng(1729)
    u, v1, v2, v3 = weights(BLOCKS["dataset1_and_2"])
    z = r.standard_normal(n)
    raw = [(z[:, None] * q[None, :], r.standard_normal((n, len(q)))) for q in (u, v1, v2, v3)]
    raw[0] = (raw[0][0], adjacent_completion(raw[0][1], u))
    s1 = [(s * np.sqrt(.05), e * np.sqrt(.05)) for s, e in raw]
    s2 = [(s * np.sqrt(.2), e * np.sqrt(.2)) for s, e in raw]
    control = [(s*np.sqrt(.05), e*np.sqrt(.2)) for s, e in raw]
    d1 = [s + e for s, e in s1]
    d2 = [s + e for s, e in s2]
    dc = [s + e for s, e in control]
    summary = {
        "seed": 1729,
        "model_sigma": [.05, .2],
        "matrices": ["X", "Y1", "Y2", "Y3"],
        "population_energy_snr_ratio": [0.4, 1/3, 1/3, 1.2],
        "realized_energy_snr_under_sigma_005": explained(s1),
        "realized_energy_snr_under_sigma_020": explained(s2),
        "positive_control_only_residual_sigma_020_snr": explained(control),
        "maximum_abs_difference_after_multiplying_sigma_005_input_by_two": [
            float(np.max(abs(2 * a - b))) for a,b in zip(d1,d2)],
        "maximum_abs_difference_of_separately_normalized_inputs": [
            float(np.max(abs(normalize(a) - normalize(b)))) for a,b in zip(d1, d2)],
        "positive_control_max_column_normalized_difference": [
            float(np.max(abs(normalize(a) - normalize(b)))) for a,b in zip(d1, dc)],
    }
    assert max(summary["maximum_abs_difference_after_multiplying_sigma_005_input_by_two"]) < 1e-14
    assert max(summary["maximum_abs_difference_of_separately_normalized_inputs"]) < 1e-14
    assert np.allclose(np.array(explained(control)) * 4, explained(s1))
    assert min(summary["positive_control_max_column_normalized_difference"]) > .01
    return d1,d2,dc,summary


def corr(x,y):
    x=x-np.mean(x); y=y-np.mean(y)
    return np.dot(x,y)/(np.linalg.norm(x)*np.linalg.norm(y))


def corrs(x, ys, U, V):
    return np.array([corr(x @ U[:,j], y @ v) for j,(y,v) in enumerate(zip(ys,V))])


def norm_w(w, data):
    s = np.linalg.norm(data @ w)
    if s <= 0:
        raise ValueError("nonpositive projection norm")
    return w / s


def fit(data, method, omega_hoc=1.0):
    """Independent direct translation of BioCode .m update equations (max 100; tol 1e-5)."""
    X, *Y = data
    ep = np.finfo(float).eps
    XX = X.T @ X
    XY = [X.T @ y for y in Y]
    YY = [y.T @ y for y in Y]
    beta, lambda_u = .1, .1
    lam = (.3,.3,.5) if method == "pc" else (.1,.2,.2)
    if method == "hoc" and omega_hoc:
        # Matrix product equivalent to the centered outer-product mean, Eq. (19).
        c = [y - y.mean(axis=0) for y in Y]
        p3 = c[1][:,:,None] * c[2][:,None,:]
        T = (c[0].T @ p3.reshape(len(X), -1)).reshape(
            c[0].shape[1], c[1].shape[1], c[2].shape[1]) / len(X)
    else:
        T = None
    xx1 = norm_w(np.ones(X.shape[1]), X)
    U = np.repeat(xx1[:,None], 3, axis=1)
    V = [norm_w(np.ones(y.shape[1]), y) for y in Y]
    pair = {(i,j): Y[i].T @ Y[j] for i in range(3) for j in range(3) if i != j}
    for it in range(1, 101):
        uold = U.copy()
        vold = [v.copy() for v in V]
        sq = (U*U).sum(axis=1)
        d1 = .5 / np.sqrt(sq+ep)
        edge = .5 / np.sqrt(sq[:-1]+sq[1:]+ep)
        fd = np.r_[edge,0]+np.r_[0,edge]
        A = XX + np.diag(beta*d1+lambda_u*fd)
        RHS = np.column_stack([xy@v for xy,v in zip(XY,V)])
        U0 = solve(A, RHS, assume_a="pos")
        U = np.column_stack([norm_w(U0[:,j], X) for j in range(3)])
        for j in range(3):
            diag = .5 / np.sqrt(V[j]**2+ep)
            if method == "pc":
                A = 1.2 * YY[j] + np.diag(lam[j]*diag)
                RHS = XY[j].T@U[:,j] + .1*sum(pair[j,k]@V[k] for k in range(3) if k!=j)
            else:
                A = YY[j] + np.diag(lam[j]*diag)
                RHS = XY[j].T @ U[:,j]
                if T is not None:
                    specs = ["ijk,j,k->i","ijk,i,k->j","ijk,i,j->k"]
                    vv = [V[k] for k in range(3) if k != j]
                    RHS = RHS + (omega_hoc / 2) * np.einsum(specs[j],T,*vv,optimize=True)
            V[j] = norm_w(solve(A, RHS, assume_a="pos"), Y[j])
        if max(np.max(abs(U-uold)), max(np.max(abs(a-b)) for a,b in zip(V,vold))) <= 1e-5:
            break
    proj = [y@v for y,v in zip(Y,V)]
    cm = float(np.mean((proj[0]-proj[0].mean())*(proj[1]-proj[1].mean())*(proj[2]-proj[2].mean())))
    assert abs(cm) <= 1/len(X) + 1e-10
    return U,V,it,cm


def test_folds(data, method, omega=1.0, seed=7330):
    n = len(data[0])
    fold_id = np.empty(n,dtype=int)
    fold_id[np.random.default_rng(seed).permutation(n)] = np.arange(n) % 5
    records = []
    for i in range(5):
        tr = fold_id != i
        xtrain, *ytrain = [normalize(d[tr]) for d in data]
        xtest, *ytest = [normalize(d[~tr]) for d in data]
        fit_stats = [fit_column_stats(d[tr]) for d in data]
        xhold, *yhold = [(d[~tr]-m)/s for d,(m,s) in zip(data,fit_stats)]
        U,V,it,triple = fit([xtrain,*ytrain],method,omega)
        records.append({
            "fold": i+1,"training_n": int(np.sum(tr)), "testing_n": int(np.sum(~tr)),
            "iterations": it, "training_third_moment_of_fitted_scores": triple,
            "training_pearson": corrs(xtrain,ytrain,U,V).tolist(),
            "within_holdout_normalized_test_pearson": corrs(xtest,ytest,U,V).tolist(),
            "training_normalization_applied_to_test_pearson": corrs(xhold,yhold,U,V).tolist(),
        })
    a = np.array([r["within_holdout_normalized_test_pearson"] for r in records])
    return {"per_fold":records,"signed_average_test":a.mean(axis=0).tolist(),
            "absolute_average_test":abs(a).mean(axis=0).tolist()}


def truth_runs(x):
    x = np.asarray(x).ravel()
    blocks=[]
    i=0
    for j in range(1,len(x)+1):
        if j==len(x) or x[j]!=x[i]:
            blocks.append([i+1,j,int(x[i])])
            i=j
    return blocks


def null_and_parity():
    # Frozen, reproducible sign controls: all independent combinations, and C=A*B.
    import itertools
    a = np.asarray(list(itertools.product([-1., 1.], repeat=3))*20)
    b = np.asarray([(x,y,x*y) for x,y in itertools.product([-1.,1.],repeat=2)]*40)
    out={}
    for name,x in [("independent_balanced_signs",a),("parity_positive_control",b)]:
        assert np.all(x.mean(axis=0)==0)
        o=normalize(x)
        out[name]={
            "n":len(x), "all_pairwise_correlation": np.corrcoef(x.T).tolist(),
            "raw_third_centered_moment":float(np.mean(x.prod(axis=1))),
            "unit_euclidean_norm_third_moment":float(np.mean(o.prod(axis=1))),
        }
    assert out["parity_positive_control"]["raw_third_centered_moment"]==1
    assert out["independent_balanced_signs"]["raw_third_centered_moment"]==0
    # Under independent Gaussian scores, R^2 ~ Beta(1/2,(n-2)/2).
    o={str(n):float(np.exp(betaln(1,(n-2)/2)-betaln(.5,(n-2)/2))) for n in [40,48,49,60]}
    return out,o


def rounded(z,v=10):
    if isinstance(z,float):
        if abs(z)>1e-6:
            return round(z,v)
        return float(f"{z:.6g}")
    if isinstance(z,list): return [rounded(x,v) for x in z]
    if isinstance(z,dict): return {k:rounded(x,v) for k,x in z.items()}
    return z


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--release",type=Path,required=True,help="BioCode BT007330 release id 220 (0.1.0)")
    p.add_argument("--xml",type=Path, help="Cached original PMC archive XML")
    p.add_argument("--lite",action="store_true",help="Skip separately labeled numerical reproduction of MATLAB updates")
    a=p.parse_args()
    d=archive_files(a.release)
    if a.xml:
        xml=check(a.xml.read_bytes(),XML_SHA)
    else:
        with urllib.request.urlopen(XML_LINK,timeout=30) as f:
            xml=check(f.read(),XML_SHA)
    pub=parse_table1(xml)
    assert all(x>0 for el in pub.values() for x in el["dataset1_minus_dataset2"])
    m=loadmat(io.BytesIO(d["Synthetic_Data.mat"]))
    demo=[m[k] for k in ("X","Y1","Y2","Y3")]
    truths=[m[k].ravel() for k in ("u","v1","v2","v3")]
    mismatches={name:[
        int(np.sum(u != v)) if len(u)==len(v) else None
        for u,v in zip(truths,weights(b))] for name,b in BLOCKS.items()}
    assert all(any(x is None or x>0 for x in r) for r in mismatches.values())
    d1,d2,dc,snr=generate_1_2()
    moments,abs_null=null_and_parity()
    notes={
        "bio_code_source_release":{"accession":"BT007330","id":220,"version":"0.1.0",
                                   "archive_sha256":ARCHIVE_SHA,"member_sha256":FILES},
        "publisher_pmc_xml":{"url":XML_LINK,"sha256":XML_SHA},
        "table_1_testing_ccc":pub,
        "paired_generation_comparison":snr,
        "third_moment_positive_and_negative_controls":moments,
        "expected_absolute_null_gaussian_correlation_for_holdout_sizes":abs_null,
        "biocode_demo_truths":{
            "dimensions_X_Y1_Y2_Y3":[[int(x) for x in k.shape] for k in demo],
            "constant_runs_1_based_inclusive":[truth_runs(q) for q in truths],
            "different_entries_from_published_truths_or_null_if_dimension_varies":mismatches,
        },
    }
    if not a.lite:
        o={
            "published_formula_sigma_005_pc":test_folds(d1,"pc"),
            "published_formula_sigma_020_pc":test_folds(d2,"pc"),
            "only_residual_scale_positive_control_pc":test_folds(dc,"pc"),
            "archive_demo_hoc_omega_1":test_folds(demo,"hoc",1),
            "archive_demo_hoc_omega_0":test_folds(demo,"hoc",0),
        }
        key="within_holdout_normalized_test_pearson"
        score=lambda k: np.array([r[key] for r in o[k]["per_fold"]])
        o["paired_sigma_max_absolute_fold_score_difference"] = float(
            np.max(abs(score("published_formula_sigma_005_pc")-score("published_formula_sigma_020_pc"))))
        o["noise_only_control_max_absolute_fold_score_difference"] = float(np.max(abs(
            score("published_formula_sigma_005_pc")-score("only_residual_scale_positive_control_pc"))))
        o["demo_hoc_omega_ablation_max_absolute_fold_score_difference"] = float(np.max(abs(
            score("archive_demo_hoc_omega_1")-score("archive_demo_hoc_omega_0"))))
        assert o["paired_sigma_max_absolute_fold_score_difference"] < 1e-10
        assert o["noise_only_control_max_absolute_fold_score_difference"] > .01
        notes["independent_matlab_update_translation_fixed_five_folds_not_published_nested_cv"]=o
    print(json.dumps(rounded(notes),ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
