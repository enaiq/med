#!/usr/bin/env python3
"""Replay MDSpacer's statistical functions on entirely artificial point sets."""
import argparse
import ast
from functools import reduce
import hashlib
import io
import json
import math
from pathlib import Path
import time
from types import SimpleNamespace
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy import spatial, stats

SOURCE = Path(__file__).resolve().with_name("sources.json")
R, K = "Radius (r)", "K(r)"
N = 100
LEVELS = {"0.95": (2.5, 97.5), "0.99": (0.5, 99.5),
          "0.999": (0.05, 99.95), "0.9999": (0.005, 99.995)}


def rnd(x):
    return round(float(x), 9)


def records(frame):
    return [{str(k): (v if isinstance(v, str) else rnd(v)) for k, v in row.items()}
            for row in frame.to_dict("records")]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_snapshot(row, base):
    if base is None:
        with urlopen(Request(row["url"], headers={"User-Agent": "academic-source-replay/1.0"}), timeout=25) as f:
            raw = f.read()
    else:
        raw = (base / row["name"]).read_bytes()
    got = (len(raw), sha(raw))
    assert got == (row["size"], row["sha256"]), (row["name"], got)
    if "git_blob_sha1" in row:
        obj = f"blob {len(raw)}\0".encode() + raw
        assert hashlib.sha1(obj).hexdigest() == row["git_blob_sha1"]
    return raw


def assert_published_formulation(xml, docx, members):
    root = ET.fromstring(xml)
    captions = [" ".join("".join(x.itertext()).split()) for x in root.iter("caption")]
    fig1 = next(x for x in captions if "100 random simulations" in x and "95% percentile interval" in x)
    assert "dotted line represents the theoretical value" in fig1
    assert "adjusting the K function accordingly for each radius" in fig1
    with ZipFile(io.BytesIO(docx)) as z:
        wp = ET.fromstring(z.read("word/document.xml"))
        for row in members:
            pixels = z.read(row["name"])
            assert pixels[:8] == b"\x89PNG\r\n\x1a\n" and sha(pixels) == row["sha256"]
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    paras = ["".join(n.text or "" for n in p.findall(".//w:t", ns)) for p in wp.findall(".//w:p", ns)]
    assert any("100 times" in p and "95% percentile interval" in p for p in paras)
    assert any("min-max normalization formula" in p for p in paras)


def execute_selected(raw, names, ns):
    tree = ast.parse(raw)
    keep = [n for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and n.name in names]
    assert {n.name for n in keep} == set(names)
    exec(compile(ast.Module(body=keep, type_ignores=[]), "verified-author-source", "exec"), ns)


def pair_arrays():
    a3 = np.array([[2, 2, 2], [5, 5, 5], [8, 8, 8]])
    b3 = a3 + np.array([0, 0, 1])
    return a3, b3, a3[:, 1:], b3[:, 1:]


def paired_metrics(a, b, r, volume, diagonal=True):
    dist = ((a[:, None] - b[None, :]) ** 2).sum(axis=2)
    within = dist <= r*r
    if not diagonal:
        np.fill_diagonal(within, False)
    n = int(within.sum())
    return n, n*volume/(len(a)*len(b))


def cross_facts(rip=None):
    a3, b3, a2, b2 = pair_arrays()
    m3, m2 = np.ones((12,)*3, np.uint8), np.ones((12,)*2, np.uint8)
    sparse = m3*0
    for p in np.concatenate((a3, b3)):
        sparse[tuple(p)] = 1
    pairs3, k3 = paired_metrics(a3, b3, 1, m3.size)
    pairs2, k2 = paired_metrics(a2, b2, 1, m2.size)
    self_pairs, self_k = paired_metrics(a3, a3, 0.5, m3.size)
    distinct_pairs, distinct_k = paired_metrics(a3, a3, 0.5, m3.size, diagonal=False)
    all_pairs, ks = paired_metrics(a3, b3, 20, sparse.size)
    _, kforeground = paired_metrics(a3, b3, 20, sparse.sum().item())
    got3 = [k3, math.sqrt(k3/math.pi), math.sqrt(k3/math.pi)-1]
    got2 = [k2, math.sqrt(k2/math.pi), math.sqrt(k2/math.pi)-1]
    if rip:
        obj = rip["CrossRipley"]
        evaluate = lambda a,b,r,m,c: obj(a,b,[r],m,c,True)._calc_ripley(r)[:3]
        assert np.allclose(evaluate(a3,b3,1,m3,False), got3)
        assert np.allclose(evaluate(a2,b2,1,m2,False), got2)
        assert np.allclose(evaluate(a2,b2,1,m2,True), got2)
        assert evaluate(a3,a3,0.5,m3,False)[0] == self_k
        assert evaluate(a3,b3,20,sparse,False)[0] == ks
        try:
            evaluate(a3,b3,1,m3,True)
        except TypeError as ex:
            assert "concatenate" in str(ex) and "list" in str(ex) and "tuple" in str(ex)
        else:
            raise AssertionError("expected list+tuple TypeError")
        np.random.seed(104)
        u = rip["monte_carlo"](a3,m3,[0.5],n_samples=1,boundary_correction=False,disable_progress=True)
        assert len(u) == 1 and u[K].iat[0] >= self_k
    return {
        "cross_3d": {"pairs":pairs3, "reported_K_L_H":list(map(rnd,got3)),
                     "reference_3d_K_L_H":list(map(rnd,[k3,(3*k3/(4*math.pi))**(1/3),(3*k3/(4*math.pi))**(1/3)-1]))},
        "cross_2d_control": {"pairs":pairs2, "with_or_without_boundary_K_L_H":list(map(rnd,got2))},
        "cross_3d_boundary_enabled": "TypeError: list + tuple",
        "self_3d": {"r":0.5, "all_pairs":self_pairs,"positive_K_only_from_diagonal":rnd(self_k),
                    "distinct_pairs":distinct_pairs,"K_when_diagonal_excluded":rnd(distinct_k)},
        "sparse_3d": {"r":20,"cross_pairs":all_pairs,"box_voxels":int(sparse.size),
                      "foreground_voxels":int(sparse.sum()),"K_using_box":rnd(ks),"K_using_foreground":rnd(kforeground)}
    }


def fixtures(values, observed, theory=1., line_zero_missing=True):
    values = np.array(values, dtype=float)
    idx = np.arange(len(values),dtype=float)
    if line_zero_missing:
        idx[0] = np.nan
    null = pd.DataFrame({R:np.ones(len(values)), K:values, "Line":idx})
    obs = pd.DataFrame({R:[1.], K:[observed], "theoretical_K":[theory]})
    return obs,null


def percentile_reference(null):
    return {k: dict(zip(("lower","upper"), np.percentile(null[K],v))) for k,v in LEVELS.items()}


def normalized_ref(obs, null):
    q = percentile_reference(null)
    lo, hi = q["0.95"]["lower"], q["0.95"]["upper"]
    f = lambda x: 0 if hi == lo else 2*(x-lo)/(hi-lo)-1
    bands = [{"radius":1.,"pi":k,"lower":f(v["lower"]),"upper":f(v["upper"])} for k,v in q.items()]
    observed = [{"radius":1.,"normalized_K":f(obs[K].iat[0]),"theoretical_K":f(obs.theoretical_K.iat[0])}]
    return records(pd.DataFrame(observed)), records(pd.DataFrame(bands))


def tprediction_ref(obs,null):
    vals = null[K].to_numpy()
    center, sample_sd = np.mean(vals), np.std(vals,ddof=1)
    margin = stats.t.ppf(.975,len(vals)-1)*sample_sd*math.sqrt(1+1/len(vals))
    lo,hi = center-margin,center+margin
    return {"lower":rnd(lo),"upper":rnd(hi),"width":rnd(2*margin),
            "normalized_K":rnd(0 if hi-lo<1 else 2*(obs[K].iat[0]-lo)/(hi-lo)-1)}


def norm_facts(util=None):
    plain = fixtures(np.arange(N),120.)
    degenerate = fixtures(np.repeat(4.,N),12.)
    narrow = fixtures(.002*np.arange(N),.5)
    enlarged = fixtures(.02*np.arange(N),5.,theory=10.)
    translate = fixtures(np.arange(N)+576,696.,theory=577.)
    skew = fixtures(np.repeat([0.,10.],[96,4]),6.)
    cases = {"wide_control":plain,"tied_null":degenerate,"narrow":narrow,
             "narrow_times_ten":enlarged,"wide_plus_576":translate,"skew_tail":skew}
    main = {}
    for name,(obs,null) in cases.items():
        lohi = percentile_reference(null)
        obs_norm,bands = normalized_ref(obs,null)
        t_pred=tprediction_ref(obs,null)
        if util:
            assert util["calculate_percentile_range"](null)[1.] == lohi
            got_obs,got_bands=util["normalize_w_intervals"](obs,null)
            assert records(got_obs)==obs_norm and records(got_bands)==bands
            got_t=util["calculate_pi"](null[K].tolist())["0.95"]
            assert rnd(got_t["upper"])==t_pred["upper"] and rnd(got_t["lower"])==t_pred["lower"]
            assert rnd(util["normalize"](obs,null)[0])==t_pred["normalized_K"]
        main[name]={"empirical_K95":{k:rnd(v) for k,v in lohi["0.95"].items()},
                    "empirical_normalized":obs_norm[0],"empirical_band_bounds":bands,
                    "t_prediction":t_pred}
    assert main["wide_control"]["empirical_normalized"] == main["wide_plus_576"]["empirical_normalized"]
    assert main["narrow"]["empirical_normalized"] == main["narrow_times_ten"]["empirical_normalized"]
    assert abs(main["skew_tail"]["empirical_normalized"]["normalized_K"]) < 1
    assert main["skew_tail"]["t_prediction"]["normalized_K"] > 1
    empirical_bounds = {k:list(map(rnd,v.values())) for k,v in percentile_reference(plain[1]).items()}
    without_zero = percentile_reference(plain[1][plain[1]["Line"].notna()])["0.95"]
    assert empirical_bounds["0.95"] != list(map(rnd,without_zero.values()))
    return {
        "affine_controls":main,
        "wide_control_order_statistics":empirical_bounds,
        "all_100_numeric_rows_used_even_with_missing_Line_0":list(map(rnd,percentile_reference(plain[1])["0.95"].values())),
        "would_change_if_Line_0_row_dropped":list(map(rnd,without_zero.values())),
        "pointwise_continuous_exchangeable_condition":{
            "95pct_outside_tail_prob_bounds":[rnd(6/101),rnd(8/101)],
            "iid_uniform_example_exact_95pct_outside_prob":rnd(6.95/101),
            "99pct_or_higher_nominal_outside_tail_prob_bounds":[rnd(2/101),rnd(4/101)],
            "note":"One radius, no tied values, n=100 reference draws, default NumPy linear quantiles."
        }
    }


def plot_facts(util=None):
    rad = np.arange(1,4,dtype=float)
    obs = pd.DataFrame({R:rad,K:[7.,11.,15.]})
    computed = {}
    for mode,formula in (("2D",np.pi*rad**2),("3D",(4/3)*np.pi*rad**3)):
        answers=[]
        for shift in [0.,7.]:
            example=obs.copy()
            example[K] -= 7-shift
            expected=formula+shift
            if util:
                util["plot_ripley"](example,mode=mode)
                assert np.allclose(expected,example["theoretical_K"].to_numpy())
                rand = pd.concat([fixtures(np.arange(N),120.)[1].assign(**{R:r}) for r in rad])
                util["plot_ripley"](example,rand_df=rand,mode=mode,norm=True)
                assert np.allclose(expected,example["theoretical_K"].to_numpy())
            answers.append(list(map(rnd,expected)))
        computed[mode]=dict(zip(["min_observed_zero","min_observed_seven"],answers))
    return computed


def label_facts(rip=None,util=None):
    xyz=np.array([[i//10,i%10] for i in range(50)])
    mask=np.ones((10,10),np.uint8)
    np.random.seed(104)
    sets=set()
    if rip:
        original = rip["run_ripley"]
        def collect(a,b,*args,**kwargs):
            sets.add(tuple(sorted(map(tuple,a))))
            return original(a,b,*args,**kwargs)
        rip["run_ripley"]=collect
        output=rip["monte_carlo"](xyz[:25],mask,[0.5,1.5],xyz[25:],n_samples=N,
                                  boundary_correction=False,disable_progress=True)
        rip["run_ripley"]=original
        count={str(r):int(n) for r,n in output.groupby(R).size().items()}
        distinct_labels=int(output["Line"].nunique())
        rows_without_line=int(output["Line"].isna().sum())
        assert set(output["Line"].dropna())==set(range(1,N))
        observed=output.loc[output[R]==1.5]
        assert util["calculate_percentile_range"](output)[1.5] == percentile_reference(observed)
    else:
        for _ in range(N):
            shuffled=xyz.copy()
            np.random.shuffle(shuffled)
            sets.add(tuple(sorted(map(tuple,shuffled[:25]))))
        count={"0.5":N,"1.5":N}
        distinct_labels=N-1
        rows_without_line=2
    assert len(sets)==N and count=={"0.5":N,"1.5":N} and distinct_labels==N-1 and rows_without_line==2
    return {"unique_label_assignments":len(sets),"radii_row_counts":count,
            "distinct_nonmissing_Line_ids":distinct_labels,"rows_without_Line_id":rows_without_line,
            "seed_for_this_test_only":104}


def version_test(rip=None,maintained=False):
    if rip:
        a,b,*_=pair_arrays()
        extra=np.vstack((b,[10,10,10]))
        try:
            rip["CrossRipley"](a,extra,[1],np.ones((12,)*3),False,True)
        except ValueError:
            assert not maintained
        else:
            assert maintained
    return "accepted" if maintained else "ValueError"


def production_part(snapshots):
    results=[]
    for stage in ("publication","maintained"):
        rip={"np":np,"pd":pd,"spatial":spatial,"stats":stats,"reduce":reduce,
             "time":time,"tqdm":lambda it, **kw:it,"cache":{}}
        execute_selected(snapshots[stage+"-Ripley.py"],{"Ripley","CrossRipley","run_ripley","monte_carlo"},rip)
        # Replace solely the worker dispatcher: run the unmodified per-radius kernel in sequence.
        rip["CrossRipley"].run=lambda self,n_processes: tuple(zip(*(self._calc_ripley(r) for r in self.radii)))
        noop=lambda *a,**kw: None
        util={"np":np,"pd":pd,"stats":stats,"plt":SimpleNamespace(figure=noop,xlabel=noop,ylabel=noop),
              "sns":SimpleNamespace(color_palette=noop,lineplot=noop),"_config_legend":noop}
        execute_selected(snapshots[stage+"-utils.py"],
                         {"calculate_pi","calculate_percentile_range","normalize","normalize_w_intervals","plot_ripley"},util)
        # Replace only rendering, not the statistics or construction of the theoretical curve.
        util["_plot_normalized_graph"]=lambda df,rand_rstats,palette: util["normalize_w_intervals"](df,rand_rstats)
        results.append({"cross":cross_facts(rip),"normalization":norm_facts(util),"theoretical_plot":plot_facts(util),
                        "simulation_labels":label_facts(rip,util),"unequal_group_positive_control":version_test(rip,stage=="maintained")})
    return results


def main():
    p=argparse.ArgumentParser(description=__doc__)
    opt=p.add_mutually_exclusive_group()
    opt.add_argument("--online",action="store_true",help="download and hash the published source snapshots")
    opt.add_argument("--source-dir",type=Path,help="use six saved snapshots named in sources.json")
    arg=p.parse_args()
    spec=json.loads(SOURCE.read_text())
    base={"cross":cross_facts(),"normalization":norm_facts(),"theoretical_plot":plot_facts(),"simulation_labels":label_facts()}
    expected=[dict(base,unequal_group_positive_control=version_test(maintained=s)) for s in (False,True)]
    if arg.online or arg.source_dir:
        saved={row["name"]:read_snapshot(row,arg.source_dir) for row in spec["snapshots"]}
        assert_published_formulation(saved["article.xml"],saved["supplement.docx"],spec["snapshots"][1]["members"])
        actual=production_part(saved)
        assert actual==expected
    print(json.dumps({"doi":spec["doi"],"both_revisions":base,
                      "unequal_group_positive_control":dict(zip(("publication","maintained"),
                         [x["unequal_group_positive_control"] for x in expected]))},sort_keys=True,indent=2))


if __name__ == "__main__":
    main()
