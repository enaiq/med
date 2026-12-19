#!/usr/bin/env python3
"""Replay scTAPE 1.1.2 public simulation n using inert two-gene synthetic inputs."""
import argparse
import ast
import contextlib
import hashlib
import inspect
import io
import json
from pathlib import Path
import urllib.request
import zipfile

import numpy as np
import pandas as pd

WHEEL = (
    "https://files.pythonhosted.org/packages/7d/a2/"
    "09e34d37a5182932c276c1a31ca1617dea7baebce9b1743a5b5df71da590/"
    "scTAPE-1.1.2-py3-none-any.whl"
)
SHA = {
    "wheel": "c8ab65a0287888469e6b1178545c91e6d82467d1756ffcd24d1f26f26275739b",
    "TAPE/simulation.py": "af189337228c1accb71aac70e27f4e1cbc897d7ce0564ba963ac0f25fe759854",
    "TAPE/deconvolution.py": "8207c619d5c1523b746dc3690611091253899027d3e79a2c47a270c2755f6dd3",
}


def check(blob, name):
    if hashlib.sha256(blob).hexdigest() != SHA[name]:
        raise ValueError(f"unexpected hash for {name}")
    return blob


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--wheel", type=Path)
    args = p.parse_args()
    if args.wheel:
        blob = args.wheel.read_bytes()
    else:
        with urllib.request.urlopen(WHEEL, timeout=20) as f:
            blob = f.read()
    z = zipfile.ZipFile(io.BytesIO(check(blob, "wheel")))
    sim = check(z.read("TAPE/simulation.py"), "TAPE/simulation.py")
    runner = check(z.read("TAPE/deconvolution.py"), "TAPE/deconvolution.py")
    assert "Version: 1.1.2" in z.read("scTAPE-1.1.2.dist-info/METADATA").decode()
    tree = ast.parse(runner)
    api = next(f for f in tree.body if isinstance(f, ast.FunctionDef) and f.name == "Deconvolution")
    run_args = [a.arg for a in api.args.args + api.args.kwonlyargs]
    call_sims = [c for c in ast.walk(api) if isinstance(c, ast.Call)
                 and isinstance(c.func, ast.Name) and c.func.id == "generate_simulated_data"]
    assert len(call_sims) == 2 and "n" not in run_args
    assert all("n" not in {q.arg for q in c.keywords} for c in call_sims)
    direct_h5ad = next(
        c for c in ast.walk(api) if isinstance(c, ast.Assign) and ast.unparse(c.value) == "necessary_data"
        and [ast.unparse(t) for t in c.targets] == ["simudata"]
    )
    # The publisher's unchanged wheel code is executed only for its small simulation.
    # The top-level TAPE import and its training code are intentionally outside this test.
    ns = {}
    exec(compile(sim, "TAPE/simulation.py", "exec"), ns)
    fn = ns["generate_simulated_data"]
    sig = inspect.signature(fn)
    assert sig.parameters["n"].default == 500
    frame = pd.DataFrame([[1,0],[1,0],[0,1],[0,1]], index=["A","A","B","B"], columns=["a","b"])
    out = {}
    for n in (None, 100, 500, 1000):
        extra = {} if n is None else {"n": n}
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            ex = fn(frame.copy(), samplenum=6, random_state=7, sparse=False, **extra)
        a = np.asarray(ex.X)
        obs = ex.obs[["A","B"]].to_numpy()
        totals = a.sum(axis=1)
        nominal = 500 if n is None else n
        assert (totals == nominal - 1).all()  # Two independently floored Dirichlet groups.
        assert np.allclose(a / totals[:, None], obs)
        out[str(n)] = {"nominal_n": nominal, "cell_count_each_mixture": totals.astype(int).tolist(),
                       "cells_by_type_A_then_B": a.astype(int).tolist()}
    assert out["None"] == out["500"]
    print(json.dumps({
        "artifact": WHEEL, "source_sha256": SHA,
        "precomputed_input_branch_assignment_source_line": direct_h5ad.lineno,
        "training_wrapper_does_not_expose_n": True,
        "training_wrapper_default_simulation_source_lines": sorted(c.lineno for c in call_sims),
        "run_uses_original_simulation_not_full_training": True,
        "readout": out,
    }, indent=2))


if __name__ == "__main__":
    main()
