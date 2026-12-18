#!/usr/bin/env python3
"""Reproduce overall-cognition REML and omit the Chen 2013 row once.
Requires numpy and scipy. Optional path to the public author CSV;
with no argument, retrieves it from OSF. Hash verified either way.
"""
import csv, hashlib, io, math, sys, time
from urllib.request import urlopen
from urllib.error import URLError, HTTPError
import numpy as np
from scipy.optimize import minimize
from scipy.stats import t

URL = "https://osf.io/download/yuf5t/"
SHA = "2743322ef860f585482a62845d72bdee8c5cf8a8033614e19733ba7486779539"

def load():
    if len(sys.argv) == 2:
        with open(sys.argv[1], "rb") as f:
            data = f.read()
    elif len(sys.argv) == 1:
        for attempt in range(3):
            try:
                with urlopen(URL, timeout=45) as f:
                    data = f.read()
                break
            except HTTPError as exc:
                if exc.code not in (429, 500, 502, 503, 504) or attempt == 2:
                    raise
            except (URLError, TimeoutError):
                if attempt == 2:
                    raise
            time.sleep(2**attempt)
    else:
        raise ValueError("Optional argument: local path to verified author CSV")
    if hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError("Unrecognized data version")
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))

def fit(rows):
    # Same row selection, study clusters, and untransformed correlations as
    # review_rcode.Rmd lines 582–603. Within study sampling correlation = 0.4.
    by_study = {}
    for row in rows:
        by_study.setdefault(row["study_id"], []).append(row)
    blocks = []
    for group in by_study.values():
        v = np.asarray([float(q["variance"]) for q in group])
        y = np.asarray([float(q["effect"]) for q in group])
        assert len({q["unique_id"] for q in group}) == len(group)
        V = .4*np.sqrt(np.outer(v,v)) + .6*np.diag(v)
        blocks.append((V, np.eye(len(group)), np.ones(len(group)), y))

    def reml(vcs, report=False):
        logdet = a = b = c = 0.
        for v, eye, ones, y in blocks:
            # Common random study intercept plus random per-effect intercept.
            s = v + vcs[0] + vcs[1]*eye
            sign, det = np.linalg.slogdet(s)
            assert sign == 1
            x, w = np.linalg.solve(s, np.column_stack((ones,y))).T
            logdet += det
            a += ones@x
            b += ones@w
            c += y@w
        mu = b/a
        if report:
            halfwidth = t.ppf(.975, len(rows)-1)/math.sqrt(a)
            return len(by_study), len(rows), mu, mu-halfwidth, mu+halfwidth, *vcs
        return (logdet+math.log(a)+c-b*b/a)/2

    solutions = [minimize(reml, ini, method="L-BFGS-B", bounds=((0., 1.),(0., 1.)),
                          options={"ftol":1e-13, "gtol":1e-6}) for ini in
                 ((.01,.001),(.04,.005),(.005,.02))]
    best = min(solutions,key=lambda z:z.fun)
    if not best.success:
        raise RuntimeError(best.message)
    return reml(best.x, True)

data = load()
rows = [v for v in data if v["cog_study"] == "1" and
        v["motor_global"] == "0" and v["motor_specific"] == "0"]
chen, = [v for v in rows if v["study_id"] == "Chen 2013"]
assert (chen["unique_id"],chen["nc_count"],chen["dementia_count"],chen["effect"],
        chen["variance"]) == ("35","381","235","0.061","0.001611318")
full = fit(rows)
without = fit([v for v in rows if v["study_id"] != "Chen 2013"])
print("k N r CI-low CI-high between-var within-var")
for out in (full, without):
    print(out[0],out[1],*(f"{v:.7f}" for v in out[2:]))
assert full[:2] == (80,176)
assert tuple(round(v,3) for v in full[2:5]) == (.305,.265,.345)
print("difference in pooled r:",without[2]-full[2])
print("Odds-ratio scaling sensitivity, not three new studies:")
for years in (1/12,1,10):
    d = abs(math.log(.8)*years)*math.sqrt(3)/math.pi
    print(years,"years, converted |r|:",d/math.sqrt(d*d+4))
