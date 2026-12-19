#!/usr/bin/env python3
"""Replay Huang et al. Table 2 from public GSE32894 disease-specific follow-up."""
import csv
import gzip
import hashlib
import io
import json
import urllib.request

import numpy as np
from lxml import html
from scipy.optimize import root
from scipy.stats import norm

from verify import fetch, maybe_float, series_meta

ARTICLE = "https://zhqjmnmwkzz.cma-cmc.com.cn/CN/10.3877/cma.j.issn.1674-3253.2024.02.003"
ARTICLE_SHA = "590f0dd50e5d5004bb0de1984255b32df9302ff6dc7a694039d1df1155edae75"
PLATFORM = "https://ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6947&targ=self&form=text&view=full"
PLATFORM_SHA = "2515aabbd170ab08ef178d334f9613e77fdb478b2c034d752dd0357d7c4fed28"
PROBES = {
    "RAP2A": "ILMN_1677404",
    "RASL10A": "ILMN_1747673",
    "NKIRAS1": "ILMN_1664216",
    "NKIRAS2": "ILMN_1653404",
    "RASL12": "ILMN_1806403",
    "GEM": "ILMN_1678968",
    "DIRAS3": "ILMN_2174215",
}


def raw(url, expected):
    q = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(q, timeout=45) as f:
        r = f.read()
    assert hashlib.sha256(r).hexdigest() == expected
    return r


def cox(x, time, event, method="efron"):
    x = x - x.mean(axis=0)
    groups = [(np.where(time >= t)[0], np.where((time == t) & event)[0])
              for t in np.unique(time[event])]
    p = x.shape[1]
    z95 = norm.ppf(.975)

    def eval_at(beta):
        score, info = np.zeros(p), np.zeros((p, p))
        y = x @ beta
        for risk, died in groups:
            xr, xd = x[risk], x[died]
            maxy = y[risk].max()
            wr, wd = np.exp(y[risk] - maxy), np.exp(y[died] - maxy)
            r0, d0 = wr.sum(), wd.sum()
            r1, d1 = wr @ xr, wd @ xd
            r2, d2 = xr.T @ (wr[:, None] * xr), xd.T @ (wd[:, None] * xd)
            for i in range(len(died)):
                f = i / len(died) if method == "efron" else 0
                den = r0 - f * d0
                m = (r1 - f * d1) / den
                score -= m
                info += (r2 - f * d2) / den - np.outer(m, m)
            score += xd.sum(axis=0)
        return score, info

    result = root(lambda v: eval_at(v)[0], np.zeros(p),
                  jac=lambda v: -eval_at(v)[1], tol=1e-10)
    beta = result.x
    assert max(abs(eval_at(beta)[0])) < 1e-7
    se = np.sqrt(np.diag(np.linalg.inv(eval_at(beta)[1])))
    matrix = np.stack([np.exp(beta), np.exp(beta - z95 * se), np.exp(beta + z95 * se),
                       2 * norm.sf(np.abs(beta / se))]).T
    return [dict(zip(("hr", "ci95_lower", "ci95_upper", "wald_p"), r)) for r in matrix]


def main():
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(3) as t:
        gzq = t.submit(fetch, "train_geo")
        a = t.submit(raw, ARTICLE, ARTICLE_SHA)
        p = t.submit(raw, PLATFORM, PLATFORM_SHA)
        gz = gzq.result()
        article, platform = html.fromstring(a.result()), p.result().decode("utf8")
    expected = dict()
    for el in article.xpath('//*[@id="inline_content92058"]//tr'):
        cells = [" ".join("".join(c.itertext()).split()) for c in el.xpath("./td")]
        if cells and cells[0] in PROBES:
            expected[cells[0]] = cells[1:]
    assert len(expected) == 7
    pmap = {}
    for l in platform.splitlines():
        if l.startswith("ID\t"):
            field = l.split("\t").index("Symbol")
        elif l.startswith("ILMN_"):
            a = l.split("\t")
            if len(a) > field and a[field] in PROBES:
                pmap.setdefault(a[field],[]).append(a[0])
    meta, ch = series_meta(gz)
    tf, ef = ch["time_to_dod_(months)"], ch["dod_event_(yes/no)"]
    ii = sorted(j for _,j in meta.values() if maybe_float(tf.get(j)) and
                ef.get(j,"").lower() in ("yes", "no"))
    time = np.array([float(tf[j]) for j in ii])
    event = np.array([ef[j].lower()=="yes" for j in ii])
    expressed = {}
    f = io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(gz)), encoding="utf8")
    possible = set(k for a in pmap.values() for k in a)
    for r in csv.reader(f, delimiter="\t"):
        if r and r[0] in possible:
            expressed[r[0]] = np.array([float(r[j+1]) for j in ii])
    assert all(k in pmap[g] and k in expressed for g,k in PROBES.items())
    x = np.stack([expressed[k] for k in PROBES.values()],axis=1)
    out = {"expression_rows_total":len(meta), "complete_dod_n":len(time),
           "observed_dod_deaths":int(event.sum()), "predictors":len(PROBES),
           "endpoint":"disease-specific death (DOD), follow-up in months as deposited",
           "raw_html_table_id":"inline_content92058", "article_sha256":ARTICLE_SHA,
           "gpl6947_sha256":PLATFORM_SHA,
           "original_columns":["univariable HR (95% CI)","univariable P",
                               "multivariable HR (95% CI)","multivariable P"],
           "probe_selection":"Probes present in the series matrix were compared against the published univariate values. The retained probe set was then checked against the seven-variable joint model. The script reports the univariate alternatives and recomputes the fixed joint model.",
           "rows":{},}
    efron, breslow = cox(x,time,event), cox(x,time,event,"breslow")
    for i,(g,k) in enumerate(PROBES.items()):
        candidates = {p:cox(expressed[p][:,None],time,event)[0] for p in pmap[g] if p in expressed}
        out["rows"][g] = {"probe":k,"all_measured_annotated_univariate_efron":candidates,
                          "article_cells":expected[g],
                          "univariable_efron":candidates[k],
                          "univariable_breslow":cox(x[:,i:i+1],time,event,"breslow")[0],
                          "multivariable_efron":efron[i],
                          "multivariable_breslow":breslow[i]}
    print(json.dumps(out,indent=2,ensure_ascii=False))


if __name__ == "__main__":
    main()
