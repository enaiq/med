#!/usr/bin/env python3
"""Aggregate validation of the Fig. 5D risk threshold using the official GSE88770 matrix."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import pathlib
import subprocess

import numpy as np

SOURCES = {
    "GSE88770.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE88nnn/GSE88770/matrix/GSE88770_series_matrix.txt.gz",
    "GPL570.annot.gz": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
}
DOI = "10.7555/JBR.40.20260038"
WEIGHTS = {
    "EIF4EBP1": .154, "EZR": .261, "MEG3": .199, "B4GALT3": .125, "MMP1": .074,
    "SLC7A5": .087, "SLC52A2": .187, "CD36": .088, "TCL1A": .096, "TMBIM1": .098,
    "IFI6": .057, "PNP": .098, "ADM": .004, "BHLHE41": -.053, "TNFRSF18": -.107,
    "APOD": -.043, "GZMA": -.085, "IER3": -.110, "VIM": -.141, "GZMB": -.121,
    "EGFR": -.103, "SOCS3": -.077, "KRT19": -.110, "PDIA4": -.241, "BCL2A1": -.188,
    "PKIB": -.167,
}
TICKS = np.array([0, 2000, 4000, 6000])
PRINTED = [[13, 9, 3, 0], [104, 90, 31, 1]]
REPS, SEED = 10_000, 1260  # audit-only Monte Carlo, not a claimed original seed
RANGES = [(5, 95), (10, 90), (15, 85), (20, 80)]


def stable_float(x):
    return float(f"{x:.12g}")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def sources(cache, fetch):
    cache.mkdir(parents=True, exist_ok=True)
    out = {}
    for name, url in SOURCES.items():
        path = cache / name
        if not path.exists():
            if not fetch:
                raise FileNotFoundError(f"{path}; supply the public cache or --fetch")
            tmp = path.with_suffix(path.suffix + ".part")
            subprocess.run(["curl", "-fLsS", "--retry", "2", "--max-time", "200",
                            url, "-o", str(tmp)], check=True)
            tmp.replace(path)
        out[name] = dict(url=url, bytes=path.stat().st_size, sha256=digest(path))
    return out


def probe_map(path):
    out = {}
    with gzip.open(path, "rt", errors="replace") as f:
        rows = csv.reader(f, delimiter="\t")
        for row in rows:
            if row and row[0] == "ID":
                sym, gid = row.index("Gene symbol"), row.index("Gene ID")
                break
        for row in rows:
            if len(row) > gid:
                g = row[sym] if row[sym] in WEIGHTS else {"64114": "TMBIM1", "7430": "EZR"}.get(row[gid])
                if g:
                    out[row[0]] = g
    return out


def read_matrix(path, probe):
    columns = []
    metadata = []
    with gzip.open(path, "rt") as f:
        rows = csv.reader(f, delimiter="\t")
        for row in rows:
            if not row:
                continue
            if row[0] == "!Sample_geo_accession":
                columns = row[1:]
                metadata = [{} for _ in columns]
            if row[0] == "!Sample_characteristics_ch1":
                assert len(row) - 1 == len(metadata)
                for m, field in zip(metadata, row[1:]):
                    if ": " in field:
                        key, value = field.split(": ", 1)
                        m.setdefault(key.lower().strip(), value.lower().strip())
            if row[0] == "!series_matrix_table_begin":
                break
        assert next(rows) == ["ID_REF", *columns]
        g = {key: [] for key in WEIGHTS}
        for row in rows:
            if row and row[0] == "!series_matrix_table_end":
                break
            if row and row[0] in probe:
                g[probe[row[0]]].append(np.asarray(row[1:], dtype=float))
    time = np.array([float(m["os_or_last_contact_years"]) for m in metadata]) * 365.25
    death = np.array([{"no": 0, "yes": 1}[m["death"]] for m in metadata])
    assert set(death) <= {0, 1}
    use = np.isfinite(time) & (time >= 0)
    score = sum(WEIGHTS[key] * np.mean(v, axis=0) for key, v in g.items() if v)
    assert np.isfinite(score).all()
    return time[use], death[use].astype(bool), score[use], {key: len(v) for key, v in g.items()}


def survival_audit(t, event, scores):
    # R/E are aggregate contributions within each death time; rows are never exported.
    n = len(t)
    sizes = np.arange(1, n)
    y = np.unique(t[event])
    R = t[None, :] >= y[:, None]
    E = (t[None, :] == y[:, None]) & event[None, :]
    riskset = R.sum(axis=1)
    deaths = E.sum(axis=1)
    hypervar = np.divide(deaths * (riskset - deaths), riskset - 1,
                         out=np.zeros(len(riskset)), where=riskset > 1)
    lin = E.sum(axis=0) - (R * (deaths / riskset)[:, None]).sum(axis=0)
    linsd = np.sqrt(sizes * (n - sizes) / (n * (n - 1)) * np.sum(lin**2))
    ranking = np.argsort(-scores, kind="stable")
    assert len(np.unique(scores)) == n, "Tie-handling would otherwise require a grouped scan"

    def scan(p):
        frac = np.cumsum(R[:, p], axis=1)[:, :-1] / riskset[:, None]
        observed = np.cumsum(E[:, p], axis=1)[:, :-1]
        oe = (observed - deaths[:, None] * frac).sum(axis=0)
        var = (frac * (1-frac) * hypervar[:, None]).sum(axis=0)
        z = np.abs(np.divide(oe, np.sqrt(var), out=np.zeros_like(oe), where=var > 0))
        linear = np.abs(np.cumsum(lin[p])[:-1] / linsd)
        return np.stack((z, linear))

    masks = [(sizes >= (lo*n+99)//100) & (sizes <= hi*n//100) for lo, hi in RANGES]
    observed = scan(ranking)
    targets = np.array([observed[:, m].max(axis=1) for m in masks])
    exceed = np.zeros(targets.shape, dtype=int)
    rng = np.random.default_rng(SEED)
    for _ in range(REPS):
        null = scan(rng.permutation(n))
        exceed += np.array([null[:, m].max(axis=1) for m in masks]) >= targets
    summaries = []
    names = ["two_sided_logrank_Z", "linear_logrank_rank_Z"]
    for i, (m, (lo, hi)) in enumerate(zip(masks, RANGES)):
        allowed = sizes[m]
        row = dict(candidate_high_fraction_percent=[lo, hi],
                   admissible_high_n_range=[int(allowed[0]), int(allowed[-1])],
                   total_candidate_cutpoints=int(sum(m)))
        for j, name in enumerate(names):
            z = targets[i, j]
            winners = allowed[observed[j, m] == z]
            b = int(exceed[i, j])
            row[name] = dict(optimum_high_n=winners.tolist(), max_abs_Z=stable_float(z),
                             fixed_cut_normal_tail_p=stable_float(math.erfc(z/math.sqrt(2))),
                             permutations_as_or_more_extreme=b,
                             finite_sample_permutation_p=stable_float((b+1)/(REPS+1)))
        summaries.append(row)

    top13 = np.zeros(n, dtype=bool)
    top13[ranking[:13]] = True
    med = scores > np.median(scores)

    def group(g):
        high = (t[g, None] >= TICKS[None, :]).sum(axis=0).tolist()
        low = (t[~g, None] >= TICKS[None, :]).sum(axis=0).tolist()
        z = observed[0, int(g.sum())-1]
        return dict(high_n=int(sum(g)), low_n=int(sum(~g)), at_risk_high_then_low=[high, low],
                    all_eight_risk_counts_equal_print=[high, low] == PRINTED,
                    fixed_cut_logrank_p=stable_float(math.erfc(z/math.sqrt(2))))
    return dict(eligible_n=n, os_events=int(sum(event)), unique_scores=len(np.unique(scores)),
                ticks_in_days=TICKS.tolist(), published_at_risk_high_then_low=PRINTED,
                published_logrank_p=.00014, top13_group=group(top13), cohort_median_group=group(med),
                permutations=REPS, audit_seed=SEED, permutation_generator="NumPy default_rng (PCG64)",
                candidate_range_sensitivity=summaries)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cache", type=pathlib.Path, default=pathlib.Path("cutpoint-cache"))
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    manifest = sources(args.cache, args.fetch)
    probe = probe_map(args.cache / "GPL570.annot.gz")
    t, death, score, used = read_matrix(args.cache / "GSE88770.gz", probe)
    out = dict(DOI=DOI, figure="5D", source_files=manifest,
               probes_by_gene=used, score_weights=WEIGHTS,
               audit=survival_audit(t, death, score))
    print(json.dumps(out, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
