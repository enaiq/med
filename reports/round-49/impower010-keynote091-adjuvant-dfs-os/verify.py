#!/usr/bin/env python3
"""Recreate the IMpower010 interim alpha and the trial-population arithmetic."""
import argparse
import csv
import hashlib
import json
from decimal import Decimal
from math import exp, expm1, log
from pathlib import Path
from statistics import NormalDist
from urllib.parse import unquote


def spend(alpha, gamma, information_fraction):
    assert 0.0 <= information_fraction <= 1.0
    if gamma == 0:
        return alpha * information_fraction
    return alpha * expm1(-gamma * information_fraction) / expm1(-gamma)


def optional_archives(audit, archives, novelty_dir):
    if archives is not None:
        for rec in audit["sources"].values():
            if "sha256" in rec:
                path = archives / rec["file"]
                assert hashlib.sha256(path.read_bytes()).hexdigest() == rec["sha256"], path
                print(f"Verified source bytes: {path.name}")
    if novelty_dir is not None:
        for rec in audit["novelty"]["datasets"]:
            path = novelty_dir / rec["file"]
            assert hashlib.sha256(path.read_bytes()).hexdigest() == rec["sha256"], path
            with path.open(encoding="utf-8-sig", newline="") as arr:
                rd = csv.reader(arr)
                next(rd)
                rows = list(rd)
            hits = [
                i for i, row in enumerate(rows, start=2)
                if any(token in unquote("|".join(row)).lower() for token in audit["novelty"]["ids"])
            ]
            assert len(rows) == rec["rows"] and len(hits) == rec["hits"], (path, hits)
            print(f"{path.name}: {len(rows)} rows, {len(hits)} exact identifiers")


def simple_t2_stage(cm):
    # Hypothetical single N0M0 lesion, size descriptor alone.
    assert 3 < cm <= 5
    old = "IB"
    new = "IB" if cm <= 4 else "IIA"
    eligible_as_old_IB = cm >= 4
    return old, new, eligible_as_old_IB


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sources", type=Path, help="directory with optional hashed sources")
    parser.add_argument("--novelty-csv", type=Path, help="directory with three optional screening CSVs")
    args = parser.parse_args()
    audit = json.loads(Path(__file__).with_name("evidence.json").read_text())
    im = audit["im"]
    key = audit["key"]
    cfg = im["alpha_spending"]
    interim = im["interim_DFS_gates"]
    alpha, gamma = cfg["one_sided_family_alpha"], cfg["gamma"]
    approx_planned_one = spend(alpha, gamma, cfg["planned_fraction"])
    assert round(approx_planned_one, 4) == cfg["planned_one_sided_interim_boundary"]
    print(f'80% planned information: one-sided cutoff {approx_planned_one:.8f}')
    print("IMpower010 same cutoff: stratified log-rank P versus reconstructed spending cutoff")
    allowed = True
    for i, rec in enumerate(interim, start=1):
        n_events = sum(rec["events"])
        info = n_events / rec["planned_final_events"]
        cutoff = 2 * spend(alpha, gamma, info)
        tested = allowed
        allowed = tested and rec["p_two_sided"] <= cutoff
        assert allowed == rec["formal_pass"], rec
        print(f'  Test {i}, {rec["subset"]}: events {n_events}/{rec["planned_final_events"]}; '
              f'2-sided boundary {cutoff:.8f}; P {rec["p_two_sided"]:.4f}; '
              f'formally tested {tested}; rejection {allowed}')
    assert not allowed and im["os_gate_after_all_dfs"]
    itt_now = interim[-1]
    itt_alpha = 2 * spend(alpha, gamma, sum(itt_now["events"]) / itt_now["planned_final_events"])
    assert round(itt_alpha, 4) == cfg["pmda_reported_two_sided_ITT_boundary"]
    print(f'  PMDA four-decimal boundary {itt_alpha:.4f}; observed P gap {itt_now["p_two_sided"]-itt_alpha:.8f}')
    # Illustration: same rounded Cox HR/nominal CI at the interim spending coverage,
    # not a reconstruction of a model or the primary log-rank test.
    L, U = itt_now["ci"]
    sigma = (log(U) - log(L)) / (2 * NormalDist().inv_cdf(.975))
    assert U < 1
    z = NormalDist().inv_cdf(1 - itt_alpha / 2)
    b = [exp(log(itt_now["hr"]) + a*z*sigma) for a in (-1, 1)]
    assert b[-1] > 1
    print(f"  Illustrative adjusted Wald interval from rounded figures: [{b[0]:.6f}, {b[1]:.6f}]")
    ib_counts = [s-t for s, t in zip(itt_now["n"], interim[1]["n"])]
    ib_events = [s-t for s, t in zip(itt_now["events"], interim[1]["events"])]
    assert ib_counts == [65, 58] and ib_events == [14, 14]
    print(f"  AJCC7 stage IB by same-cutoff subtraction: n={ib_counts}, events={ib_events} (not a hazard model)")
    pdl_group = interim[0]
    assert audit["publication_comparisons"]["sttt_im"]["table_DFS_3yr"] == pdl_group["km_3yr_percent"]
    assert sum(pdl_group["n"]) == 476 and sum(im["randomized_n"]) == 1005
    assert im["enrolled_after_resection"] - im["received_adjuvant_chemo_before_randomization"] == 11
    assert im["received_adjuvant_chemo_before_randomization"] - sum(itt_now["n"]) == 264
    assert not im["final_DFS"][-1]["formal_pass"] and not im["second_IA_OS_ITT"]["tested_confirmatory"]
    print(f'  IMpower010 flow: {im["enrolled_after_resection"]} enrolled; '
          f'{im["received_adjuvant_chemo_before_randomization"]} received chemo; '
          f'{sum(im["randomized_n"])} randomized; {sum(pdl_group["n"])} in first DFS test')
    n_no_chemo = sum(key["n_randomized"]) - sum(key["n_chemotherapy"])
    assert n_no_chemo == key["DFS_no_chemo_IA2"]["n"] == 167
    assert key["DFS_all_IA2"]["medians_mo"] == [53.6, 42.0]
    assert key["DFS_all_IA2"]["formal_pass"] and not key["DFS_highTPS_IA2"]["formal_pass"]
    for os in (key["OS_all_IA2"], key["final_analysis"]["OS_ITT"], key["final_analysis"]["OS_post_Chemo"]):
        assert os["ci"][0] < 1 < os["ci"][1]
    km = key["final_analysis"]["OS_ITT"]["KM_6yr_percent"]
    crude = Decimal(str(km[0])) - Decimal(str(km[1]))
    print(f"  KEYNOTE-091 final OS six-year printed point difference = {crude} percentage points; "
          f'HR {key["final_analysis"]["OS_ITT"]["hr"]} (distinct estimands)')
    for cm in (3.5, 4.0, 4.5):
        old, new, allowed = simple_t2_stage(cm)
        print(f"  N0M0 example {cm} cm: AJCC7 {old}, AJCC8/9 {new}, meets trials' old IB size floor={allowed}")
    optional_archives(audit, args.sources, args.novelty_csv)


if __name__ == "__main__":
    main()
