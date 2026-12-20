#!/usr/bin/env python3
"""Reproduce the printed KEYNOTE-A18 comparisons; no patient-level model is fitted."""
import argparse
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
from statistics import median
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent


def D(x):
    return Decimal(str(x))


def difference(pair):
    return D(pair[0]) - D(pair[1])


def sum_arms(rows):
    rows = list(rows)
    return [sum(row[a] for row in rows) for a in range(2)]


def check_sources(data, folder):
    for doc in data["source"].values():
        if "file" not in doc:
            continue
        p = folder / doc["file"]
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        assert actual == doc["sha256"], p
        print("sha256 verified:", p.name)


def check_index(data, folder):
    d = data["novelty_screen"]
    terms = tuple(k.casefold() for k in d["exact_keys_casefolded"])
    for doc in d["snapshots"]:
        p = folder / doc["local_basename"]
        assert hashlib.sha256(p.read_bytes()).hexdigest() == doc["sha256"]
        with p.open(encoding="utf-8-sig", newline="") as stream:
            rows = list(csv.DictReader(stream))
        matches = sum(any(term in str(row).casefold() for term in terms) for row in rows)
        assert (len(rows), matches) == (doc["rows"], doc["matches"])
        print("public corpus exact keys:", p.name, len(rows), matches)


def centers_from_pixels(image, geometry):
    """Re-render page 21 at the frozen scale; center saturated strokes away from censor ticks."""
    from PIL import Image
    p = Image.open(image).convert("RGB")
    assert list(p.size) == geometry["render_wh"]
    for midpoint, tick in ((geometry["y_pct_0"], [537, 538]),
                           (geometry["y_pct_100"], [146, 147, 148])):
        assert median(tick) == midpoint
        assert all(p.getpixel((177, y)) == (0, 0, 0) for y in tick)
    pixels = {}
    for month, position in geometry["columns"].items():
        x_tick = position["x_month_tick"]
        assert all(p.getpixel((x, 543)) == (0, 0, 0)
                   for x in (int(x_tick), int(x_tick) + 1))
        arms = []
        for arm, rgb in enumerate(geometry["arm_rgb"]):
            x_columns = position.get("x_sample_columns_by_arm", [[], []])[arm]
            hits = [median(y for y in range(185, 400) if p.getpixel((x, y)) == tuple(rgb))
                    for x in x_columns]
            arms.append(median(hits))
        pixels[month] = arms
    return pixels


def check_graph(data, source_dir, rerender):
    g = data["figure_crosscheck"]
    def percentage(y):
        return 100 * (g["y_pct_0"] - y) / (g["y_pct_0"] - g["y_pct_100"])

    points = {month: d["y_curve_centers"] for month, d in g["columns"].items()}
    if rerender:
        with tempfile.TemporaryDirectory() as work:
            prefix = Path(work) / "slide"
            subprocess.run(["pdftoppm", "-f", "21", "-l", "21", "-scale-to", "1450", "-png",
                            str(source_dir / "fr-esmo.pdf"), str(prefix)], check=True)
            assert centers_from_pixels(Path(work) / "slide-21.png", g) == points

    estimates = {k: [percentage(y) for y in ys] for k, ys in points.items()}
    for m, vals in estimates.items():
        control = g["ema_pct_by_month"][m]
        assert all(abs(val - ctrl) < g["reading_allowance_percent_points"]
                   for val, ctrl in zip(vals, control))
        print(f"read-off at {m}m: {vals[0]:.2f}/{vals[1]:.2f}%, EMA {control[0]:.1f}/{control[1]:.1f}%")
    note = data["overall"]["ia2"]["pfs"]["pct_at_36_esmo_slide"]
    assert all(abs(val - label) > g["reading_allowance_percent_points"]
               for val, label in zip(estimates["36"], note))
    assert all(label > earlier for label, earlier in zip(note, g["ema_pct_by_month"]["30"]))
    assert g["ema_risk_by_arm"] == g["slide_risk_by_arm"]
    assert len(g["months"]) == 14
    i36 = g["months"].index(36)
    assert [r[i36] for r in g["ema_risk_by_arm"]] == [2, 2]
    assert [r[-1] for r in g["ema_risk_by_arm"]] == [0, 0]
    print("36m annotation minus read-off:",
          "/".join(f"{label - val:.2f}" for label, val in zip(note, estimates["36"])), "pp")
    print("ESMO/EMA risk table:", len(g["months"]) * 2, "cells match; 36m 2/2; 39m 0/0")


def run(data):
    clocks = data["overall"]
    a = clocks["ia1"]
    b = clocks["ia2"]
    f = clocks["fa"]
    for endpoint in ("pfs", "os"):
        for phase in (a, b):
            assert phase[endpoint]["median_months"] == [None, None]
        phase = a[endpoint]
        assert [row[0] for row in phase["n_risk_by_arm"]] == clocks["itt_by_arm"]
        assert [row[-1] for row in phase["n_risk_by_arm"]] == [0, 0]
        assert phase["month"][-1] < 36
    assert f["pfs"]["median_months"] == [47.6, 47.5]
    assert f["os"]["median_months"] == [None, None]
    print("IA1 risk tables end:", a["pfs"]["month"][-1], "m PFS,",
          a["os"]["month"][-1], "m OS, both end 0/0")
    changes = [difference(pair) for pair in [
        a["pfs"]["pct_at_24"],
        b["pfs"]["pct_at_36_esmo_slide"],
        b["pfs"]["pct_at_36_ema"],
        b["os"]["pct_at_36"],
        f["os"]["pct_at_36"],
    ]]
    assert changes == [D(x) for x in ("10.5", "12.4", "8.2", "7.8", "7.4")]
    print("IA1 24m PFS, IA2 36m PFS labeled / EMA, IA2 / FA 36m OS:",
          "/".join(str(x) for x in changes), "pp; IA2 PFS print gap =", changes[1] - changes[2], "pp")
    assert a["pfs"]["p_one_sided"] < a["pfs"]["boundary_one_sided"]
    for case in (b["os"], b["os_recheck"]):
        assert case["p_one_sided"] < case["boundary_one_sided"]
    assert (sum(b["os"]["events"]), sum(b["os_recheck"]["events"])) == (184, 186)
    assert [new - old for old, new in zip(b["os"]["events"], b["os_recheck"]["events"])] == [1, 1]
    print("Known same-cutoff IA2 vital-status update: 184 -> 186 events; both OS boundaries crossed")

    figo = data["figo_2014"]
    mat = figo["ema_p32_rows_node_category_to_arms"]
    lower_stages = {"IB2", "IIA1", "IIA2", "IIB"}
    higher_stages = {"IIIA", "IIIB", "IVA"}
    all_groups = [lower_stages, higher_stages, {"IVB"}]
    lower, strict, ivb = [sum_arms(arms for part in mat.values() for stage, arms in part.items() if stage in group)
                          for group in all_groups]
    assert (lower, strict, ivb) == ([235, 227], [293, 303], [1, 1])
    assert sum_arms([lower, strict, ivb]) == clocks["itt_by_arm"]
    original = figo["ia1_lancet"]
    assert sum_arms([strict, ivb]) == original["higher_by_arm"] == [294, 304]
    assert original["pfs_lower_events"] + original["pfs_higher_events"] == sum(a["pfs"]["events"]) == 269
    assert sum(figo["fda_2024_strict"]["higher_pfs_events_by_arm"]) == 155
    updated = figo["ema_ia2_figure"]
    assert updated["lower_n"] + updated["higher_n"] == sum(clocks["itt_by_arm"])
    assert updated["pfs_lower_events"] + updated["pfs_higher_events"] == sum(b["pfs"]["events"]) == 365
    assert updated["os_lower_events"] + updated["os_higher_events"] == sum(b["os"]["events"]) == 184
    assert sum(figo["cda_ia2"]["higher_itt_by_arm"]) == updated["higher_n"]
    fda25 = figo["fda_2025_2026"]
    assert sum(fda25["higher_by_arm"]) + fda25["lower_n"] + fda25["ivb_n"] == sum(clocks["itt_by_arm"])
    assert sum(fda25["higher_by_arm"]) == figo["cda_ia2"]["higher_apat_n"] == 599
    assert fda25["higher_pfs_ia1_events_by_arm"] == figo["fda_2024_strict"]["higher_pfs_events_by_arm"]
    node_counts = {name: sum(sum(arms) for stage, arms in part.items() if stage in lower_stages)
                   for name, part in mat.items()}
    assert node_counts == {"pelvic_only": 336, "para_aortic_only": 12, "both": 113, "neither": 1}
    print("EMA IA1 strict stage groups by arm:", lower, strict, ivb, "forest higher:", original["higher_by_arm"])
    print("Canada IA2 efficacy ITT/safety APaT: 601/599; US updated efficacy: 599; patient membership not cross-linked")
    print("EMA IA1 lower-stage nodes: only pelvic 336, any para-aortic 125, neither 1")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, help="optional directory of saved public originals, verify SHA-256")
    parser.add_argument("--index-dir", type=Path, help="optional directory of three saved public novelty CSV snapshots")
    parser.add_argument("--rerender", action="store_true", help="use pdftoppm and Pillow to remeasure the saved slide")
    args = parser.parse_args()
    if args.rerender and not args.source_dir:
        parser.error("--rerender requires --source-dir")
    data = json.loads((HERE / "evidence.json").read_text(encoding="utf-8"))
    run(data)
    check_graph(data, args.source_dir, args.rerender)
    if args.source_dir:
        check_sources(data, args.source_dir)
    if args.index_dir:
        check_index(data, args.index_dir)
