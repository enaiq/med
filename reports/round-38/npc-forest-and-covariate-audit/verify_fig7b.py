#!/usr/bin/env python3
"""Audit published figure markers. Output only aggregate counts and public axis positions."""
import argparse
import hashlib

import json
from pathlib import Path
import re
import subprocess
import urllib.request

import fitz
import numpy as np
from scipy.ndimage import find_objects, label


def source(checks, key, source_dir):
    v = checks[key]
    if source_dir:
        data = (source_dir / v["filename"]).read_bytes()
    else:
        with urllib.request.urlopen(v["url"], timeout=90) as response:
            data = response.read()
    assert hashlib.sha256(data).hexdigest() == v["sha256"], v["filename"]
    return data


def pdftext(raw):
    return subprocess.run(["pdftotext", "-raw", "-", "-"], input=raw,
                          stdout=subprocess.PIPE, check=True).stdout.decode()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path)
    args = p.parse_args()
    checks = json.loads(Path(__file__).with_name("figure-sources.json").read_text())
    paper = source(checks, "article_pdf", args.source_dir)
    table = source(checks, "table_s8", args.source_dir)
    paper_text = " ".join(pdftext(paper).split())
    assert re.search(r"EBV DNA copy number \(> 4000 vs ≤ 4000 copies/mL\)", paper_text)
    assert "EBV DNA level in the NPC Cohort B (n = 128)" in paper_text
    table_text = " ".join(pdftext(table).split())
    assert "Clinical stage I-II 9 III-IV 119 Plasma EBV DNA level I-II 9 III-IV 119" in table_text
    n = 128

    doc = fitz.open(stream=paper, filetype="pdf")
    page, xref = 14, 274
    assert xref in [x[0] for x in doc[page].get_images()]
    pix = fitz.Pixmap(fitz.csRGB, fitz.Pixmap(doc, xref))
    assert (pix.height, pix.width, pix.n) == (2500, 1957, 3)
    whole = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, 3)
    # The three native dark pixels rows below the horizontal frame all encode these tick columns.
    ticks = []
    for y in (439, 444, 448):
        tick_mask = whole[y, 720:1010].max(axis=1) < 100
        component, _ = label(tick_mask)
        positions = [(sl[0].start + sl[0].stop - 1)/2 + 720 for sl in find_objects(component)]
        assert positions == [745., 785., 825., 865., 905., 945., 984.5]
        ticks.append(positions)
    # Axis labels read from Figure 7b: 0, 2, 4, 6, 8, 10, 12.
    threshold_x = ticks[0][1]
    # y=80 excludes the outer border but leaves the dot panel; the crop runs to y=434.
    x0, x1, y0, y1 = 734, 1008, 80, 435
    rgb = whole[y0:y1, x0:x1].astype(np.int16)
    r, g, b = rgb.transpose(2, 0, 1)

    def count(mask, buffer_px, minimum_area=20):
        parts, _ = label(mask, structure=np.ones((3, 3), dtype=bool))
        components = find_objects(parts)
        counts = {"definitely_below": 0, "definitely_above": 0,
                  "within_buffer": 0, "eligible_components": 0}
        margin = 1
        for obj_id, (rows, cols) in enumerate(components, start=1):
            if not (5 <= rows.stop-rows.start <= 8 and 5 <= cols.stop-cols.start <= 8):
                continue
            if np.count_nonzero(parts[rows, cols] == obj_id) < minimum_area:
                continue
            neighborhood = parts[max(0, rows.start-margin):rows.stop+margin,
                                 max(0, cols.start-margin):cols.stop+margin]
            if np.any((neighborhood > 0) & (neighborhood != obj_id)):
                continue
            counts["eligible_components"] += 1
            if x0+cols.stop-1 < threshold_x-buffer_px:
                counts["definitely_below"] += 1
            elif x0+cols.start > threshold_x+buffer_px:
                counts["definitely_above"] += 1
            else:
                counts["within_buffer"] += 1
        return counts

    standard = (b-r >= 20) & (b-g >= 10) & (r < 210)
    tests = []
    for chroma in (16, 20, 24, 28):
        mask = (b-r >= chroma) & (b-g >= chroma//2) & (r < 210)
        for buffer_px in (6, 8, 10, 12):
            tests.append({"chroma_floor": chroma, "buffer_px": buffer_px, **count(mask, buffer_px)})
    minima = {k: min(t[k] for t in tests) for k in ("definitely_below", "definitely_above")}
    assert min(minima.values()) > 9
    negative = count((r-b >= 20) & (r-g >= 10) & (b < 210), 8)
    assert negative["eligible_components"] == 0

    print(json.dumps({
        "figure": "7b, journal PDF page 15, 0-based xref 274",
        "cohort_caption_n": n,
        "threshold_copies_per_ml": 4000,
        "threshold_log2_ebv_over_1000": 2,
        "pixel_axis_ticks_x": ticks[0],
        "standard_filter": count(standard, 8),
        "conservative_bounds_across_filters": minima,
        "if_caption_marks_128_patients": {
            "at_or_below_range": [minima["definitely_below"], n-minima["definitely_above"]],
            "above_range": [minima["definitely_above"], n-minima["definitely_below"]]
        },
        "red_chroma_negative_control": negative,
        "sensitivity": tests,
        "table_s8_pair_for_both_stage_and_ebv": [9, 119]
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
