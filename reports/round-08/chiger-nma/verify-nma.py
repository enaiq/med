#!/usr/bin/env python3
"""Measure the thresholds figure from its original JPEG raster panels.
Requires Pillow. Accepts the complete public DOCX (as distributed by Springer)
or a directory with its three extracted panels.
"""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from statistics import median
from zipfile import ZipFile

from PIL import Image

X = json.loads(Path(__file__).with_name("nma-cells.json").read_text(encoding="utf-8"))


def load_images(s):
    by = X["axes"]
    if s.is_file():
        with ZipFile(s) as Z:
            return {p: Z.read(v["archive_member"]) for p,v in by.items()}
    return {
        p: (s / f"{v['relationship']}-{Path(v['archive_member']).name}").read_bytes()
        for p,v in by.items()
    }


def blue(rgb):
    r, g, b = rgb
    return b >= 135 and b - g >= 22 and g - r >= 24 and r < 150


def red(rgb):
    r, g, b = rgb
    return r >= 155 and r - g >= 85 and r - b >= 85


def run(original):
    images = {p: Image.open(BytesIO(b)).convert("RGB") for p,b in original.items()}
    measured = []
    for row in X["selected_bars"]:
        p = row["panel"]
        img = images[p]
        lo = X["axes"][p]["x_0"]
        scale = X["axes"][p]["x_100"] - lo
        yr = row["y_center"]
        cent = []
        for y in range(yr - 4, yr + 5):
            blues = [x for x in range(lo - 6, lo + 735) if blue(img.getpixel((x,y)))]
            reds = [x for x in range(lo - 6, lo + 735) if red(img.getpixel((x,y)))]
            assert blues and abs(min(blues) - lo) <= 2
            # End coordinates after each colour, robust to JPEG and overlaid text.
            cent.append((1 + max(blues), 1 + max(reds) if len(reds) > 2 else 1 + max(blues)))
        mid, hi = map(int, map(median, zip(*cent)))
        b = 100*(mid-lo)/scale
        r = 100*(hi-mid)/scale
        assert abs(b-row["superiority_label_pct"]) < 1.8
        assert hi > X["axes"][p]["x_100"], (p,row["label"],hi)
        measured.append({
            **row,
            "mcid_as_printed": X["axes"][p]["mcid_label"],
            "posterior_cri_as_printed": row["hedges_g_ci"],
            "x_blue_end":mid, "x_red_end":hi,
            "blue_pct_approx":round(b,1), "red_pct_approx":round(r,1),
            "stack_total_pct_approx":round(b+r,1),
            "implied_overlapping_mass_pct_approx":round(b+r-100,1),
            "red_complement_pct_at_or_above_positive_magnitude_approx":round(100-r,1)
        })
    return {
        "jpeg_sha256":{p:sha256(b).hexdigest() for p,b in original.items()},
        "axis_note":"Widths measured on the original raster; values are approximate and not posterior draws.",
        "measured_bars":measured
    }


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("original_docx_or_panels", type=Path)
    args=a.parse_args()
    print(json.dumps(run(load_images(args.original_docx_or_panels)),indent=2,ensure_ascii=False))
