#!/usr/bin/env python3
"""Digitize figure 5 only. The coordinates are of publisher JPEGs, not patient data."""
import argparse
import hashlib
import io
import json
from pathlib import Path

import numpy as np
from PIL import Image

from verify_metrics import SOURCES, fetch

# x(0), x(1), y(1), y(0) are located on (or interpolated from) the printed
# major-radius grid/tick antialiasing. y increases down in the JPEG.
SETTINGS = {
    "5A": ("cbm-23-03-430-g005a.jpg", (58., 437., 34.7, 282.3),
           (228, 267, (172, 195, 219, 242, 265)), (36, 74), (40, 74)),
    "5B": ("cbm-23-03-430-g005a.jpg", (57.5, 431.5, 701.5, 946.),
           (228, 267, (837, 861, 883, 906, 928)), (31, 39), (31, 39)),
    "5C": ("cbm-23-03-430-g005b.jpg", (55.5, 412., 34.4, 266.2),
           (216, 251, (163, 185, 207, 228, 250)), (26, 26), (26, 26)),
    "5D": ("cbm-23-03-430-g005b.jpg", (51.5, 411.25, 663.9, 899.),
           (213, 251, (794, 817, 838, 860, 882)), (21, 23), (21, 23)),
}
# Colors measured from the five legend strokes; hue is normalized to [0,180].
HUE = [(76, 87), (89, 100), (102, 111), (116, 132), (18, 29)]
LABEL5 = {"5A": .775, "5B": .775, "5C": .770, "5D": .760}
PDF_HASH = "9a02ec96e131b4f715d386b8c3ba7c75a5f368ece82a28988d0c311164f5be47"
PDF_RASTERS = {
    "5A": (241, (9.85, 386.3, 12.5, 258.4), (181, 215, (148, 171, 194, 217, 240))),
    "5B": (244, (9.85, 381.5, 12.6, 254.5), (177, 210, (146, 168, 191, 214, 236))),
    "5C": (254, (9.4, 365.5, 11.7, 243.9), (169, 202, (140, 162, 184, 205, 227))),
    "5D": (256, (9.5, 368.8, 11.8, 248.0), (170, 203, (143, 165, 187, 208, 230))),
}


def opening_vertical(a, threshold=8):
    starts = np.lib.stride_tricks.sliding_window_view(a, threshold, axis=0).all(axis=2)
    b = np.zeros_like(a)
    for i in range(threshold):
        b[i:i + len(starts)] |= starts
    return b


def mask_by_color(im, x, y, legend, hue):
    l, r, lines = legend
    mask = (im[:, :, 0] >= hue[0]) & (im[:, :, 0] <= hue[1]) & (im[:, :, 1] >= 34)
    for line in lines:
        mask[np.ix_(abs(y - line) <= 4, (x >= l) & (x <= r))] = False
    return mask


def detect_verticals(mask, x, minimum=8):
    counts = opening_vertical(mask, minimum).sum(axis=0)
    selected = []
    for i in counts.argsort()[::-1]:
        if counts[i] < minimum:
            break
        if all(abs(x[i] - v) > 2 for v in selected):
            selected.append(int(x[i]))
    return sorted(selected)


def grid_fit(x, by_n, x0, span):
    """Allow ±2 px origin and ±3 px span; nearest FPR grid in pixel units."""
    def fit(n):
        candidates = []
        for a in np.arange(x0 - 2, x0 + 2.01, .25):
            for scale in np.arange(span - 3, span + 3.01, .25):
                z = (x - a) * n / scale
                r = abs(z - np.rint(z)) * scale / n
                candidates.append((r.mean(), abs(a-x0)+abs(scale-span), float(a), float(scale), float(r.max())))
        ave, _, origin, width, worst = min(candidates)
        return {"denominator": n, "mean_abs_pixels": round(float(ave), 5),
                "max_abs_pixels": round(float(worst), 5), "x0": origin, "span": width}
    return [fit(n) for n in sorted(set(by_n))]


def plateau_bounds(mask, x, y, stem, n, m, d):
    x0, x1, y1, y0 = stem
    # Pan the measured axes within a half-pixel; retain only unique
    # heights across those perturbations. Any unobserved run belongs
    # to the monotone range between the neighboring observed runs.
    t = (x1 - x0) / n
    output = []
    rows = []
    for j in range(n):
        choices = []
        center = x0 + t * (j + .5)
        for dx in [-.5, 0, .5]:
            vals = mask[:, abs(x - round(center + dx)) <= 2].sum(axis=1)
            hit = y[vals >= 4]
            if len(hit) == 0 or hit.max() - hit.min() > 3:
                choices.append(None)
                continue
            h = hit.mean()
            heights = set()
            for dy1 in [-.5, 0, .5]:
                for dy0 in [-.5, 0, .5]:
                    v = (y0 + dy0 - h) * m / (y0 + dy0 - y1 - dy1)
                    heights.add(round(v))
            choices.append(next(iter(heights)) if len(heights) == 1 else None)
        estimate = choices[0] if len(set(choices)) == 1 else None
        output.append(estimate)
        rows.append({"x_mid": round(center, 4), "false_positive_step_index": j, "plotted_tp_height": estimate})
    known = [v for v in output if v is not None]
    assert known == sorted(known), (stem, output)
    lower = np.maximum.accumulate([0 if v is None else v for v in output])
    upper = np.minimum.accumulate([m if v is None else v for v in output][::-1])
    lo, hi = float(sum(lower) / (n * m)), float(sum(upper) / (n * m))
    return {
        "fold_5_printed_legend": d,
        "visible_plateaus": len(known),
        "plateaus": rows,
        "area_bounds_given_axes_step_grid": [round(lo, 9), round(hi, 9)],
        "intersects_legend_rounding_interval": lo <= d + .0005 and hi >= d - .0005,
    }


def analyze_image(image, panel, source, axes, legend, marginal, dimensions):
    image = np.array(image.convert("HSV"), dtype=float)
    image[:, :, 0] *= 180 / 255
    x0, x1, y1, y0 = axes
    x = np.arange(int(x0) - 2, int(x1) + 3)
    y = np.arange(int(y1) - 2, int(y0) + 3)
    im = image[np.ix_(y, x)]
    masks = [mask_by_color(im, x, y, legend, hue) for hue in HUE]
    positions = [detect_verticals(mask, x) for mask in masks]
    union = np.array([v for row in positions for v in row])
    fits = grid_fit(union, [*marginal, dimensions[0], 2 * dimensions[0]], x0, x1 - x0)
    y_positions = [detect_verticals(mask.T, y) for mask in masks]
    y_union = np.array([v for row in y_positions for v in row])
    y_fits = grid_fit(y_union, [*marginal, dimensions[1]], y1, y0 - y1)
    return {
        "source": source, "axes_pixel_positions": axes,
        "x_grid_fits": fits, "vertical_stroke_centers_by_fold": positions,
        "y_grid_fits": y_fits, "horizontal_levels_by_fold": y_positions,
        "fit_scope": "Selected comparator denominators, not inferred patient counts",
        "hypothesized_steps_x_y": dimensions,
        "fold_5_geometry": plateau_bounds(masks[-1], x, y, axes, *dimensions, LABEL5[panel]),
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--source-dir", type=Path)
    p.add_argument("--pdf", type=Path, help="Optional version-of-record PDF for separately embedded rasters")
    a = p.parse_args()
    images = {}
    out = {}
    if a.pdf:
        import fitz
        assert hashlib.sha256(a.pdf.read_bytes()).hexdigest() == PDF_HASH
        pdf = fitz.open(a.pdf)
    for panel, (file, axes, legend, marginal, dimensions) in SETTINGS.items():
        if file not in images:
            b = fetch(file, a.source_dir)
            assert hashlib.sha256(b).hexdigest() == SOURCES[file]
            images[file] = Image.open(io.BytesIO(b))
        r = {"pmc_jpg": analyze_image(images[file], panel, file, axes, legend, marginal, dimensions)}
        if a.pdf:
            oid, pdf_axes, pdf_legend = PDF_RASTERS[panel]
            pix = fitz.Pixmap(fitz.csRGB, fitz.Pixmap(pdf, oid))
            rgb = Image.frombytes("RGB", [pix.width, pix.height], pix.samples)
            r["publisher_pdf_raster"] = analyze_image(
                rgb, panel, f"PMC13059889.1.pdf image object {oid}",
                pdf_axes, pdf_legend, marginal, dimensions)
        out[panel] = r
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
