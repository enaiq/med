#!/usr/bin/env python3
"""Count rendered Event runs in Fig. 2C; no gene-expression or individual records are needed."""
import argparse, hashlib, io, json
from pathlib import Path
from urllib.request import urlopen
import fitz  # PyMuPDF
import numpy as np
from PIL import Image

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC8560041.1/"
SOURCES = {
    "pdf": ("PMC8560041.1.pdf", "3d69735693fac24830e5fb79add261680aa59a9a14ffa2e3554967ff2fbc7a86"),
    "jpg": ("goab023f2.jpg", "552c62f1bfd29787d31de2d7ccfc06cdbb0030dff295c85836a37e829f03eaed")
}

def source(kind, local):
    name, digest = SOURCES[kind]
    if local:
        data = Path(local).read_bytes()
    else:
        with urlopen(BASE + name, timeout=120) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("Unexpected source version: " + kind)
    return data

def runs(bits):
    return int(bits[0]) + int((~bits[:-1] & bits[1:]).sum())

def scan(image_bytes, x1, x2, ys, dimensions):
    image = Image.open(io.BytesIO(image_bytes)).convert("RGB")
    assert image.size == dimensions, image.size
    rgb = np.asarray(image).astype(float)
    # x bounds and y coordinates are inclusive, zero-based. R-G isolates pink from green.
    vals = rgb[ys, x1:x2+1, 0] - rgb[ys, x1:x2+1, 1]
    sensitivity = [runs(row > threshold) for row in vals for threshold in (0, 10)]
    pooled = vals.mean(axis=0) > 10
    boundaries = 1 + np.where(pooled[:-1] != pooled[1:])[0]
    n_pixels = len(pooled)
    grids = {}
    for n in (93, 94, 145, 187):
        # Fixed plotting area, without optimizing the origin or scale.
        centers = ((np.arange(n) + .5) * n_pixels / n).astype(int)
        distance = np.abs(boundaries*n/n_pixels - np.round(boundaries*n/n_pixels))*n_pixels/n
        grids[str(n)] = {
            "red_centers": int(pooled[centers].sum()),
            "mean_edge_to_grid_distance_px": round(float(distance.mean()), 3),
            "max_edge_to_grid_distance_px": round(float(distance.max()), 3)
        }
    return {
         "size": list(image.size), "event_x": [x1,x2], "event_y": list(ys),
         "n_pixel_rows_times_thresholds": len(sensitivity),
         "min_red_runs": min(sensitivity), "max_red_runs": max(sensitivity),
         "principal_rowmean_red_runs": runs(pooled), "principal_color_transitions": len(boundaries),
         "principal_fixed_grids": grids
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdf"); ap.add_argument("--jpg")
    args = ap.parse_args()
    pdf, jpg = source("pdf", args.pdf), source("jpg", args.jpg)
    with fitz.open(stream=pdf, filetype="pdf") as doc:
        page = doc[4]  # fifth PDF page (printed page 455)
        images = [v for v in page.get_images() if (v[2],v[3]) == (902,774)]
        assert len(images) == 1
        embedded = doc.extract_image(images[0][0])["image"]
    out = {"source_sha256": {k:v[1] for k,v in SOURCES.items()},
           "pdf_image": scan(embedded, 23,701,[480,481,482,483],(902,774)),
           "pmc_jpg": scan(jpg,18,559,[382,383,384,385,386],(720,618))}
    print(json.dumps(out, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
