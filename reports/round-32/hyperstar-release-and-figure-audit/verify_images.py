#!/usr/bin/env python3
"""Compare published raster draws and text labels from a hash-pinned publisher supplement."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

import fitz  # PyMuPDF

M = json.loads(Path(__file__).with_name("image-sources.json").read_text(encoding="utf-8"))
NS = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
DO_RE = re.compile(rb"([-.\d ]+) cm\s*/(Im\d+) Do")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def text_word(p, word):
    matches = [w[:4] for w in p.get_text("words") if w[4] == word]
    assert len(matches) == 1, (word, matches)
    return matches[0]


def center(rect, axis):
    return (rect[axis] + rect[axis + 2]) / 2


def roundrect(a):
    return [round(float(x), 2) for x in a]


def labels(p):
    words = p.get_text("words")
    rows = [(x, center(text_word(p, x), 1)) for x in ["Scanpy", "STAGATE", "HyperSTAR"]]
    single = text_word(p, "Single")
    cell = text_word(p, "cell")
    assert abs(center(single, 1) - center(cell, 1)) < 0.2
    cols = [("Single cell", (single[0] + cell[2]) / 2)]
    cols += [(x, center(text_word(p, x), 0)) for x in ["Bin20", "Bin50", "Bin100"]]
    assert len(words) > len(rows) + len(cols)
    return rows, cols


def draws(d, p):
    resources = {entry[7]: entry[0] for entry in p.get_images(full=True)}
    ids = p.get_contents()
    contents = b"\n".join(d.xref_stream(i) for i in ids)
    found = []
    for group, name in DO_RE.findall(contents):
        matrix = list(map(float, group.split()))
        width, b, c, height, x, y = matrix
        assert abs(b) < 0.001 and abs(c) < 0.001 and width > 0 and height > 0
        name = name.decode("ascii")
        xref = resources[name]
        top = p.rect.height - y - height
        found.append({"xref": xref, "resource": name, "matrix": matrix,
                      "bbox": roundrect([x, top, x + width, top + height])})
    assert len(found) == len(p.get_image_info()), (p.number, len(found))
    return found


def info(d, xref):
    p = fitz.Pixmap(d, xref)
    assert p.n == 3 and not p.alpha
    return {"dimensions": [p.width, p.height], "decoded_rgb_sha256": sha(p.samples),
            "raw_pdf_stream_sha256": sha(d.xref_stream_raw(xref))}


def label_xref(draws_, x, y):
    choices = [i for i in draws_ if i["bbox"][0] < x < i["bbox"][2]
               and i["bbox"][1] < y < i["bbox"][3]]
    assert len(choices) == 1, (x, y, choices)
    return choices[0]


def captions(z):
    word = zipfile.ZipFile(io.BytesIO(z.read(M["caption_member"])))
    root = ET.fromstring(word.read("word/document.xml"))
    paras = ["".join(t.text or "" for t in p.findall(".//w:t", NS))
             for p in root.findall(".//w:p", NS)]
    n22, n23 = [next(i for i, p in enumerate(paras) if p.startswith(f"Figure S{n} "))
                for n in [22, 23]]
    text22, text23 = [" ".join(paras[i:i+2]) for i in [n22, n23]]
    assert all(t in text22 for t in ["Allen Brain Atlas", "Scanpy", "STAGATE", "HyperSTAR",
                                     "Single cell", "bin 20", "bin 50", "bin 100"])
    assert all(t in text23 for t in ["Allen Brain Atlas", "HyperSTAR", "bin 20"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--supplement-zip", type=Path)
    args = ap.parse_args()
    a = M["archive"]
    if args.supplement_zip:
        raw = args.supplement_zip.read_bytes()
    else:
        with urllib.request.urlopen(a["url"], timeout=60) as f:
            raw = f.read()
    assert sha(raw) == a["sha256"]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        captions(z)
        pdf = z.read(M["pdf_member"]["name"])
    assert sha(pdf) == M["pdf_member"]["sha256"]
    d = fitz.open(stream=pdf, filetype="pdf")
    assert len(d) == 29

    p, q = d[21], d[22]
    d22, d23 = draws(d, p), draws(d, q)
    rows, cols = labels(p)
    by_panel = {}
    for r, y in rows:
        for c, x in cols:
            by_panel[r + "/" + c] = label_xref(d22, x, y)
    assert len(by_panel) == 12 and len({tuple(x["bbox"]) for x in by_panel.values()}) == 12
    panel = by_panel["Scanpy/Bin50"]
    panel2 = by_panel["STAGATE/Bin50"]
    assert panel["xref"] == panel2["xref"] == 23 and panel["resource"] == panel2["resource"] == "Im5"
    assert panel["bbox"] != panel2["bbox"]
    nums = {p: v["xref"] for p, v in by_panel.items()}
    samepairs = [[a, b] for i, (a, n) in enumerate(nums.items())
                 for b, m in list(nums.items())[i+1:] if n == m]
    assert samepairs == [["Scanpy/Bin50", "STAGATE/Bin50"]]
    bin20_label = text_word(q, "Bin20-HyperSTAR")
    positive_bin20_s22 = by_panel["HyperSTAR/Bin20"]
    positive_bin20_s23 = label_xref(d23, center(bin20_label, 0), 100)
    assert positive_bin20_s22["xref"] == positive_bin20_s23["xref"] == 274
    # The reference image itself lies in the upper-left part of both pages.
    allen22 = [v for v in d22 if v["xref"] == 275]
    allen23 = [v for v in d23 if v["xref"] == 275]
    assert len(allen22) == len(allen23) == 1
    assert all(0 < v["bbox"][0] < 50 and 0 < v["bbox"][1] < 80 for v in allen22 + allen23)

    res = {
        "doi": M["doi"], "pdf_n_pages": len(d), "page_s22": 22, "page_s23": 23,
        "s22_grid_n_draws": len(by_panel), "s22_grid_n_unique_xrefs": len(set(nums.values())),
        "s22_grid_n_pairwise_comparisons": len(nums)*(len(nums)-1)//2,
        "s22_grid_panels": by_panel, "s22_grid_repeated_xref_pairs": samepairs,
        "bin50_row_label_bbox": {r: roundrect(text_word(p, r)) for r, _ in rows},
        "bin50_column_label_bbox": roundrect(text_word(p, "Bin50")),
        "bin50_duplicate_resource": info(d, 23),
        "distinct_adjacent_controls": {str(x): info(d, x) for x in [21, 22, 24, 25, 26]},
        "positive_reference_reuse": {"s22a": allen22[0], "s23a": allen23[0], **info(d, 275)},
        "positive_hyperstar_bin20_reuse": {"s22b": positive_bin20_s22, "s23b": positive_bin20_s23,
                                           **info(d, 274)},
    }
    print(json.dumps(res, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
