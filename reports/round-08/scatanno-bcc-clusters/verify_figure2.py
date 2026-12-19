#!/usr/bin/env python3
"""Digitize Figure 2B's filled bar heights from the pinned publisher image."""
import argparse
from hashlib import sha256
import io
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

from PIL import Image

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13568823.1/"
SOURCES = {
    "figure": ("scat-fig2.webp", PMC + "qzaf108f2.webp",
               "8e6fd417246f223c31b344b73e0084751c41e53f0247eee27f8743dc873f865b"),
    "paper": ("scat-paper.xml", PMC + "PMC13568823.1.xml",
              "50076735309b8df0b2fc9abd15a90385cc92ec414893e72c99d80c10d35afd8b"),
}
# Horizontal spans are interior to the labeled bars in Fig 2B.
BARS = {
    "scATAnno": (112, 172), "Signac": (190, 248), "Cellcano": (269, 328),
    "SingleR": (346, 405), "scJoint": (425, 484), "Seurat": (504, 560),
}


def median(values):
    s = sorted(values)
    return s[len(s)//2] if len(s) % 2 else (s[len(s)//2 - 1] + s[len(s)//2]) / 2


def read(label, local):
    name, url, checksum = SOURCES[label]
    if local:
        b = (local / name).read_bytes()
    else:
        with urlopen(Request(url, headers={"User-Agent": "Reproducibility audit/1.0"}),
                     timeout=30) as r:
            b = r.read(2 * 1024 * 1024)
    if sha256(b).hexdigest() != checksum:
        raise ValueError("Publication file hash mismatch: " + label)
    return b


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path)
    args = p.parse_args()
    im = Image.open(io.BytesIO(read("figure", args.source_dir))).convert("RGB")
    xml = ET.fromstring(read("paper", args.source_dir))
    statement = next(txt for element in xml.iter("p")
                     if "accuracy of 0.715" in (txt := " ".join("".join(element.itertext()).split()))
                     and "0.581" in txt and "Figure 2B" in txt)
    stated = dict((label, float(re.search(re.escape(label) + r" (?:achieved|with) (?:the highest |an )?accuracy of ([0-9.]+)",
                                          statement).group(1))) for label in ("scATAnno", "Signac", "Cellcano"))
    pix = im.load()
    # Find six visibly labeled dark ticks with an independent x strip to the left of the axis.
    ytick = [y for y in range(475, 758)
             if sum(sum(pix[x, y]) < 360 for x in range(96, 102)) >= 5]
    assert ytick == [482, 537, 592, 646, 701, 756]
    y1, *_, y0 = ytick
    assert all(abs((y0-y)/(y0-y1) - (1 - step/5)) < .003 for step, y in enumerate(ytick))
    discovered = {}
    for method, (a, b) in BARS.items():
        color = tuple(median([pix[x, 700][i] for x in range(a, b)]) for i in range(3))
        def top(radius, required_share):
            for y in range(470, 701):
                count = sum(sum((v - c)**2 for v,c in zip(pix[x,y],color)) < radius**2
                            for x in range(a,b))
                if count > required_share*(b-a):
                    return y
            raise ValueError("Missing color: " + method)
        t = top(28, .65)
        tops = [top(radius, share) for radius in (20, 28, 36) for share in (.6, .65, .75)]
        # Four pixels about the extremes permit both axis-registration and color-edge reading.
        lo_y, hi_y = min(tops)-4,max(tops)+4
        convert = lambda y: (y0-y)/(y0-y1)
        low, high = convert(hi_y), convert(lo_y)
        discovered[method] = {
            "interior_x": (a,b), "top_pixel": t, "sensitivity_top_pixel_range": (min(tops),max(tops)),
            "digitized_height": round(convert(t), 6),
            "conservative_height_interval": (round(low,6), round(high,6)),
            "stated_as_fig2B_in_text": stated.get(method),
            "prose_within_plot_interval": (low <= stated[method] <= high if method in stated else None),
        }
    assert discovered["scATAnno"]["prose_within_plot_interval"]
    assert not (discovered["Signac"]["prose_within_plot_interval"] or
                discovered["Cellcano"]["prose_within_plot_interval"])
    print(json.dumps({
        "source_provenance": {k: dict(url=v[1],sha256=v[2]) for k,v in SOURCES.items()},
        "panel": "Figure 2B: B-cell lymphoma",
        "image_size": im.size,
        "y_ticks_from_1_to_0": ytick,
        "methods": discovered,
        "other_panel_manual_transcript": {"Figure 2G Signac Average accuracy": 0.715,
                                          "population": "FACS-sorted PBMC, across six tasks"},
    },indent=2,ensure_ascii=False))

if __name__=="__main__":
    main()
