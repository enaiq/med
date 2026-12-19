#!/usr/bin/env python3
"""Recover minimum exact empirical ROC grids from the publisher's path endpoints."""
import argparse
import hashlib
import json
import urllib.request
from pathlib import Path
import fitz

SOURCE = "https://www.nature.com/articles/s41746-025-02265-y.pdf"
MIRROR = ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12847898.1/"
          "PMC12847898.1.pdf")
SEQ = {"AD":range(735,741), "PD":range(844,850),
       "FTD":range(854,860), "OB":range(864,870)}
COLS = {(230,23,23),(230,230,23),(23,230,23),
        (23,230,230),(23,23,230),(230,23,230)}
TOL = .003
LIMIT = 900

def solve(d):
    items=d["items"]
    assert d["type"] == "s" and len(items) > 120
    color = tuple(round(v*255) for v in d["color"])
    assert color in COLS and all(q[0] in {"l","c"} for q in items)
    # Ignore cubic control points: they are drawing handles, not ROC vertices.
    p0, p1 = items[0][1],items[-1][-1]
    pts = [p0]+[q[-1] for q in items]
    ret = []
    for ai, label in enumerate(("horizontal","vertical")):
        span=abs(p1[ai]-p0[ai])
        assert 60.15 < span < 60.17
        obs = sorted(set(abs(q[ai]-p0[ai]) for q in pts))
        fits = []
        em = {}
        for n in range(1,LIMIT+1):
            error=max(abs(x-round(x*n/span)*span/n) for x in obs)
            if error<=TOL:
                fits.append(n)
                em[n] = error
        if not fits:
            raise ValueError("grid missing for "+label)
        ret.append((label, {"distinct_path_endpoint_axis_values":len(obs),
            "compatible_denominators":fits, "minimum":fits[0],
            "max_residual_pdf_points_at_minimum":round(em[fits[0]],8)}))
    return {"rgb":color,"axes":dict(ret)}

def main():
    a=argparse.ArgumentParser()
    a.add_argument("--pdf", type=Path, default=Path("wu-main.pdf"))
    a.add_argument("--fetch", action="store_true")
    args=a.parse_args()
    if args.fetch and not args.pdf.exists():
        try:
            data=urllib.request.urlopen(SOURCE,timeout=40).read()
        except (OSError,ValueError):
            data=urllib.request.urlopen(MIRROR,timeout=40).read()
        assert data.startswith(b"%PDF")
        args.pdf.write_bytes(data)
    sha=hashlib.sha256(args.pdf.read_bytes()).hexdigest()
    fixed={"AD":(188,230),"PD":(138,225),"FTD":(388,343),"OB":(162,150)}
    with fitz.open(args.pdf) as pdf:
        page=pdf[9]
        assert not page.get_images() and "AUC = 0.577" in page.get_text()
        d={g["seqno"]:g for g in page.get_drawings()}
        out={"pdf_sha256":sha,"physical_page":10,
             "publisher_pdf":SOURCE,"identical_open_archive_pdf":MIRROR,
             "tolerance_pdf_points":TOL,"search_max_denominator":LIMIT,"panels":{}}
        for cohort,seq in SEQ.items():
            curves={}
            for ix,s in enumerate(seq,1):
                q=solve(d[s])
                assert tuple(v["minimum"] for v in q["axes"].values()) == fixed[cohort]
                for v in q["axes"].values():
                    assert v["compatible_denominators"] == list(range(v["minimum"],LIMIT+1,v["minimum"]))
                curves[str(ix)] = q
            assert len({tuple(v["rgb"]) for v in curves.values()}) == 6
            out["panels"][cohort]={"individual_gene_ROCs":curves,
                "shared_minimum_axis_denominators_horizontal_vertical":fixed[cohort]}
        print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
