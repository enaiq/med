#!/usr/bin/env python3
"""Calibrate Chen 2021 S3 frequency axis and compare outlined bars to Table 2."""
import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path
from statistics import median
from urllib.request import urlopen
from xml.etree import ElementTree as ET
from PIL import Image

PM = "https://pmc-oa-opendata.s3.amazonaws.com/PMC9581020.1/"
F = "Image2.JPEG"
X = "PMC9581020.1.xml"


def dark_runs(image, x0, x1, y0, y1, threshold):
    # Require the median in each channel across the horizontal strip to be dark.
    p = image.load()
    lines = [y for y in range(y0,y1) if all(
        median(p[x,y][k] for x in range(x0,x1)) < threshold for k in range(3))]
    out=[]
    for y in lines:
        if not out or y > out[-1][-1]+1:
            out.append([y,y])
        else:
            out[-1][1]=y
    return out


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--inputs",type=Path,help="optional local source directory; no writes")
    opt = cli.parse_args()
    def get(name):
        return (opt.inputs/name).read_bytes() if opt.inputs else urlopen(PM+name,timeout=25).read()
    bf, bx = get(F), get(X)
    picture=Image.open(BytesIO(bf)).convert("RGB")
    mainxml=ET.fromstring(bx)
    t2=next(t for t in mainxml.iter("table-wrap") if t.get("id")=="T2")
    rows=[[" ".join("".join(c.itertext()).split()) for c in r.findall("td")] for r in t2.findall(".//tbody/tr")]
    counts={k:sum(int(v) for a,_,v in rows if a==k) for k in {a for a,_,_ in rows}}
    ticks=dark_runs(picture,400,406,450,2042,200)
    assert len(ticks)==4 and all(len(t)==2 for t in ticks)
    mids=[sum(t)/2 for t in ticks]
    slopes=[a-b for a,b in zip(mids[1:],mids)]
    assert max(slopes)-min(slopes) <= 1
    scale=median(slopes)/200
    thresholds={"axis":200,"box":55}
    specs={"GBM, RTK I":(1797,1845,1989,2034),
           "GBM, RTK II":(1961,2009,1989,2034)}
    bars={}
    for label, ps in specs.items():
        top,bottom=dark_runs(picture,*ps,thresholds["box"])
        h=(sum(bottom)-sum(top))/2
        lo,hi=bottom[0]-top[1],bottom[1]-top[0]
        bars[label]={"strip_xy":ps,"dark_horizontal_y_runs":[top,bottom],
                     "frame_midline_height_px":h,"frame_height_using_ink_edges_px":[lo,hi],
                     "frame_midline_height_frequency_units":round(h/scale,8),
                     "frame_height_using_ink_edges_frequency_units":[round(f/scale,8) for f in (lo,hi)],
                     "table2_errors":counts[label],"table2_size_if_plotted_px":round(counts[label]*scale,8)}
    control=(1140,1188,273,2034)
    return {"axes":{"y_tick_strip":[400,406,450,2042],"ticks_frequency_top_down":[600,400,200,0],
                "dark_y_runs":ticks,"spacings_px":slopes,"pixels_per_frequency_unit":scale},
            "outlined_bars":bars,"RGB_dark_thresholds":thresholds,"image_size":picture.size,
            "negative_control_EPN_PF_A":{"strip_xy":control,"dark_runs":dark_runs(picture,*control,55)},
            "table_2_all_errors":sum(counts.values()),
            "source_sha256":{F:hashlib.sha256(bf).hexdigest(),X:hashlib.sha256(bx).hexdigest()}}


if __name__=="__main__":
    print(json.dumps(main(),ensure_ascii=False,indent=2,sort_keys=True))
