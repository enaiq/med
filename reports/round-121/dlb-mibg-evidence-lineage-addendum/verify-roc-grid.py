#!/usr/bin/env python3
"""Recover a public ROC graphic's false-positive-rate lattice. No network."""
import argparse
import hashlib
import json
import sys
from io import BytesIO
from itertools import groupby
from math import sqrt
from pathlib import Path
from statistics import mean

HUES = ("red","green","blue")
SHA = "d8f2fa03012f1ed76cb257f57f4667caca83342a7f1624b394419c0505760c7e"

def contiguous(numbers):
    return [[n for _,n in g] for _,g in groupby(enumerate(numbers),lambda p:p[1]-p[0])]

def extract(p):
    from PIL import Image
    data=sys.stdin.buffer.read() if p=="-" else Path(p).read_bytes()
    with Image.open(BytesIO(data)) as src:
        assert src.size == (393,260)
        px = src.convert("RGB")
        assert hashlib.sha256(px.tobytes()).hexdigest() == "3674557cbc46b03c6d0f2fa8ea7b0c1441e3596127b263acf4b198c57916a0b0"
        pixels = px.load()
        out={}
        for c, name in enumerate(HUES):
            xs=[]
            for x in range(45,249):
                ys=[y for y in range(8,211)
                    if all(pixels[x,y][c]>pixels[x,y][m]+18 for m in range(3) if m!=c)]
                if any(len(r)>=5 for r in contiguous(ys)):
                    xs.append(x)
            out[name]=[mean(r) for r in contiguous(xs)]
    return out

p=argparse.ArgumentParser()
p.add_argument("--publisher-figure",required=True,help="local publisher GIF, or - for stdin")
args=p.parse_args()
xs=extract(args.publisher_figure)
assert [len(row) for row in xs.values()] == [5,7,8]
x=[a for trace in xs.values() for a in trace]
def residuals(n,l,r):
    w=(r-l)/n
    z=[abs(v-l-round((v-l)/w)*w) for v in x]
    return sqrt(mean(v*v for v in z)),max(z)
series={n:residuals(n,50,255) for n in range(1,58)}
wins=[{},{}]
for da in range(-10,11):
    for db in range(-10,11):
        a,b=50+da*.05,255+db*.05
        t={n:residuals(n,a,b) for n in series}
        for j in (0,1):
            z=min(t,key=lambda n:(t[n][j],t[n][1-j],n))
            wins[j][z]=wins[j].get(z,0)+1
assert wins==[{54:390,57:51},{54:441}],wins
print(json.dumps({
 "figure_sha256":SHA,
 "image_rgb_sha256":"3674557cbc46b03c6d0f2fa8ea7b0c1441e3596127b263acf4b198c57916a0b0",
 "image_size":[393,260],
 "x_reference_ticks_px":[50,91,132,173,214,255],
 "features_per_trace":{name:len(v) for name,v in xs.items()},
 "all_features_n":len(x),
 "fixed_axis_rmse_and_max_px":{n:[round(v,8) for v in series[n]] for n in (54,57)},
 "fixed_axis_best_rmse_and_max": [min(series,key=lambda n:series[n][i]) for i in (0,1)],
 "denominators_enumerated":[1,57],
 "axis_endpoints_uncertainty_px":.5,
 "axis_grid_increment_px":.05,
 "axis_variants":441,
 "best_rmse_by_denominator_count":wins[0],
 "best_max_by_denominator_count":wins[1]},indent=2,sort_keys=True))
