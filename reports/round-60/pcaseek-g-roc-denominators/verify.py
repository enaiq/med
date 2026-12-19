#!/usr/bin/env python3
"""Conservative empirical denominator reconstruction from the PCaseek-G ROC raster."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import file_digest,sha256
from io import BytesIO
import json
from pathlib import Path
import re
from urllib.request import urlopen

import fitz
import numpy as np
from openpyxl import load_workbook
from PIL import Image

HERE=Path(__file__).resolve().parent
BASE="https://pmc-oa-opendata.s3.amazonaws.com/PMC11369186.1/"


def load(cfg,cache,offline):
    cache.mkdir(parents=True,exist_ok=True)
    out={}
    for k,s in cfg["sources"].items():
        p=cache/s["file"]
        if not p.exists():
            if offline:raise FileNotFoundError(p)
            tmp=p.with_suffix(p.suffix+".part")
            with urlopen(BASE+s["file"],timeout=70) as src,tmp.open("wb") as dst:
                while chunk:=src.read(1024*1024):dst.write(chunk)
            tmp.replace(p)
        with p.open("rb") as f:
            assert file_digest(f,"sha256").hexdigest()==s["sha256"]
        out[k]=p
    return out


def grade(r):
    m=re.fullmatch(r"\s*(\d)\s*\+\s*(\d)\s*",str(r[7]))
    if m is None:return "grade_missing"
    a,b=map(int,m.groups())
    return "high_grade" if a+b>7 or (a+b==7 and a>=4) else "low_grade"


def counts(p):
    t=load_workbook(p,read_only=True,data_only=True)
    data=list(t["PCa Individual Urine"].values)
    t.close()
    assert data[1][7]=="GS"
    cnt=Counter((r[2],grade(r)) for r in data[2:] if r[1]=="PCa")
    return {c:{k:cnt[c,k] for k in ["high_grade","low_grade","grade_missing"]} for c in ("train","validation","independent")}


def source_raster(p,cfg):
    d=fitz.open(p)
    assert cfg["main_xref"] in [x[0] for x in d[1].get_images(full=True)]
    image=d.extract_image(cfg["main_xref"])["image"]
    assert sha256(image).hexdigest()==cfg["main_xref_sha256"]
    return np.asarray(Image.open(BytesIO(image)).convert("RGB").crop(tuple(cfg["plot_crop_xyxy"]))).astype(np.int16)


def span(arr,z):
    ii=np.flatnonzero(arr)+z
    if not len(ii):raise ValueError("Empty pixel interval")
    return int(min(ii)),int(max(ii))


def intervals(arr):
    r,g,b=np.moveaxis(arr,-1,0)
    blue=(b>140)&(g>=65)&(g<=180)&(g-r>30)&(b-g>16)
    black=(r<55)&(g<55)&(b<55)
    T=[(198,212),(227,240),(255,299),(314,380),(414,480)]
    V=[(112,285),(63,92),(34,50),(22,26),(13,17)]
    yr=[span(blue[0:322,a:b].sum(axis=1)>=.65*(b-a),0) for a,b in T]
    xr=[span(blue[a:b,179:510].sum(axis=0)>=.6*(b-a),179) for a,b in V]
    y0_lo,y0_hi=span(black[312:327,168:175].sum(axis=1)>=4,312)
    y0_hi=max(y0_hi,span(blue[303:325,187:193].sum(axis=1)>=1,303)[1])
    x0=xr[0]
    x1=span(black[336:341,500:513].sum(axis=0)>=3,500)
    return {"TPR_horizontal_blue_line_y_ranges":yr,"FPR_vertical_blue_line_x_ranges":xr,
            "axis_0_y":(y0_lo,y0_hi),"axis_1_y":yr[-1],"axis_0_x":x0,"axis_1_x":x1}


def possible(tr, fr, max_t, max_f, inflate=0):
    lo0,hi0=tr["axis_0_y"]; lo1,hi1=tr["axis_1_y"]
    a0,b0=tr["axis_0_x"]; a1,b1=tr["axis_1_x"]
    # Independent enlargement of the calibrated interval for each center gives conservative feasibility.
    lo0-=inflate; hi0+=inflate;lo1-=inflate;hi1+=inflate
    a0-=inflate; b0+=inflate;a1-=inflate;b1+=inflate
    yr=[(Fraction(lo0-ymax-inflate,lo0-lo1),Fraction(hi0-ymin+inflate,hi0-hi1))
        for ymin,ymax in tr["TPR_horizontal_blue_line_y_ranges"][:-1]]
    xr=[(Fraction(xmin-b0-inflate,b1-b0),Fraction(xmax-a0+inflate,a1-a0))
        for xmin,xmax in fr["FPR_vertical_blue_line_x_ranges"][1:]]
    def g(q,max_n):
        result={}
        for n in range(1,max_n+1):
            matches=[[k for k in range(n+1) if lo<=Fraction(k,n)<=hi] for lo,hi in q]
            if all(matches):result[n]=matches
        return result
    return {"possible_high_grade":g(yr,max_t),"possible_low_grade":g(xr,max_f),
            "TPR_coordinates_conservative_intervals":[list(map(float,i)) for i in yr],
            "FPR_coordinates_conservative_intervals":[list(map(float,i)) for i in xr]}


def all_percents(nl,nh, s, c, a):
    def rounds(i,n,k):return (2*k-1)*n<=200*i<(2*k+1)*n
    return [(tp,tn) for tp in range(nh+1) for tn in range(nl+1)
            if rounds(tp,nh,s) and rounds(tn,nl,c) and rounds(tp+tn,nh+nl,a)]


def main():
    cli=argparse.ArgumentParser()
    cli.add_argument("--cache",type=Path,default=HERE/"cache")
    cli.add_argument("--offline",action="store_true")
    a=cli.parse_args()
    cfg=json.loads((HERE/"sources.json").read_text())
    p=load(cfg,a.cache,a.offline)
    gr=counts(p["table_S2"])
    first=gr["validation"]
    assert list(first.values())==[35,11,1]
    t=intervals(source_raster(p["main_pdf"],cfg))
    max_t=first["high_grade"]+first["grade_missing"]; max_f=first["low_grade"]+first["grade_missing"]
    f=possible(t,t,max_t,max_f,inflate=0)
    f1=possible(t,t,max_t,max_f,inflate=1)
    f2=possible(t,t,max_t,max_f,inflate=2)
    assert f["possible_high_grade"]=={34:[[24],[29],[32],[33]]}
    assert f["possible_low_grade"]=={11:[[1],[2],[4],[7]]}
    auc=Fraction(24+29+2*32+3*33+4*34,34*11)
    assert round(float(auc),2)==.94
    c34=all_percents(11,34,82,91,84)
    c35=all_percents(11,35,82,91,84)
    cext=all_percents(7,24,71,86,74)
    assert c34==[(28,10)] and not c35 and cext==[(17,6)]
    joint={n:all_percents(11,n,82,91,84) for n in f1["possible_high_grade"] if all_percents(11,n,82,91,84)}
    assert joint=={33:[(27,10)],34:[(28,10)]}
    print(json.dumps({"source_full_validation_grade_counts":gr,"raster_bands_in_crop_pixels":t,
        "operating_point_reports_percent_sens_spec_acc":[82,91,84],
        "fit_within_detected_stroke_bands":f,"fit_with_extra_one_pixel_each_bound":f1,
        "fit_with_extra_two_pixels_each_bound":f2,"trapezoidal_roc_auc_if_34_high_11_low":float(auc),
        "independent_external_control_counts_tn_fp_tp_fn":[6,1,17,7],
        "joint_outer_pixel_interval_and_nearest_percent_one_extra_px_high_grade_candidates":joint,
        "nearest_percent_compatible_tp_tn":{"if_34_high_11_low":c34,"if_35_high_11_low":c35,"external_24_high_7_low":cext}},indent=2))

if __name__=="__main__":main()
