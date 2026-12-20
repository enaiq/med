#!/usr/bin/env python3
"""Published aggregate audit. Read supplied local documents; never output images."""
import argparse
import hashlib
import json
import math
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from itertools import product
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from PIL import Image
from scipy.stats import t

D = dict(
    fu=("dfd67a94dce27856b553f1852030de12ac229e2f1dc7d282abf0c71da7c5c3aa", "fu.pdf"),
    hans=("85704f47fc0307f93d9e2fd2221ad59ced8fc2df7fad52edc8580f928d0f726d", "hans.pdf"),
    jmir=("64fca179bacafb363136ac1e4c8d08336b0138aeabefb812d359ff1b12510c9f", "jmir-ep.pdf"),
    methods=("e9822d897002f6a6ff9cc2ffb7e6f1c84d726a574d6fd56e1b9eedebe64c456e", "jmir-metrics.pdf"),
    brats=("077197931a4aebd1b093281db9924369aa870f84ba55e313f268c61ebac5ec8e", "source.pdf"),
)
# Physical PDF page, first/second-decimal coordinates by column, fixed table row ordinates.
BOUNDS = {
    "fu": (
        (7, [293.7, 347.8, 401.9, 456.1], [257.7,271.5,284.8,298.6,311.8,325.6,338.9,352.7]),
        (7, [212.3,275.5,338.7,401.8], [512.9,526.5,540.3,553.9]),
        (8, [244.0,307.1,370.3,433.5], [188.3,200.4,212.4,224.4,236.4,248.5,260.5,273.1]),
    ),
    "hans": (
        (8, [295.5,362.9,432.6,499.0], [134.8,153.15,171.5,190.05,208.4,226.95,245.3,263.75]),
        (8, [206.4,297.4,389.5,481.2], [446.9,464.5,481.45,499.25]),
        (9, [212.3,302.6,393.0,483.4], [227.5,245.8,264.2,282.7,301.2,319.6,338.0,356.6]),
    ),
}
NAMES = [
    ["ReLU", "Tanh", "Swish", "Mish", "Mish+SE", "Mish+CBAM", "Mish+ECA", "Mish+CA"],
    ["M1", "M2", "M3", "M4"],
    ["UNet", "UNet++", "3DUNet", "Swin-UNet", "DD-UNet", "LRAE-UNet", "AI-UNet", "UNet++ (MCAM)"],
]
COLORS = [(255,0,0),(0,255,0),(0,0,255),(0,255,255),(255,0,255),(255,255,0),(255,128,0),(0,0,0)]
CURVES = ["UNet","UNet++","3DUNet","Swin-UNet","DD-UNet","LRAE-UNet","AI-UNet","Ours"]


def num(x):
    return round(float(x), 9)


def select_word(words, x, y, regex):
    choices = [s for wx, wy, s in words if abs(wx-x) <= 1.05 and abs(wy-y) <= .85 and re.fullmatch(regex, s)]
    if len(choices) != 1:
        raise ValueError((x, y, regex, choices))
    return choices[0]


def parse_tables(p, kind):
    output = []
    for page, xs, ys in BOUNDS[kind]:
        root = ET.fromstring(subprocess.check_output(["pdftotext","-f",str(page),"-l",str(page),"-bbox",str(p),"-"]))
        words = [(float(w.get("xMin")), float(w.get("yMin")), w.text or "") for w in root.iter() if w.tag.endswith("}word")]
        if kind == "fu":
            arr = [[select_word(words, x, y, r"\d{2}\.")+select_word(words, x+13.4, y, r"\d{2}") for x in xs] for y in ys]
        else:
            arr = [[select_word(words, x, y, r"\d{2}\.\d{2}") for x in xs] for y in ys]
        output.append(arr)
    return output


def extracted(p, first, last, expected_sizes, temp):
    prefix = temp / (p.stem + "-")
    subprocess.run(["pdfimages","-f",str(first),"-l",str(last),"-png",str(p),str(prefix)],check=True)
    matched = []
    for a,b in expected_sizes:
        entries = []
        for q in sorted(temp.glob(prefix.name+"*.png")):
            with Image.open(q) as im:
                if im.size == (a,b):
                    entries.append(np.asarray(im.convert("RGB")))
        if len(entries) != 1:
            raise ValueError((p.name, a, b, len(entries)))
        matched.append(entries[0])
    return matched


def bands(pic):
    h,w = pic.shape[:2]
    dark = pic.max(2) < 90
    def runs(v, threshold):
        ix = np.flatnonzero(v > threshold)
        return [(int(i[0]),int(i[-1])+1) for i in np.split(ix,np.where(np.diff(ix)>1)[0]+1) if len(i)>10]
    yy,xx = runs(dark.sum(1),w*.42), runs(dark.sum(0),h*.35)
    assert len(yy)==3 and len(xx)==10
    out = [[np.asarray(Image.fromarray(pic[y0:y1,x0:x1]).resize((128,128),Image.Resampling.BILINEAR),dtype=np.float64)
            for x0,x1 in xx] for y0,y1 in yy]
    return yy,xx,out


def pair(a, b):
    z=a[6:-6,6:-6,:].ravel()
    contenders = []
    for dx,dy in product(range(-2,3),repeat=2):
        w=b[6+dy:122+dy,6+dx:122+dx,:].ravel()
        contenders.append((float(np.corrcoef(z,w)[0,1]),dx,dy,float(np.abs(z-w).mean())))
    return max(contenders)


def grid_metrics(f, h):
    fy,fx,fa=bands(f); hy,hx,ha=bands(h)
    same = [[pair(fa[r][c],ha[r][c]) for c in range(10)] for r in range(3)]
    ctrl = [pair(fa[r][c],ha[s][c]) for r,c,s in product(range(3),range(10),range(3)) if r!=s]
    g=[v for row in same for v in row]
    def range_r(m):
        return [num(min(v[0] for v in m)),num(max(v[0] for v in m))]
    return dict(
        matched_cells=len(g), correlations=range_r(g), raw_MRI_correlations=range_r([p[0] for p in same]),
        GT_correlations=range_r([p[1] for p in same]),
        model_predictions_correlations=range_r([v for p in same for v in p[2:]]),
        matched_rgb_MAE=[num(min(v[3] for v in g)),num(max(v[3] for v in g))],
        controls=len(ctrl), same_column_wrong_row_range=range_r(ctrl),
        fu_native_rows=fy, fu_native_cols=fx, hans_native_rows=hy, hans_native_cols=hx,
        position_matrix_r=[[num(v[0]) for v in row] for row in same])


def trace(a,x0,x1,y0,ys):
    out=[]
    for e in range(201):
        x=round(x0+e*(x1-x0)/200)
        lo,hi=round(y0-.36*ys),round(y0-.025*ys)
        cols=np.arange(x-1,x+2).clip(0,a.shape[1]-1)
        patch=a[lo:hi+1,cols].astype(np.int32)
        yy=[]
        for i,col in enumerate(COLORS):
            m=((patch-col)**2).sum(2) < 120**2
            if i==0: m &= (patch[:,:,0]>patch[:,:,1]+90)
            if i==6: m &= (patch[:,:,1]>35)&(patch[:,:,1]<203)&(patch[:,:,0]>175)
            y,_=np.where(m)
            yy.append(.1+(y0-lo-np.median(y))/ys if len(y) else np.nan)
        out.append(yy)
    return np.array(out)


def curves(f,h):
    u=trace(f,111,911,654,991)
    v=trace(h,199,1699,1222,1863)
    stats={}
    for i,n in enumerate(CURVES):
        x=u[40:181,i]; y=v[40:181,i]; k=np.isfinite(x)&np.isfinite(y)
        control=[]
        for shift in (-15,-10,-5,5,10,15):
            sv=v[40+shift:181+shift,i]
            ks=np.isfinite(x)&np.isfinite(sv)
            control.append(float(np.median(np.abs(x[ks]-sv[ks]))))
        stats[n]=dict(supported_epochs=int(k.sum()),pearson_r=num(np.corrcoef(x[k],y[k])[0,1]),
                      median_absolute_difference=num(np.median(np.abs(x[k]-y[k]))),
                      shifted_min_median_difference=num(min(control)), shifted_max_median_difference=num(max(control)))
    return stats


def symmetric_n(value, sd, lo, hi, crit):
    q=.0005
    # For h=crit*s/sqrt(n), mean survives intersection of rounded printed means and two implied intervals.
    hmin=max(0, value-q-(lo+q), hi-q-(value+q), (hi-q-(lo+q))/2)
    hmax=min(value+q-(lo-q), hi+q-(value-q), (hi+q-(lo-q))/2)
    return [n for n in range(2,607) if hmin<=hmax+1e-12
            and max(hmin,crit[n]*(sd-q)/math.sqrt(n)) <= min(hmax,crit[n]*(sd+q)/math.sqrt(n))+1e-12]


def jmir_ci(inputs):
    out={}
    for kind,crit in [("Student_t",{n:float(t.ppf(.975,n-1)) for n in range(2,607)}),
                      ("Normal_1.96",dict.fromkeys(range(2,607),1.96))]:
        result={}
        for model, row in inputs["jmir_ci"].items():
            result[model]={key:symmetric_n(*v,crit) for key,v in zip(["Dice","Jaccard","HD95","TPR"],row)}
        out[kind]=result
    b=inputs["jmir_ci"]["1B"][0]
    upper_p=(b[0]-.0005)*(1-(b[0]-.0005))
    return dict(compatible_n=out,
                B_sample_SD_upper_if_n124=num(math.sqrt(124/123*upper_p)),
                B_sample_SD_unconditional_bound_n_ge2=num(math.sqrt(.5)),
                B_printed_SD_lower=num(b[1]-.0005),
                A_printed_CI_low_minus_Dice=num(inputs["jmir_ci"]["1A"][0][2]-inputs["jmir_ci"]["1A"][0][0]),
                C_model2_Jaccard_raw_endpoint_order=inputs["jmir_ci"]["2C"][1][2:],
                baseline_gaps={c: {"sex":n-(f+m),"grade":n-(g+l)} for c,(n,f,m,g,l) in inputs["jmir_table1"].items()})


def main():
    ap=argparse.ArgumentParser();ap.add_argument("--cache",type=Path,required=True);ap.add_argument("--check-kaggle",action="store_true");args=ap.parse_args()
    src={}
    for k,(want,fn) in D.items():
        p=args.cache.resolve()/fn
        got=hashlib.sha256(p.read_bytes()).hexdigest()
        if got!=want:
            raise ValueError((fn,got,want))
        src[k]=p
    ins=json.loads(Path(__file__).with_name("source-values.json").read_text())
    if args.check_kaggle:
        with ZipFile(args.cache/"nick.zip") as zip_archive:
            counts=Counter(tuple(x.filename.split("/")[:2]) for x in zip_archive.infolist()
                           if x.filename.lower().endswith((".jpg",".jpeg",".png")))
        assert sum(counts.values())==7023
        for partition in ("training","testing"):
            categories=["glioma","meningioma","pituitary","notumor"]
            assert [counts[partition.title(),g] for g in categories]==ins["masoud_counts"][partition]
    fu,hans=(parse_tables(src[k],k) for k in ("fu","hans"))
    assert fu==hans
    from decimal import Decimal as Dec
    greater=[]
    for i,table in enumerate(fu):
        greater.append({name:str(Dec(row[0])-Dec(row[1])) for name,row in zip(NAMES[i],table) if Dec(row[0])-Dec(row[1])>Dec(".01")})
    srcF=ins["figshare_counts"]; srcM=ins["masoud_counts"]; pub=ins["two_paper_counts"]
    src_brats=ins["brats_2023"]; z=ins["segR3D"]
    result=dict(
        source_pdf_sha256={k:v[0] for k,v in D.items()},
        matching_cells={str(i+1):len(a)*4 for i,a in enumerate(fu)},
        duplicated_tables={str(i+1):dict(zip(NAMES[i],a)) for i,a in enumerate(fu)},
        MPA_bound_violations_pp={str(i+1):g for i,g in enumerate(greater)},
        counts=dict(two_paper_tumor_only_training=sum(pub["training"][j] for j in (0,1,2)),
                    training_class_deltas_vs_Nickparvar=[a-b for a,b in zip(pub["training"],srcM["training"])],
                    testing_class_deltas_vs_Nickparvar=[a-b for a,b in zip(pub["testing"],srcM["testing"])],
                    men_plus_pit_min_excess_vs_parent=sum(max(0,pub["training"][i]-srcF[i]) for i in (1,2))),
        four_center=jmir_ci(ins),
        brats=dict(official_group_sum=sum(src_brats["exam_splits"]),
                   official_exams_minus_people=src_brats["exam_total"]-src_brats["patients"],
                   SegR3D_printed_source_excess=z["printed_full"]-src_brats["exam_total"],
                   SegR3D_repartition_counts=z["fold_counts"],
                   SegR3D_fold_counts_sum=sum(z["fold_counts"]),
                   official_UCSF_reported_cases=src_brats["ucsf_total"],
                   official_UCSF_split_case_sum=sum(src_brats["ucsf_splits"])))
    with tempfile.TemporaryDirectory() as x:
        f1,f2=extracted(src["fu"],8,9,[(945,760),(1654,510)],Path(x))
        h1,h2=extracted(src["hans"],9,10,[(1753,1400),(2504,752)],Path(x))
        result["fig7"]=grid_metrics(f2,h2)
        result["fig6"]=curves(f1,h1)
    print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
