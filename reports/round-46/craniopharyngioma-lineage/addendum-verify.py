#!/usr/bin/env python3
"""Source anchors and aggregate bounds for downstream uses of the two CEL archives."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import hashlib
import subprocess
import json
import re

import numpy as np
from PIL import Image
from scipy.signal import find_peaks

BASE=Path(__file__).resolve().parent

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--cache",type=Path,default=Path("cache"))
    p.add_argument("--out",type=Path,default=Path("addendum-results.json"))
    p.add_argument("--main-results",type=Path,default=BASE/"results.json")
    p.add_argument("--offline",action="store_true")
    a=p.parse_args()
    a.cache.mkdir(parents=True,exist_ok=True)
    specs=json.loads((BASE/"addendum-sources.json").read_text())["files"]
    contents={}
    for n,e in specs.items():
        f=a.cache/n
        if not f.exists():
            if a.offline:
                raise FileNotFoundError(f)
            temp=f.with_suffix(f.suffix+".part")
            subprocess.run(["curl","-fLsS","--max-time","70","--retry","2",e["url"],"-o",str(temp)],check=True)
            temp.replace(f)
        assert sha(f)==e["sha256"],n
        if n.endswith(".pdf"):
            text=subprocess.check_output(["pdftotext","-layout",str(f),"-"],text=True)
            contents[n]=[re.sub(r"\s+"," ",t.casefold()) for t in text.split("\f")]
        else:
            contents[n]=[t for t in f.read_text().splitlines() if t.startswith("!Series_title")]
    def pages(n,frag):
        loc=[i for i,t in enumerate(contents[n],1) if frag.casefold() in t]
        assert loc,(n,frag)
        return loc
    map_pages={
        "Yuan_15_ACP_source":pages("yuan.pdf","contains 15 ACP tumor"),
        "Yuan_24_ACP_source":pages("yuan.pdf","includes 24 ACP tumor samples"),
        "Yuan_39_patient_wording":pages("yuan.pdf","arrays of 39 patients with ACP"),
        "Yuan_Fig8_validation_ROC":pages("yuan.pdf","validation sets (AUC = 0.929)"),
        "Lin_2_markers":pages("lin.pdf","S100A2 and SDC1 genes were analyzed by ROC"),
        "Lin_Fig6_GSE94349":pages("lin.pdf","fitting S100A2 (F) and SDC1 (G) in GSE94349"),
        "Feng_33_normal_24_ACP":pages("feng.pdf","24 ACP and 33 normal"),
        "An_39_pediatric_wording":pages("an.pdf","from 39 pediatric ACP patients"),
        "Han_Fig5_GSE68015":pages("plos.pdf","model genes from the GSE68015 dataset"),
    }
    assert sha(a.main_results)=="328109a5c297e1d34a43d5b8e8904a7c8b61061860db2f0d9086b0490b6f83a5"
    main=json.loads(a.main_results.read_text())["archived_CEL"]
    b=main["GSE94349_selected_groups"]; z=main["GSE68015_selected_groups"]
    overlap=main["equal_uncompressed_CEL_by_group"]
    assert z["normal"]==overlap["normal"] and z["ACP"]==overlap["ACP"]
    title=contents["GSE60815.soft"][0].split(" = ",1)[1]
    assert "Vibrio parahaemolyticus" in title
    with TemporaryDirectory() as d:
        stem=Path(d)/"F8"
        subprocess.run(["pdfimages","-f","7","-l","7","-j",str(a.cache/"yuan.pdf"),str(stem)],check=True)
        source=Path(str(stem)+"-000.jpg")
        im=Image.open(source).convert("RGB")
        rgb=np.array(im,dtype=np.int16)
        def count_edges(x0,x1,h):
            gradient=np.mean(np.abs(np.diff(rgb[407:700,x0:x1,:],axis=1)),axis=(0,2))
            peaks=find_peaks(gradient,height=h,distance=17)[0]+x0
            return len(peaks)-1, [int(peaks[0]),int(peaks[-1])]
        count_old,x_old=count_edges(10,740,25)
        count_new,x_new=count_edges(849,1778,15)
        yuan_fig={"E_training_columns":count_old,"F_validation_columns":count_new,
                  "E_x_outer_edges":x_old,"F_x_outer_edges":x_new,
                  "native_jpeg_sha256":sha(source),"native_wh":list(im.size)}
    assert [count_old,count_new]==[15,24]

    with TemporaryDirectory() as d:
        stem=Path(d)/"LinF2"
        subprocess.run(["pdfimages","-f","4","-l","4","-j",str(a.cache/"lin.pdf"),str(stem)],check=True)
        f=Path(str(stem)+"-000.jpg")
        im=Image.open(f).convert("RGB")
        rgb=np.array(im,dtype=np.int16)
        lin_fig={"native_jpeg_sha256":sha(f),"native_wh":list(im.size)}
        for letter,x0,x1 in (("A",96,789),("B",1141,1836)):
            color=rgb[7,x0:x1,:]
            green=np.flatnonzero(color[:,1]-color[:,0]>50)+x0
            red=np.flatnonzero(color[:,0]-color[:,1]>50)+x0
            slope=np.mean(np.abs(np.diff(rgb[35:910,x0:x1,:],axis=1)),axis=(0,2))
            peaks=find_peaks(slope,height=6,distance=15)[0]+x0
            pitch=float(np.median(np.diff(peaks)))
            def span(ids):
                return [int(ids[0]),int(ids[-1])]
            def width(q):
                return q[-1]-q[0]+1
            n=[round(width(green)/pitch),round(width(red)/pitch)]
            lin_fig[letter]={"Normal_ACP_columns":n,"normal_span_x":span(green),
                             "ACP_span_x":span(red),"modal_grid_approx_px":pitch}
    assert lin_fig["A"]["Normal_ACP_columns"]==[16,15] and lin_fig["B"]["Normal_ACP_columns"]==[17,9]
    bounds={"Yuan_39_reported_array_occurrences":15+24,
            "Yuan_shared_CEL":overlap["ACP"],
            "Yuan_union_unique_raw_ACP_upper_bound":15+24-overlap["ACP"],
            "Yuan_shared_fraction_of_reported_validation":overlap["ACP"]/24,
            "Lin_normal_subset_minimum_shared":17+overlap["normal"]-b["normal"],
            "Feng_33_reported_normal_array_occurrences":17+16,
            "Feng_unique_normal_CEL_upper_bound_from_named_archives":b["normal"],
            "Feng_minimum_normal_CEL_overlap":17+overlap["normal"]-b["normal"]}
    a.out.write_text(json.dumps({"Yuan_Fig8":yuan_fig,"Lin_Fig2":lin_fig,"bounds":bounds,"reference_pages":map_pages,
                                   "GSE60815_official_title":title},ensure_ascii=False,sort_keys=True,indent=2)+"\n")
if __name__=="__main__":
    main()
