#!/usr/bin/env python3
"""Check corresponding tables and figure registrations in the three journals."""
import argparse, hashlib, itertools, json, re, subprocess, tempfile
from pathlib import Path
from urllib.request import urlopen
from PIL import Image
import numpy as np

SOURCES={
 "shi_image":"https://cdn.ncbi.nlm.nih.gov/pmc/blobs/f161/9927722/3bb3dd95f9b0/swyxgcxzz-39-5-919-5.jpg",
 "bian":"https://journal.uthm.edu.my/index.php/jscdm/article/download/18105/7349/101374",
 "nasir":"https://journal.unpacti.ac.id/index.php/JSCE/article/download/2697/1413",
}
COUNTS=[[282,290,71,71,21,21],[88,107,23,26,8,9],[162,348,42,85,14,24],[532,745,136,182,43,54]]
METRICS=[["93.38","0.933","76.74","0.843"],["91.18","0.889","88.37","0.901"],["92.65","0.902","88.37","0.859"],["94.12","0.938","90.70","0.949"]]
QUALITY=[["0.902","0.880","0.963"],["20.024","22.821","32.622"]]
# Image panel boxes on a reference rendering with height 300; values are nearest pixel edges.
REGION=[
 [(0,79,134,214)]+[(x,y,x+133,y+132) for y in (1,141) for x in (151,300,449,598)],
 [(2,70,130,202)]+[(x,y,x+129,y+128) for y in (3,139) for x in (137,273,409,548)],
 [(109,61,220,176)]+[(x,y,x+111,y+112) for y in (3,122) for x in (225,345,464,583)],
]
# Figure index, morphological crops; normalizing color or rendering does not imply original bytes match.
REFERENCE_SIZE=[(736,300),(680,300),(760,280)]

def curves(im,boxes,ref):
    wref,href=ref
    w,h=im.size
    a=im.convert("L")
    out=[]
    for x,y,X,Y in boxes:
        x,X=x/wref,X/wref;y,Y=y/href,Y/href
        dx,dy=(X-x)*.11,(Y-y)*.11
        b=a.crop((round(w*(x+dx)),round(h*(y+dy)),round(w*(X-dx)),round(h*(Y-dy))))
        out.append(np.asarray(b.resize((64,64),Image.Resampling.BILINEAR),float).ravel())
    return out

def main():
    p=argparse.ArgumentParser()
    for k in SOURCES:p.add_argument("--"+k.replace("_","-"),type=Path)
    args=p.parse_args()
    with tempfile.TemporaryDirectory(prefix="med-r70-three-") as tmp:
        td=Path(tmp)
        files={}
        for k,u in SOURCES.items():
            f=getattr(args,k) or (td/k)
            if not getattr(args,k):
                with urlopen(u,timeout=35) as x:f.write_bytes(x.read())
            files[k]=f
        text={k:subprocess.check_output(["pdftotext","-layout",str(files[k]),"-"],text=True) for k in ("bian","nasir")}
        for k,t in text.items():
            nlines=[" ".join(l.split()) for l in t.splitlines()]
            match=[list(map(int,re.findall(r"\d+",l))) for l in nlines if re.fullmatch(r"(?:Benign|Atypical|Malignant|Total)(?: \d+){6}",l)]
            assert match==COUNTS,(k,match)
            m=re.findall(r"(\d+\.\d+)%\s+(\d+\.\d+)\s+(\d+\.\d+)%\s+(\d+\.\d+)",t)
            assert [list(g) for g in m]==METRICS,(k,m)
            qu=[list(re.findall(r"\d+[.,]\d+",l.replace(",","."))) for l in nlines if re.fullmatch(r"(?:SSIM|PSNR \(dB\))(?: \d+[.,]\d+){3}",l)]
            assert qu==QUALITY,(k,qu)
            assert all(str(z) in t for z in (218,119,374,457,142,382)) and "Baoshan Branch" in t
        assert "data collection: Qian Bian" in " ".join(text["bian"].split())
        assert "10.7507/1001-5515.202203080" not in text["bian"] and "Tianlei" not in text["bian"]
        assert "10.30880/jscdm.2025.06.01.006" in text["nasir"]
        for k,page in (("bian",7),("nasir",8)):
            subprocess.run(["pdfimages","-f",str(page),"-l",str(page),"-j",str(files[k]),str(td/k)],check=True)
        paths=[files["shi_image"],td/"bian-001.jpg",td/"nasir-000.jpg"]
        imgs=[Image.open(f) for f in paths]
        # Nasir preview retained original proportions without a page margin.
        g=[curves(im,b,w) for im,b,w in zip(imgs,REGION,REFERENCE_SIZE)]
        correlations=[]
        for i,j in itertools.combinations(range(3),2):
            c=np.corrcoef(np.array(g[i]+g[j]))[:9,9:]
            correlations.append({"figures":[i,j],"corresponding_r":[round(float(c[k,k]),5) for k in range(9)]})
        print(json.dumps({"sources":{k:{"url":u,"sha256":hashlib.sha256(files[k].read_bytes()).hexdigest()} for k,u in SOURCES.items()},
        "shi_article":"https://pmc.ncbi.nlm.nih.gov/articles/PMC9927722/","patient_and_slide_counts":COUNTS,
        "diagnostic_metrics":METRICS,"image_quality":QUALITY,"figure_dimensions":[list(im.size) for im in imgs],
        "exploratory_fixed_crop_luminance_correlations":correlations},indent=2))

if __name__=="__main__":main()

