"""Audit OPE FFVM-UKAN published mask denominator and reporting bounds."""
import argparse, hashlib, io, json, re, subprocess, xml.etree.ElementTree as ET, zipfile
from pathlib import Path,PurePosixPath
import numpy as np
from scipy.optimize import linprog
from PIL import Image,ImageDraw

def text_pdf(p):
    return subprocess.check_output(["pdftotext","-layout",str(p),"-"]).decode()
def find_tables(t):
    marks=[t.index("Tab. 1    Ablation"),t.index("Tab. 2   Comparison"),t.index("Tab. 3   Comparison")]
    limited=[t[marks[0]:marks[0]+4000],t[marks[1]:marks[1]+4300],t[marks[2]:marks[2]+3500]]
    expected=[
      ["VM-UNet","FFVM-UNet","VM-UKAN","FFVM-UKAN"],
      ["UNet","UNet++","Swin-UNet","VM-UNet","FFVM-UKAN"],
      ["UNet","UNet++","Swin-UNet","VM-UNet","FFVM-UKAN"]]
    rows=[]
    for j in range(3):
        x=[]
        for l in limited[j].splitlines():
            vals=[float("0."+a+b) for a,b in re.findall(r"0\.\s*([0-9]{3})\s*([0-9])",l)]
            if len(vals)==(11 if j==2 else 10):
                x.append(vals)
                if len(x)==len(expected[j]):break
        assert len(x)==len(expected[j]), (j,limited[j][:1800],x)
        rows.append(dict(zip(expected[j],x)))
    assert rows[1]["FFVM-UKAN"][5:]==[.6909,.8172,.9250,.9442,.8473]
    assert rows[2]["VM-UNet"][6]==.6991
    return rows

# Ratios x/y with numerator and denominator each linear in (TP,TN,FP,FN).
ratios=np.array([
    [[1,0,0,0],[1,0,1,1]],[[2,0,0,0],[2,0,1,1]],[[1,1,0,0],[1,1,1,1]],
    [[0,1,0,0],[0,1,1,0]],[[1,0,0,0],[1,0,0,1]],
],dtype=float)
def region(row,p_check=None):
    c=np.array([1.,0.,0.,1.])
    eps=.00005
    a=[]
    for (num,den),v in zip(ratios,row):
        a.extend([num-(v+eps)*den,(v-eps)*den-num])
    A=np.array(a); B=np.zeros(len(A)); eq=[[1,1,1,1]]; beq=[1]
    if p_check is not None:
        eq.append(c);beq.append(p_check)
    def solve(c0):
        return linprog(c0,A_ub=A,b_ub=B,A_eq=eq,b_eq=beq,bounds=[(0,1)]*4,method="highs")
    mins=solve(c)
    if not mins.success:return None
    return [round(float(mins.fun),10),round(float(-solve(-c).fun),10)]

def mask_arrays(data):
    im=Image.new("1",(1000,1000)); canvas=ImageDraw.Draw(im)
    k=0
    for e in ET.fromstring(data).findall(".//Region"):
        if e.get("NegativeROA","0")!="0": continue
        pts=[(float(n.attrib["X"]),float(n.attrib["Y"])) for n in e.findall("Vertices/Vertex")]
        if len(pts)>=2:canvas.polygon(pts,fill=True);k+=1
    return np.asarray(im,dtype=bool),k

def controls(p):
    out=[]
    with zipfile.ZipFile(p/"native-test.zip") as z,zipfile.ZipFile(p/"embed.zip") as b:
        mm={PurePosixPath(m).stem:m for m in b.namelist()
            if "/test/masks/" in m and PurePosixPath(m).name.startswith("TCGA-") and m.endswith(".tif")}
        xx={PurePosixPath(m).stem:m for m in z.namelist()
            if "__MACOSX" not in m and PurePosixPath(m).name.startswith("TCGA-") and m.endswith(".xml")}
        assert set(xx)==set(mm) and len(mm)==14
        for k in xx:
            a,count=mask_arrays(z.read(xx[k]))
            e=np.asarray(Image.open(io.BytesIO(b.read(mm[k]))))
            iid=np.unique(e)
            assert iid.size-1==count
            q=e!=0
            out.append([int(np.count_nonzero(t)) for t in (a,q,a^q,a&~q,q&~a)]
                      +[sum(int(np.count_nonzero(t[y:y+512,x:x+512])) for x in (0,488) for y in (0,488))
                        for t in (a,q)])
    v=list(map(sum,zip(*out)))
    whole=14*1000**2;patch=14*4*512**2
    return {"raw_polygon_full_frame_foreground":v[0]/whole,
            "embedseg_release_label_full_frame_foreground":v[1]/whole,
            "native_embed_test_xor_pixels":v[2],"native_only_full_frame_pixels":v[3],
            "embed_only_full_frame_pixels":v[4],
            "raw_polygon_corner_crop_positive_fraction":v[5]/patch,
            "embedseg_release_corner_crop_positive_fraction":v[6]/patch,
            "same_test_frame_count":len(out),"test_corner_crop_pixel_count":patch}

def main(path):
    t=find_tables(text_pdf(path/"ope.pdf"))
    q=controls(path)
    p1=q["raw_polygon_corner_crop_positive_fraction"]; p2=q["embedseg_release_corner_crop_positive_fraction"]
    a={}
    for i,table in enumerate(t,1):
        a[str(i)]={}
        for k,r in table.items():
            s=r[6:] if i==3 else r[5:]
            a[str(i)][k]={"printed":r,"first_block_possible_prevalence":region(r[:5]),
                         "second_block_possible_prevalence":region(s)}
            if i!=3:
                a[str(i)][k]["second_block_compatible_with_raw_raster"]=region(s,p1) is not None
                a[str(i)][k]["second_block_compatible_with_embedseg"]=region(s,p2) is not None
                a[str(i)][k]["second_block_formula_dice_from_iou"]=2*s[0]/(1+s[0])
    fs=a["2"]["FFVM-UKAN"]
    assert fs["second_block_compatible_with_embedseg"] and not fs["second_block_compatible_with_raw_raster"],fs
    return {"ope_pdf_sha256":hashlib.sha256((path/"ope.pdf").read_bytes()).hexdigest(),
            "label_raster_controls":q,"shared_global_confusion_matrix_rounding_tests":a}

if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--source-dir",type=Path,required=True);x=a.parse_args()
    print(json.dumps(main(x.source_dir),indent=2,sort_keys=True))
