#!/usr/bin/env python3
"""Reproduce published BraTS source/caption, bounded-sampling and metric checks."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import re
import statistics
import subprocess
import urllib.request
from fractions import Fraction
from pathlib import Path

from lxml import html
from openpyxl import load_workbook

SOURCES = {
    "hou.pdf": "https://castjournals.cast.org.cn/joweb/bjyddxxb/CN/PDF/1251535840711754254",
    "mlg.pdf": "https://castjournals.cast.org.cn/joweb/ljjydxxb/CN/PDF/1333571043475697772",
    "scu.pdf": "https://ykxb.scu.edu.cn/cn/article/pdf/preview/10.12182/20240360208.pdf",
    "hou-cast.html": "https://castjournals.cast.org.cn/joweb/bjyddxxb/CN/1251535840711754254",
    "mlg-cast.html": "https://castjournals.cast.org.cn/joweb/ljjydxxb/CN/1333571043475697772",
    "brats21-17-mirror.csv": "https://raw.githubusercontent.com/icerain-alt/brats-unet/b73c7caa53b2eeb387c10da6cc3ba3c7775ad28f/BraTS21-17_Mapping.csv",
    "tcia-2021.xlsx": "https://wiki.cancerimagingarchive.net/download/attachments/133073473/BraTS2021_MappingToTCIA.xlsx?api=v2",
}

def hgram(N, M, n):
    denom = math.comb(N, n)
    p = [Fraction(math.comb(M, k)*math.comb(N-M, n-k), denom)
         for k in range(max(0, n-(N-M)), min(M, n)+1)]
    k0 = max(0, n-(N-M))
    def quant(q):
        v=Fraction(0)
        for k, a in enumerate(p, k0):
            v+=a
            if v>=q:
                return k
        raise AssertionError(q)
    return {"pool": N, "eligible_with_training_archive_key": M, "draw": n,
            "expected_overlap": float(Fraction(n*M,N)), "prob_zero": float(p[0]) if not k0 else 0.0,
            "central_equal_tail_95_overlap_count": [quant(Fraction(1,40)), quant(Fraction(39,40))]}

def mapping(cache):
    with (cache/"brats21-17-mirror.csv").open(newline="",encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    ys = list(range(2017,2022))
    def key(r,y):
        k=r[f"BraTS{y}"].strip()
        return None if k=="N/A" else k
    B={y:{key(r,y) for r in rows if key(r,y)} for y in ys}
    shared={f"{a} / {b}":sum(bool(key(r,a) and key(r,b)) for r in rows)
            for a,b in itertools.combinations(ys,2)}
    assert all(len(B[y])==sum(bool(key(r,y)) for r in rows) for y in ys)
    keep=[r for r in rows if key(r,2019) and not key(r,2018)]
    wb=load_workbook(cache/"tcia-2021.xlsx",read_only=True,data_only=True)
    t = wb["TCIA"].values
    hh = next(t)
    ix = hh.index("BraTS2021 ID")
    iy = hh.index("Segmentation (Task 1) Cohort")
    pairs=[(str(r[ix] or "").strip(),r[iy]) for r in t if r[iy] in {"Training","Validation"}]
    assert all(re.fullmatch(r"BraTS2021_\d+",x) for x,_ in pairs)
    T={a for a,b in pairs if b=="Training"}
    V={a for a,b in pairs if b=="Validation"}
    assert len(pairs)==len(T)+len(V) and T==B[2021]
    counts={"mapped_case_keys": {str(y):len(B[y]) for y in ys},
            "pairwise_matched_rows":shared,
            "crosswalk_rows":len(rows),
            "2019_new_vs_2018":len(keep),
            "2019_new_vs_2018_that_are_2020_train":sum(bool(key(r,2020)) for r in keep),
            "2019_new_vs_2018_that_are_2021_train":sum(bool(key(r,2021)) for r in keep),
            "2021_train_keys_confirmed_by_tcia":len(T),
            "2021_tcia_official_validation_keys":len(V),
            "2021_tcia_same_normalized_key_train_vs_validation":len(T&V),
            "2020_train_keys_without_2021_train_match":len(B[2020])-shared["2020 / 2021"]}
    assert counts["pairwise_matched_rows"]["2020 / 2021"]==365
    return counts

def lines(path,a,b,mode="-layout"):
    return subprocess.check_output(["pdftotext","-f",str(a),"-l",str(b),mode,str(path),"-"],text=True)

def tables(path):
    h=html.parse(path)
    seen={}
    for t in h.xpath("//table"):
        rr=[tuple(" ".join(n.text_content().split()) for n in tr.xpath("./th|./td"))
            for tr in t.xpath(".//tr")]
        seen.setdefault(tuple(rr),rr)
    return list(seen.values())

def minmax_after_deleting(n,mA,mB,k,step=.001):
    """Tight worst-case means for continuous observations in [0,1], with printed-mean intervals."""
    def retained(s):
        return (max(0.,n*(s-step/2)-k)/(n-k),
                min(n-k,n*(s+step/2))/(n-k))
    al,au=retained(mA); bl,bu=retained(mB)
    return [round(al-bu,12),round(au-bl,12)]

def hou(cache, maps):
    p=lines(cache/"hou.pdf",4,6,"-raw")
    s=re.sub(r"\s+","",p)
    for token in ("从BraTS2021数据集中随机抽取了50个病例作为独立验证集",
                  "不同算法在BraTS2020数据集上的Ddice",
                  "不同算法在BraTS2020数据集上的Dhd95",
                  "TC区域NestFormer表现最佳，为91.4%",
                  "h95（P，T）=maxp∈Pmint∈T"):
        assert token in s,token
    tt=tables(cache/"hou-cast.html")
    row2=next(t for t in tt if any(r[0]=="NestFormer" and len(r)==7 for r in t))
    row4=next(t for t in tt if any(r==("笔者方法","0.905","0.900","0.882","0.896") for r in t))
    row5=next(t for t in tt if any(r==("笔者方法","6.196","4.353","3.364","4.638") for r in t))
    n2=next(r for r in row2 if r[0]=="NestFormer")
    ours2=next(r for r in row2 if r[0]=="笔者方法")
    rr4={r[0]:[float(x) for x in r[1:]] for r in row4[2:]}
    rr5={r[0]:[float(x) for x in r[1:]] for r in row5[2:]}
    refnames = ("WT","TC","ET","Mean")
    delta={k:round(rr4["笔者方法"][i]-max(v[i] for key,v in rr4.items() if key!="笔者方法"),5)
           for i,k in enumerate(refnames)}
    labels = ("no_deletion","one","expected_count_rounded","upper_95_count")
    ks = (0,1,15,21)
    bounds={k:{n: minmax_after_deleting(50,rr4["笔者方法"][i],max(v[i] for ky,v in rr4.items() if ky!="笔者方法"),c)
               for i,n in enumerate(refnames)} for k,c in zip(labels,ks)}
    N=maps["2021_train_keys_confirmed_by_tcia"]
    M=maps["pairwise_matched_rows"]["2020 / 2021"]
    missed=maps["2020_train_keys_without_2021_train_match"]
    return {"2019_table2_nestformer_TC":float(n2[-3]),"2019_table2_nestformer_macro":float(n2[-1]),
            "2019_table2_hou_TC":float(ours2[-3]),"2019_text_nestformer_TC":0.914,
            "tables4_5_captions_year":2020,"sec2_2_and_2_4_external_year":2021,"sec2_2_and_2_4_external_n":50,
            "2019_new_test_grade_counts_previously_published":{"HGG":49,"LGG":1},
            "unrestricted_2021_labeled_draw_full_2020_training":hgram(N,M,50),
            "unrestricted_2021_labeled_draw_if_295_2020_training_cases_lower_crosswalk_count":hgram(N,295-missed,50),
            "combined_2021_train_validation_draw_minimum_known_matches_hypergeom":hgram(N+maps["2021_tcia_official_validation_keys"],M,50),
            "choose_new_2021_labeled_pool_n": N-M,
            "table4_dice":rr4,"table5_hd95":rr5,"table4_lead_over_best_other":delta,
            "conditional_retained_dice_lead_intervals_if_patient_macro":bounds}

def scu(cache):
    raw=lines(cache/"scu.pdf",4,6)
    s=re.sub(r"\s+","",raw)
    for x in ("Specificity(P,T)=", "|P0∧T0|", "|T0|", "maxmaxmind(x,y),maxmind(x,y)", "按照8∶1∶1划分"):
        assert x in s,x
    vals=[re.findall(r"\b\d+(?:\.\d+)?\b", l.split("3DGE-UNet",1)[1])
          for l in raw.splitlines() if re.match(r"\s*3DGE-UNet\s+35\s+",l)]
    assert len(vals)==2 and vals[0]==vals[1] and len(vals[0])==10,vals
    prior=[r for r in raw.splitlines() if "3D-UNet" in r and "89.79" in r]
    assert len(prior)==1
    return {"tables2_and_3_ge_model_values_match": True,"repeated_test_n":int(vals[0][0]),
            "shared_ge_values": [float(x) for x in vals[0][1:]],
            "eq5_confusion_demo_TP_FN_FP_TN":[3,2,4,91],
            "eq5_on_demo_specificity":91/95,"sensitivity_on_demo":3/5}

def mlg(cache):
    raw=lines(cache/"mlg.pdf",3,11)
    sx=re.sub(r"\s+","",raw)
    for s in ("四周各8个像素","得到224×224","统一缩放至128×128","1.0mm×1.0mm的平面空间间距","5轮测试集采用互不重叠的患者子集"):
        assert s in sx,s
    tt=tables(cache/"mlg-cast.html")
    tab2=next(t for t in tt if ("MLG-UNet","0.81","0.53","86.67","3.61","91.50","3.37","88.82","3.58","79.70","3.89") in t)
    tab3=next(t for t in tt if ("MLG-UNet","0.81","0.53","86.51","3.68","91.36","3.44","88.64","3.69","79.53","3.92") in t)
    tab6=next(t for t in tt if any(r[0]=="1" and len(r)==9 and r[1]=="86.67" for r in t))
    f=[[float(x) for x in r[1:]] for r in tab6 if r[0] in {"1","2","3","4","5"}]
    assert len(f)==5
    fs={k:[round(statistics.mean(c),10),round(statistics.stdev(c),10)]
        for k,c in zip(("overall_Dice","overall_HD95","WT_Dice","WT_HD95","TC_Dice","TC_HD95","ET_Dice","ET_HD95"),zip(*f))}
    h=lambda t:next(float(r[4]) for r in t if r[0]=="MLG-UNet")
    comp={r[0]:float(r[8]) for r in tab2[2:]}
    return {"n": {"2019": [251,34,50],"2020":[277,37,55]},
            "2020_five_test_sets_if_each_55_total":5*55,"2020_pairwise_training_overlap_minimum_with_same_369":2*277-369,
            "table6_means_sample_SD":fs,
            "crop_rescale_spacings_if_no_inverse_pixels_center":224/128,
            "crop_rescale_spacings_if_align_corners":223/127,
            "reported_mean_HD95_2020_and_2019":[h(tab2),h(tab3)],
            "rescale_only_adjusted_mean_HD95_2020_and_2019":[round(h(t)*224/128,8) for t in (tab2,tab3)],
            "2020_table2_TC_HD95_by_model": comp}

def examples():
    a=[(x,0) for x in range(20)]
    b=a+[(109,0)]
    qs = [[min(math.dist(x,y) for y in Y) for x in X] for X,Y in ((a,b),(b,a))]
    q95 = [sorted(z)[math.ceil(.95*len(z))-1] for z in qs]
    return {"distance_units":"arbitrary", "n_points_truth_prediction":[len(a),len(b)],
            "max_of_both_directed_95th_percentiles":max(q95),
            "max_of_both_directed_maxima":max(max(z) for z in qs)}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--input-dir",type=Path,default=Path("source-cache"))
    parser.add_argument("--download",action="store_true")
    a=parser.parse_args()
    cache=a.input_dir
    if a.download:
        cache.mkdir(parents=True,exist_ok=True)
        for fname,url in SOURCES.items():
            req=urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0 (research reproducibility check)"})
            with urllib.request.urlopen(req,timeout=60) as r:
                (cache/fname).write_bytes(r.read())
    maps=mapping(cache)
    shas={k:hashlib.sha256((cache/k).read_bytes()).hexdigest() for k in SOURCES if not k.endswith(".html")}
    print(json.dumps({"stable_input_sha256":shas,"crosswalk":maps,"hou":hou(cache,maps),
                      "tian":scu(cache),"zhang":mlg(cache),"synthetic_hd_control":examples()},
                     ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
