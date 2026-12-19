#!/usr/bin/env python3
"""Recheck Figure 3 geometry/labels and Supplements S7–S11 of GPB qzaf064."""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile

import fitz
import numpy as np
import openpyxl
from PIL import Image
from scipy.signal import find_peaks
from scipy.stats import chi2, false_discovery_control, norm, t

from verify import BASE, source, zip_files

PDF_URL=f"{BASE}/PMC12996886.1.pdf"
PDF_SHA="6128484b405be896510a35c38beb707d9a2c606da26d6336d92fa291daba0b74"
FIGURE_COUNTS={"AD":83,"BIP":84,"SCZ":420,"T2D":241}  # manual transcript; PDF p.7
IVW="Inverse variance weighted"
METHODS=["Weighted median",IVW,"Weighted mode","MR Egger","Weighted median",IVW,
         "Weighted mode","MR Egger","Weighted median",IVW,"Weighted mode",IVW]
ROWS_Y_1X=[57,82,107,131,156,181,205,230,254,279,304,328]
EXPOSURES=["AD"]*3+["BIP"]*4+["SCZ"]*4+["T2D"]

def paper(root):
    if root:
        b=(root/"journal.pdf").read_bytes()
    else:
        with urlopen(Request(PDF_URL,headers={"User-Agent":"research-reproducibility/1.0"}),timeout=90) as f:
            b=f.read()
    if sha256(b).hexdigest()!=PDF_SHA:
        raise ValueError("Journal PDF SHA-256 changed")
    return b

def table(z,n):
    b=z.read(f"Table S{n}.xlsx")
    w=openpyxl.load_workbook(BytesIO(b),read_only=True,data_only=True)
    a=[(i+1,r) for i,r in enumerate(w.active.values) if i>=2 and r[0] is not None]
    return a,sha256(b).hexdigest()

def alias(x):
    return {"EA":"EDU","HEIGHT":"Height"}.get(x.upper(),x.upper())

def s9_qp(s9,s10):
    n10={(alias(r[1]),r[2]):(i,int(r[3])) for i,r in s10}
    rr=[]
    for i,(_,expo,m,q,df,p) in s9:
        from_df=df+(1 if m==IVW else 2)
        t10,n=n10[(alias(expo),m)]
        p0=float(chi2.sf(q,df))
        rr.append({"row_s9":i,"exposure":expo,"method":m,"q":q,"df":df,"p_printed":p,
                   "p_recalculated":p0,"ratio_printed_to_recalculated":p/p0,
                   "within_printed_tolerance":bool(np.isclose(p,p0,atol=2e-8,rtol=.005)),
                   "p05_threshold_reversed":bool((p<.05)!=(p0<.05)),
                   "iv_count_from_s9_df":from_df,"row_s10":t10,"iv_count_printed_s10":n})
    assert len(rr)==25 and sum(r["within_printed_tolerance"] for r in rr)==21
    assert sum(r["p05_threshold_reversed"] for r in rr)==2
    assert sum(r["iv_count_from_s9_df"]!=r["iv_count_printed_s10"] for r in rr)==24
    return rr

def s8_egger(s8, s9, s10):
    eg_df={alias(r[1]):r[4] for i,r in s9 if r[2]=="MR Egger"}
    s10asd=next((i,r) for i,r in s10 if r[1]=="ASD" and r[2]==IVW)
    a=[]
    for i,(_,g,estimate,se,p) in s8:
        df=eg_df.get(alias(g))
        z=abs(estimate/se)
        r=float(2*t.sf(z,df)) if df else None
        a.append({"row_s8":i,"exposure":g,"intercept":estimate,"se":se,"p_printed":p,
                  "eg_df_from_heterogeneity":df,"p_same_iv_set_t_test":r,
                  "p_standard_normal_two_sided":float(2*norm.sf(z)),
                  "same_iv_set_t_match":None if r is None else bool(abs(p-r)<5e-7)})
    assert len(a)==13 and sum(r["same_iv_set_t_match"] is True for r in a)==10
    assert a[1]["exposure"]=="ASD"
    assert (a[1]["intercept"],a[1]["se"])==s10asd[1][4:6]
    return {"rows":a, "asd_same_beta_and_se_row_in_s10":s10asd[0]}

def markers(blob,s10):
    doc=fitz.open(stream=blob,filetype="pdf")
    p=doc[6]
    assert "Genetic causal effects of complex traits on BAG" in p.get_text()
    assert len(p.get_images(full=True))==1
    embedded=doc.extract_image(p.get_images(full=True)[0][0])["image"]
    a=np.asarray(Image.open(BytesIO(embedded)).convert("RGB"),dtype=np.int16)
    assert a.shape==(1794,3410,3)
    dark=np.max(a,axis=2)<105
    tick=find_peaks(dark[1700:1733].sum(axis=0),height=25,distance=25)[0]
    tick=tick[tick>2450].tolist()
    assert tick==[2499,2840,3182]
    zero=tick[0]
    scale=tick[-1]-zero
    sat=np.max(a,axis=2)-np.min(a,axis=2)
    ths=(25,40,60)
    ares=[]
    for low_y,g,m in zip(ROWS_Y_1X,EXPOSURES,METHODS):
        i,r=next((i,r) for i,r in s10 if r[1]==g and r[2]==m)
        y=5*low_y
        beta,se=float(r[4]),float(r[5])
        ds=[]
        for thr in ths:
            _,x=np.where(sat[y-24:y+25,2515:3260]>thr)
            lo,hi=int(x.min())+2515,int(x.max())+2515
            midpoint=(lo+hi)/2
            ds.append({"channel_delta":thr,"pixel_range":[lo,hi],
                       "center_in_plot_units":(midpoint-zero)/scale,
                       "half_width_in_plot_units":(hi-lo)/(2*scale)})
        assert max(abs(q["center_in_plot_units"]-beta) for q in ds)<.0015
        assert max(abs(q["half_width_in_plot_units"]-se) for q in ds)<.006
        assert min(abs(q["half_width_in_plot_units"]-1.96*se) for q in ds)>.02
        ares.append({"exposure":g,"method":m,"s10_row":i,"iv_printed_figure":FIGURE_COUNTS[g],
                     "iv_count_s10":int(r[3]),"beta_s10":beta,"se_s10":se,
                     "s10_normal_approx_95_ci":[beta-1.96*se,beta+1.96*se],
                     "digitization":ds})
    return {"page_1based":7,"image_sha256":sha256(embedded).hexdigest(),"dimensions_hw":[1794,3410],
            "tick_columns_0_0p5_1":tick,"pixel_pitch_per_coef_unit":scale,"rows":ares,
            "center_max_abs_error_all_thresholds":max(abs(q["center_in_plot_units"]-r["beta_s10"]) for r in ares for q in r["digitization"]),
            "half_width_max_abs_error_vs_one_se_all_thresholds":max(abs(q["half_width_in_plot_units"]-r["se_s10"]) for r in ares for q in r["digitization"]),
            "half_width_min_abs_error_vs_1p96_se_all_thresholds":min(abs(q["half_width_in_plot_units"]-1.96*r["se_s10"]) for r in ares for q in r["digitization"])}

def fdr_subfamilies(s10,s11):
    out={}
    for i,a in [(10,s10),(11,s11)]:
        t0=np.array([[r[-2],r[-1]] for _,r in a],dtype=float)
        p=t0[:,0]; q=t0[:,1]
        adj=false_discovery_control(p,method="bh")
        out[f"S{i}"]={"published_n":len(p),
                      "significant_printed":int((q<.05).sum()),"significant_bh_on_printed_family":int((adj<.05).sum()),
                      "max_abs_deviation_bh_on_printed_family":float(np.max(np.abs(adj-q))),
                      "abs_tol_1e_7_reproduced":int(np.sum(np.abs(adj-q)<1e-7))}
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    a=p.parse_args()
    z=ZipFile(BytesIO(source("supp.zip",a.source_dir)))
    tbs,hs={},{}
    for n in (3,7,8,9,10,11):
        tbs[n],hs[f"Table S{n}.xlsx"]=table(z,n)
    source_r=zip_files(source("brain-pub.zip",a.source_dir))["Analysis/MR_plot.R"]
    txt=source_r.decode().splitlines()
    assert txt[44].strip()=="low_ci<-sample_mr_chose\u0024b-sample_mr_chose\u0024se"
    assert txt[45].strip()=="up_ci<-sample_mr_chose\u0024b+sample_mr_chose\u0024se"
    assert "lower = all_tem\u0024low_ci" in txt[87] and "upper = all_tem\u0024up_ci" in txt[88]
    q=s9_qp(tbs[9],tbs[10])
    i,bmi=next((i,r) for i,r in tbs[7] if r[2]=="BMI")
    assert bmi[4]==694649 and "Bmi.giant-ukbb.meta-analysis.combined.23May2018" in bmi[6]
    ns=np.asarray([r[5] for i,r in tbs[3]],dtype=int)
    assert len(ns)==3868 and ns.max()==33331
    result={
        "inputs":{"published_pdf":{"url":PDF_URL,"sha256":PDF_SHA},"supplement_workbooks_sha256":hs,
                  "frozen_mr_r_sha256":sha256(source_r).hexdigest()},
        "figure3":markers(paper(a.source_dir),tbs[10]),"q_table_s9":q,
        "pleiotropy_table_s8":s8_egger(tbs[8],tbs[9],tbs[10]),"bh_disclosed_rows_only":fdr_subfamilies(tbs[10],tbs[11]),
        "s3_variant_level_n":{"rows":len(ns),"min":int(ns.min()),"max":int(ns.max()),"max_n_row_count":int((ns==ns.max()).sum())},
        "s7_bmi_row_fingerprint":{"row":i,"printed_trait":bmi[1],"printed_n":bmi[4],"printed_url":bmi[6],
                                  "print_pmid":bmi[7],"reference_archived_url":"https://zenodo.org/records/1251813",
                                  "bmi_donor_registered_max_n":806834,"whr_adj_bmi_donor_registered_max_n":694649,
                                  "whr_adj_bmi_ukb_component":484563,
                                  "conditional_minimum_overlap_if_using_whr_adj_bmi_and_common_ukb_enrollment_universe":484563+35702-502536,
                                  "conditionally_assumed_max_common_enrollment_universe":502536}
    }
    print(json.dumps(result,indent=2,ensure_ascii=False,sort_keys=True,allow_nan=False))

if __name__=="__main__":
    main()
