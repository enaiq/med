#!/usr/bin/env python3
"""Recheck the published cholangiocarcinoma tissue labels and plots.

Python 3.11+, NumPy, SciPy, Pillow, Poppler, curl. Output is aggregate only.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
from xml.etree import ElementTree as ET

import numpy as np
from PIL import Image
from scipy.ndimage import label
from scipy.stats import mannwhitneyu, ttest_ind, ttest_rel, wilcoxon

GEO="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
FTP="https://ftp.ncbi.nlm.nih.gov/geo"
PMC="https://pmc-oa-opendata.s3.amazonaws.com"
SLC="SLC25A18"
HUBS=("NUSAP1","TOP2A","RAD51AP1","MCM4","KIAA0101","CDCA5","TYMS","ZWINT")
GENES=(SLC,"MMP14","SEZ6L2","INTS8","KIF4A")+HUBS
SERIES={26566:6104,32225:8432,32879:6244,76297:17586,45001:14550}
SOURCES={
    **{f"GSE{x}.gz":f"{FTP}/series/GSE{str(x)[:-3]}nnn/GSE{x}/matrix/GSE{x}_series_matrix.txt.gz" for x in SERIES},
    **{f"GPL{x}.txt":f"{GEO}?acc=GPL{x}&form=text&view=full&targ=self" for x in (6104,8432,14550,17586)},
    "GPL6244.gz":f"{FTP}/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz",
    "GSE107943_RPKM.txt.gz":f"{FTP}/series/GSE107nnn/GSE107943/suppl/GSE107943_RPKM.txt.gz",
    "GSE107943_rawread.txt.gz":f"{FTP}/series/GSE107nnn/GSE107943/suppl/GSE107943_rawread.txt.gz",
    "GSE32958.txt":f"{GEO}?acc=GSE32958&form=text&view=brief&targ=all",
    "GSE32225_non-normalized.txt.gz":f"{FTP}/series/GSE32nnn/GSE32225/suppl/GSE32225_non-normalized.txt.gz",
    "Wang-accepted.pdf":"https://f6publishing.blob.core.windows.net/inpressartilces/126497-in-press.pdf",
    "AIpathwell.pdf":"https://shoposs.servicebio.cn/2026/03/06/1772805694551SzMqZr.pdf",
    "Yu.pdf":"https://f6publishing.blob.core.windows.net/e1b10271-79cb-4563-97b7-89f006e48126/WCJD-30-128.pdf",
    "Wu.xml":f"{PMC}/PMC10237093.1/PMC10237093.1.xml",
    "Wu-fig5.jpg":f"{PMC}/PMC10237093.1/WJG-29-2961-g005.jpg",
    "INTS.xml":f"{PMC}/PMC8654853.1/PMC8654853.1.xml",
    "KIF.xml":f"{PMC}/PMC8154480.1/PMC8154480.1.xml",
    "SEZ.xml":f"{PMC}/PMC8798643.1/PMC8798643.1.xml",
}
PUBLISHED={
    26566:([104,65],2.807e-21),
    32225:([149,6],4.623e-4),
    32879:([30,7],1.805e-4),
    76297:([91,92],2.374e-31),
}

def f(v): return float(f"{float(v):.11g}")

def digest(p):
    with p.open("rb") as fd:
        return hashlib.file_digest(fd,"sha256").hexdigest()

def get(path,n,offline):
    p=path/n
    if p.is_file(): return p
    if offline: raise FileNotFoundError(p)
    path.mkdir(parents=True,exist_ok=True)
    q=p.with_name(p.name+".part")
    subprocess.run(["curl","-fsSL","--retry","2","--max-time","220",SOURCES[n],"-o",str(q)],check=True)
    q.replace(p)
    return p

def platform(n,paths):
    d={x:[] for x in GENES}
    fd=gzip.open(paths["GPL6244.gz"],"rt") if n==6244 else paths[f"GPL{n}.txt"].open()
    with fd:
        col=None
        for line in fd:
            if line.startswith("ID\t"):
                header=line.rstrip("\r\n").split("\t")
                col=next(i for i,s in enumerate(header) if s in ("Gene symbol","Symbol","GENE_SYMBOL","gene_assignment"))
            if col is None: continue
            row=line.rstrip("\r\n").split("\t")
            if len(row)<=col: continue
            diag={s.strip() for s in re.split(r"/{2,3}",row[col])} if n==17586 else {row[col].strip()}
            if "PCLAF" in diag: diag.add("KIAA0101")
            for key in diag.intersection(d):d[key].append(row[0])
    return d

def matrix(p,fields):
    M={};meta={}
    with gzip.open(p,"rt") as fd:
        for row in csv.reader(fd,delimiter="\t"):
            if not row:continue
            if row[0].startswith("!Sample_"):
                meta.setdefault(row[0],[]).append(np.array(row[1:]))
            elif row[0] in fields:
                M[row[0]]=np.array([float(v.strip()) if v.strip() not in ("","NA","null") else np.nan for v in row[1:]])
    return M,meta

def mkgroup(id,meta):
    t=meta["!Sample_title"][0]
    s=meta["!Sample_source_name_ch1"][0]
    sw=lambda a,x:np.char.startswith(a,x)
    if id==26566:
        return {"CCA":sw(t,"Cholangiocarcinoma Tumor"),
                "adjacent_liver":sw(t,"Surrounding liver "),
                "normal_bile_duct":sw(t,"Normal intrahepatic bile duct ")}
    if id==32225:
        return {"CCA":s=="Human intrahepatic cholangiocarcinoma",
                "normal_biliary_epithelial":s=="Human normal biliary epithelial cells"}
    if id==32879:
        ch=next(x for x in meta["!Sample_characteristics_ch1"] if sw(x,"disease state:").all())
        return {"ICC":ch=="disease state: Intrahepatic Cholangiocarcinoma (ICC)",
                "combined_HCC_CCA":ch=="disease state: Combined Hepatocellular Cholangiocarcinoma (CHC)",
                "adenoma":ch=="disease state: Hepatic Adenoma","FNH":ch=="disease state: Focal Nodular Hyperplasia (FNH)",
                "non_tumor":ch=="disease state: Non-Tumor Tissue"}
    if id==76297:
        return {k:s==v for k,v in (("CCA","CCA Tumor Tissue"),("CCA_adjacent","CCA Non-Tumor Tissue"),
                                   ("HCC","HCC Tumor Tissue"),("HCC_adjacent","HCC Non-Tumor Tissue"))}
    if id==45001:
        return {"tumor_stroma":np.char.find(s,"Tumoral stroma")>=0,
                "adjacent_portal_tract_stroma":np.char.find(s,"Non-tumoral fibrous tissue")>=0}
    raise ValueError(id)

def rank(x,y,sign):
    d=sign*(x[:,None]-y[None,:])
    win=int((d>0).sum());ties=int((d==0).sum())
    return {"n":[len(x),len(y)], "winner_pairs":win,"tie_pairs":ties,
            "auc_fixed_direction":f((win+.5*ties)/d.size)}

def stats(z,pos,neg,sign=-1):
    x=z[pos];y=z[neg]
    q={**rank(x,y,sign),"mean_difference_first_minus_second":f(x.mean()-y.mean()),
        "p_asymptotic_mann_whitney_with_continuity":f(mannwhitneyu(x,y,method="asymptotic").pvalue),
        "p_equal_var_t":f(ttest_ind(x,y,equal_var=True).pvalue),
        "p_welch_t":f(ttest_ind(x,y,equal_var=False).pvalue)}
    if min(len(x),len(y))<=8 and len(set(np.r_[x,y]))==len(x)+len(y):
        q["p_exact_mann_whitney"]=f(mannwhitneyu(x,y,method="exact").pvalue)
    return q
    
def wang_calc(data,groups,probes):
    a={}
    for x,(_,p_print) in PUBLISHED.items():
        gr=groups[x]
        if x==26566:
            l,b=gr["adjacent_liver"],gr["normal_bile_duct"]
            u=gr["CCA"]
            s={"as_plotted":(u,l|b),"tumor_vs_actual_6_bile_duct":(u,b),
               "tumor_vs_59_adjacent_liver":(u,l),"bile_duct_vs_adjacent_liver":(b,l)}
        elif x==32225:
            s={"as_plotted":(gr["CCA"],gr["normal_biliary_epithelial"])}
        elif x==32879:
            i=gr["ICC"];c=gr["combined_HCC_CCA"];j=gr["adenoma"]|gr["FNH"];n=gr["non_tumor"]
            s={"as_plotted":(i|c|j,n),"pure_ICC_only":(i,n),"combined_HCC_CCA_only":(c,n),
               "adenoma_and_FNH_only":(j,n),"excluded_14_only":(c|j,n)}
        else:
            s={"as_plotted":(gr["CCA"],gr["CCA_adjacent"])}
        ids=[p for p in probes[SERIES[x]][SLC] if p in data[x]]
        assert len(ids)==1,(x,ids)
        z=data[x][ids[0]]
        a[str(x)]={"probe":ids[0],"printed_p_from_in_press_figure":p_print,
                   "contrasts":{n:stats(z,u,v) for n,(u,v) in s.items()}}
        assert a[str(x)]["contrasts"]["as_plotted"]["n"]==PUBLISHED[x][0]
    return a

def paired_adjust(data,meta,gr,assay,genes):
    titles=meta["!Sample_title"][0]
    x,y=(np.flatnonzero(gr[k]) for k in ("tumor_stroma","adjacent_portal_tract_stroma"))
    a={titles[i].rsplit("_",1)[1]:i for i in x}
    b={titles[i].rsplit("_",1)[1]:i for i in y}
    assert len(a)==len(b)==10 and a.keys()==b.keys()
    x=[a[i] for i in sorted(a)]; y=[b[i] for i in sorted(b)]
    out={}
    for g in genes:
        out[g]={}
        for p in assay[g]:
            if p not in data:continue
            a0,b0=data[p][x],data[p][y]
            signs=wilcoxon(a0,b0,method="exact")
            out[g][p]={"n_pairs":len(x),"mean_paired_difference":f(np.mean(a0-b0)),
                       "p_paired_t":f(ttest_rel(a0,b0).pvalue),
                       "p_exact_wilcoxon":f(signs.pvalue),"pairs_up":int((a0>b0).sum())}
    return out

def public_rna(p,mode):
    with gzip.open(p,"rt") as fd:
        r=csv.reader(fd,delimiter="\t")
        titles=next(r)[7:]
        if mode=="RPKM":titles=next(r)[7:]
        is_t=np.array([x.endswith("T") for x in titles])
        is_n=np.array([x.endswith("N") for x in titles])
        assert is_t.sum()==30 and is_n.sum()==27 and len(set(titles))==57
        groups={t[:-1] for t in titles}
        paired=sum(all(f"{g}{u}" in titles for u in "TN") for g in groups)
        rows=0
        for row in r:
            if len(row)>3 and row[3]=="MMP14":
                v=np.asarray(row[7:],dtype=float)
                stat=rank(v[is_t],v[is_n],1)
                stat["p_asymptotic_mann_whitney_with_continuity"]=f(mannwhitneyu(v[is_t],v[is_n],method="asymptotic").pvalue)
                rows+=1
        assert rows==1 and paired==27
        return {"matched_tumor_adjacent_pairs":paired,"MMP14":stat}

def pdftext(p,*opts):
    s=subprocess.run(["pdftotext",*opts,str(p),"-"],check=True,capture_output=True,text=True)
    return " ".join(s.stdout.split())

def rgba_check(accept,manual):
    w=pdftext(accept)
    assert "65 normal intrahepatic bile duct samples" in w
    assert "30 intrahepatic CCA samples and 7 non-tumor liver tissues" in w
    assert "percentage of positively stained cells using AIPATHWELL" in w
    assert re.search(r"two[- ]*sided Student[’']s t test",w)
    v=pdftext(manual,"-f","6","-l","6")
    assert len(re.findall(r"0\s*[-–−]\s*300",v))>=2
    with tempfile.TemporaryDirectory() as d:
        q=Path(d)/"fig1"
        subprocess.run(["pdfimages","-f","48","-l","48","-png",str(accept),str(q)],check=True)
        img=np.asarray(Image.open(q.with_name("fig1-000.png")).convert("RGB"))
    assert img.shape==(1314,1218,3)
    # Figure 1E zero/two-hundred/four-hundred ticks and colored bar tops.
    ticks={}
    for lab,guess in [(0,649),(200,553),(400,457)]:
        y0,y1=guess-4,guess+5
        window=img[y0:y1,949:954]
        dark=np.sum(np.max(window,axis=2)<100,axis=1)
        r=np.flatnonzero(dark>=4)
        assert r.size>0
        ticks[lab]=f(y0+np.median(r))
    yl=np.array(list(ticks.values()))
    fit=np.polyfit(yl,np.array(list(ticks.keys())),1)
    bars={}
    for name,crop,color in (("normal",(986,1023),2),("tumor",(1061,1101),0)):
        x0,x1=crop
        src=img[400:640,x0:x1,:].astype(int)
        other=[j for j in range(3) if j!=color]
        q=(src[:,:,color]>145)&(src[:,:,color]-np.max(src[:,:,other],axis=2)>70)
        idx=np.flatnonzero(q.sum(axis=1)>(x1-x0)*.65)
        assert idx.size>0
        top=400+int(idx[0])
        z=f(np.polyval(fit,top))
        dd=sorted(f(np.polyval(fit,top+k)) for k in (-2,2))
        bars[name]={"first_row_full_color":top,"figure_axis_value":z,"plus_minus_2px":dd}
    assert bars["normal"]["plus_minus_2px"][0]>400
    return {"accepted_plot_pdf_physical_page":48,
            "vendor_manual_physical_page":6,"vendor_H_score_closed_interval":[0,300],"label_ticks":ticks,
            "bars":bars,
            "Wang_methods_says_two_group_student_t":True}

def duplicates_negative_check(ps,raw):
    def read_two(p,mode):
        cols=None; data=[]
        with gzip.open(p,"rt") as fp:
            for r in csv.reader(fp,delimiter="\t"):
                if not r:continue
                if r[0]==("PROBE_ID" if mode=="raw" else "!Sample_title"):
                    cols=[r.index("Ctrl_5"),r.index("Ctrl_5_2")]
                elif cols and r[0].startswith("ILMN_"):
                    data.append([float(r[i]) for i in cols])
        a=np.asarray(data)
        return {"probe_rows":len(a),"identical_values":int((a[:,0]==a[:,1]).sum()),
                "Pearson":f(np.corrcoef(a.T)[0,1])}
    return {"unnormalized_archive":read_two(raw,"raw"),"processed_matrix":read_two(ps,"processed")}

def wu_roc_fig(path):
    im=np.asarray(Image.open(path).convert("RGB"))
    assert im.shape==(1047,759,3)
    res={}
    for n,coords,nt,nn,a in (("D",(436,323,732,618),30,27,.999),
                              ("E",(50,690,347,987),33,8,.977)):
        x0,y0,x1,y1=coords
        q=im[y0:y1,x0:x1].astype(int)
        mask=(q[:,:,0]>165)&(q[:,:,0]-q[:,:,1]>80)&(q[:,:,0]-q[:,:,2]>80)
        tags,_=label(mask,structure=np.ones((3,3),dtype=int))
        yy,xx=np.where(tags==1+np.bincount(tags.ravel())[1:].argmax())
        a0,a1=xx.min(),xx.max();b0,b1=yy.min(),yy.max()
        steps=[]
        for j in range(nn):
            kx=round(a0+(j+.5)/nn*(a1-a0))
            f0=nt*(b1-np.median(yy[np.abs(xx-kx)<=1]))/(b1-b0)
            steps.append(round(f0))
        w=sum(steps)
        assert round(w/(nt*nn),3)==a
        res[n]={"rgb_crop_xyxy":list(coords),"pixel_step_true_positives":steps,
                "exact_n_pairs":[w,nt*nn],"pixel_rank_auc":f(w/(nt*nn)),"published_auc":a}
    den=math.comb(57,30)
    res["fig5A_exact_rank_boundary"]={"two_sided_U0":f(2/den),"two_sided_U1":f(4/den),
            "printed_figure_5A_p":2.9e-16}
    assert res["D"]["exact_n_pairs"]==[809,810] and res["E"]["exact_n_pairs"]==[258,264]
    return res

def full_text_checks(P):
    def text_xml(n):
        return " ".join("".join(ET.parse(P[n]).getroot().itertext()).split())
    yu=pdftext(P["Yu.pdf"])
    wu=text_xml("Wu.xml")
    kf=text_xml("KIF.xml")
    ins=text_xml("INTS.xml")
    sz=text_xml("SEZ.xml")
    st=P["GSE32958.txt"].read_text(encoding="utf8")
    assert "SuperSeries of: GSE32879" in st and "SuperSeries of: GSE32957" in st
    checks={
      "Yu_published_two_source_study":all(n in yu for n in ("GSE26566","GSE45001","NUSAP1","KIAA0101")),
      "Wu_validation_GSE107943_printed_0_999":"AUC was 0.999" in wu and "GSE107943" in wu,
      "KIF4A_published_GSE26566_bile_duct_carcinoma_111":"111 patients with bile duct carcinoma" in kf,
      "INTS8_published_GSE26566_six_matched_surrounding":"104 CHOL samples and 6 matched surrounding samples" in ins,
      "SEZ6L2_published_GSE32225_P_0_0155":"GSE32225(P=0.0155)" in sz.replace(" ",""),
    }
    assert all(checks.values()),checks
    return checks

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",default=Path(".cache"),type=Path)
    p.add_argument("--offline",action="store_true")
    p.add_argument("--sources",action="store_true")
    a=p.parse_args()
    if a.sources:
        print(json.dumps(SOURCES,indent=2,sort_keys=True));return
    p={k:get(a.cache,k,a.offline) for k in SOURCES}
    P={x:platform(x,p) for x in set(SERIES.values())}
    D={}; m={}; gr={}
    for g,x in SERIES.items():
        D[g],m[g]=matrix(p[f"GSE{g}.gz"],set(f for zz in P[x].values() for f in zz))
        gr[g]=mkgroup(g,m[g])
    counts={g:{k:int(v.sum()) for k,v in d.items()} for g,d in gr.items()}
    assert counts[26566]=={"CCA":104,"adjacent_liver":59,"normal_bile_duct":6}
    assert counts[32879]=={"ICC":16,"combined_HCC_CCA":7,"adenoma":2,"FNH":5,"non_tumor":7}
    assert counts[45001]=={"tumor_stroma":10,"adjacent_portal_tract_stroma":10}
    x=wang_calc(D,gr,P)
    assert f"{x['26566']['contrasts']['as_plotted']['p_asymptotic_mann_whitney_with_continuity']:.3e}"=="2.807e-21"
    assert f"{x['32225']['contrasts']['as_plotted']['p_asymptotic_mann_whitney_with_continuity']:.3e}"=="4.623e-04"
    assert f"{x['32879']['contrasts']['as_plotted']['p_exact_mann_whitney']:.3e}"=="1.805e-04"
    yu26566={g:{j:stats(D[26566][j],gr[26566]["CCA"],gr[26566]["normal_bile_duct"],1)
                for j in P[6104][g] if j in D[26566]} for g in HUBS}
    out={"published_text_checks":full_text_checks(p),"official_expression_material_counts":counts,
         "Wang_Fig1B_fixed_probe":x,"Wang_Fig1E_Hscore_vs_same_vendor_formula":rgba_check(p["Wang-accepted.pdf"],p["AIpathwell.pdf"]),
         "Yu_eight_genes_GSE45001_ten_stroma_pairs":paired_adjust(D[45001],m[45001],gr[45001],P[14550],HUBS),
         "Yu_eight_genes_GSE26566_tumor_vs_6_bile_duct":yu26566,
         "Wu_published_validation_ROC_pixels":wu_roc_fig(p["Wu-fig5.jpg"]),
         "Wu_validation_public_MMP14":{t:public_rna(p[f"GSE107943_{t}.txt.gz"],t) for t in ("RPKM","rawread")},
         "no_identical_expression_in_near_named_biliary_controls":
           duplicates_negative_check(p["GSE32225.gz"],p["GSE32225_non-normalized.txt.gz"]),
         "input_sha256":{k:digest(v) for k,v in p.items() if k.endswith((".pdf",".gz",".xml",".jpg"))}}
    print(json.dumps(out,indent=2,sort_keys=True,allow_nan=False))

if __name__=="__main__":
    main()
