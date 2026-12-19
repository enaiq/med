#!/usr/bin/env python3
"""Recompute aggregate mesothelioma diagnostic audit from published GEO and Figure 4.

Python 3.11+, NumPy, SciPy, Pillow, curl. No case-level output.
"""
import argparse
import csv
from collections import Counter
import gzip
import hashlib
from html.parser import HTMLParser
import itertools
import json
from pathlib import Path
import re
import subprocess
import numpy as np
from PIL import Image
from scipy.ndimage import label
from scipy.stats import mannwhitneyu, rankdata, ttest_ind, ttest_rel, wilcoxon

GEO="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
FTP="https://ftp.ncbi.nlm.nih.gov/geo"
ACCESSIONS={2549:96,12345:570,29370:570,42977:6790,51024:570,112154:10558}
FIG="https://ars.els-cdn.com/content/image/1-s2.0-S0002944024001615-gr4_lrg.jpg"
HE="https://jgss.cbpt.cnki.net/portal/journal/portal/client/paper/6b7a98e541722c93e3344494c0782c73"
URLS={
  **{f"GSE{x}.gz":f"{FTP}/series/GSE{str(x)[:-3]}nnn/GSE{x}/matrix/GSE{x}_series_matrix.txt.gz" for x in ACCESSIONS},
  **{f"GPL{x}.gz":f"{FTP}/platforms/GPL{str(x)[:-3]}nnn/GPL{x}/annot/GPL{x}.annot.gz" for x in (96,570,10558)},
  "GPL6790.txt":f"{GEO}?acc=GPL6790&form=text&view=full&targ=self",
  "Yin-gr4_lrg.jpg":FIG, "He.html":HE,
  "Zhang-col1a1.xml":"https://pmc-oa-opendata.s3.amazonaws.com/PMC7803428.1/PMC7803428.1.xml",
  "GSE2549.txt":f"{GEO}?acc=GSE2549&form=text&view=brief&targ=all",
}
MARKERS=("ACADL","EMP2","GPD1L","HMMR","SLC31A1")
BRC=((153,857,794,1499),(1013,857,1654,1499),(1870,857,2509,1499),(2728,857,3370,1499))
DRC=((172,2526,818,3173),(1024,2526,1668,3173),(1877,2526,2518,3173),(2728,2526,3368,3173))
PRINTED={"B":[1.000,.557,.960,.974],"D":[1.000,.963,.970,1.000]}

def f(x): return float(f"{float(x):.10g}")

def get(file,cache,offline=False):
    p=cache/file
    if p.exists():
        return p
    if offline: raise FileNotFoundError(p)
    p.parent.mkdir(parents=True,exist_ok=True)
    q=p.with_name(p.name+".part")
    subprocess.run(["curl","-fsSL","--retry","2","--max-time","150",URLS[file],"-o",str(q)],check=True)
    q.replace(p)
    return p

def digest(p):
    with p.open("rb") as h:
        return hashlib.file_digest(h,"sha256").hexdigest()

def annotations(x,paths):
    d={g:[] for g in MARKERS}; c=None
    with (open(paths["GPL6790.txt"],encoding="utf8") if x==6790 else
          gzip.open(paths[f"GPL{x}.gz"],"rt",encoding="utf8")) as fd:
        for row in csv.reader(fd,delimiter="\t"):
            if not row: continue
            if row[0]=="ID":
                c=row.index("Symbol" if x==6790 else "Gene symbol")
            elif c is not None and len(row)>c and row[c] in d:
                d[row[c]].append(row[0])
    return d

def matrix(p,genes):
    meta={}; data={}
    intable=False
    with gzip.open(p,"rt",encoding="utf8") as fp:
        for row in csv.reader(fp,delimiter="\t"):
            if not row: continue
            h=row[0]
            if h=="!series_matrix_table_begin": intable=True
            elif h=="!series_matrix_table_end": break
            elif not intable and h.startswith("!Sample_"):
                meta.setdefault(h,[]).append(np.asarray(row[1:]))
            elif intable and h=="ID_REF":
                assert row[1:]==meta["!Sample_geo_accession"][0].tolist()
            elif intable and (genes is None or h in genes):
                data[h]=np.array([float(v) if v not in ("NA","null","") else np.nan for v in row[1:]])
    return meta,data

def group(id,meta):
    t=meta["!Sample_title"][0]
    s=meta["!Sample_source_name_ch1"][0]
    starts=lambda v,p: np.char.startswith(np.char.lower(v),p.lower())
    if id==2549:
        return {"mpm":starts(t,"MPM tumor "),"pleura":starts(t,"Normal Pleura"),"lung":starts(t,"Normal Lung"),
                "mpm_line":starts(t,"MPM cell line"),"transformed_normal_line":starts(t,"Non-tumorigenic")}
    if id==12345:
        return {"mpm":s=="mesothelioma tissue","pleura":s=="pleural tissue"}
    if id==51024:
        return {"mpm":s=="Malignant Pleural Mesothelioma","lung":s=="Normal Paired lung Parenchyma tissue"}
    if id==42977:
        c=meta["!Sample_characteristics_ch1"][0]
        tumor=starts(c,"tissue: MPM ")
        other=(s=="Tumor") & ~tumor
        return {"mpm":tumor,"pleura":c=="tissue: Normal Pleura","lung":c=="tissue: Normal Lung",
                "colon":c=="tissue: Colon Normal","other_tumors":other, "reference_RNA": s=="RNA control",
                "sarcoma_in_source_name":other & (np.char.find(np.char.lower(c),"sarcoma")>=0)}
    if id==112154:
        return {"mpm":s=="DMPM frozen tumor specimen","peritoneum":s=="normal peritoneum",
                "dmpm_line":s=="DMPM cell line"}
    if id==29370:
        return {"mpm_primary":s=="cultured malignant mesothelioma primary cells",
                "reactive_primary":s=="cultured reactive mesothelial hyperplasia primary cells",
                "mpm_line":s=="cultured malignant mesothelioma cells","transformed_normal_line":s=="cultured normal pleura transformant"}
    raise ValueError(id)

def roc(v,w,sign):
    a=sign*(v[:,None]-w[None,:])
    beats=(a>0).sum(); ties=(a==0).sum()
    return {"n":[len(v),len(w)],"winning_pairs":int(beats),"tie_pairs":int(ties),
            "auc":f((beats+ties/2)/a.size)}

def tests(v,w,sign=1):
    return {**roc(v,w,sign),"mean_difference":f(v.mean()-w.mean()),
        "p_raw_equal_variance_t":f(ttest_ind(v,w,equal_var=True).pvalue),
        "p_raw_welch":f(ttest_ind(v,w,equal_var=False).pvalue),
        "p_rank_mwu_asymptotic":f(mannwhitneyu(v,w,method="asymptotic").pvalue)}

def curve_probes(id,data,mapping,gr):
    normal="pleura" if id==42977 else "peritoneum"
    p=gr["mpm"]; c=gr[normal]
    pos_sign={"ACADL":-1,"EMP2":(-1 if id==42977 else 1),"GPD1L":-1,"HMMR":1,"SLC31A1":1}
    comparisons=[normal] if id==112154 else ["pleura","lung","other_tumors","sarcoma_in_source_name"]
    out={}
    for gene,sub in mapping.items():
        D=out.setdefault(gene,{})
        for probe in sub:
            if probe not in data: continue
            z=data[probe]
            D[probe]={name:tests(z[p],z[gr[name]],pos_sign[gene]) for name in comparisons}
            if id!=42977:continue
            D[probe]["pleura_and_other_tumors"]=tests(z[p],z[c|gr["other_tumors"]],pos_sign[gene])
            if gene=="ACADL":
                assert roc(z[p],z[c],-1)["auc"]==1
                # In this score orientation larger = lower expression.
                s=-z
                cutoff_low=s[c].max()
                cutoff_high=np.nextafter(s[p].min(),-np.inf)
                D[probe]["FD_positive_bounds_for_perfect_39_vs7_thresholds"]={
                    name:[int((s[gr[name]]>cutoff_high).sum()),int((s[gr[name]]>cutoff_low).sum()),int(gr[name].sum())]
                    for name in ("other_tumors","sarcoma_in_source_name")
                    if name in gr}
            if gene=="EMP2":
                D[probe]["pleura_higher_is_tumor_same_as_D"]=roc(z[p],z[c],1)
    return out

def paper_curve(path):
    pic=np.asarray(Image.open(path).convert("RGB"))
    assert pic.shape==(3287,3417,3)
    out={}
    for name,rects,nt,nn in (("B",BRC,39,7),("D",DRC,45,3)):
        part={}
        for gene,(x0,y0,x1,y1),published in zip(MARKERS,rects,PRINTED[name]):
            rgb=pic[y0:y1,x0:x1,:].astype(int)
            mask=(rgb[:,:,0]>170)&(rgb[:,:,0]-rgb[:,:,1]>90)&(rgb[:,:,0]-rgb[:,:,2]>90)
            components,_=label(mask)
            yy,xx=np.where(components==1+np.bincount(components.ravel())[1:].argmax())
            a,b=xx.min()+3,xx.max()-3; t,h=yy.min()+3,yy.max()-3
            levels=[]
            for j in range(nn):
                kx=round(a+(j+.5)*(b-a)/nn)
                levels.append(float(nt*(h-np.median(yy[np.abs(xx-kx)<2]))/(h-t)))
            steps=[round(v) for v in levels]
            auc=f(sum(steps)/(nt*nn))
            err=max(abs(u-v) for u,v in zip(levels,steps))
            assert round(auc,3)==published and err<.10
            part[gene]={"crop_xyxy":[x0,y0,x1,y1],
                        "plot_extent_centerline_xyxy":[int(a+x0),int(t+y0),int(b+x0),int(h+y0)],
                        "step_true_positives":steps,"max_discretization_error_in_tp_units":f(err),
                        "transcribed_AUC":published,"pixel_replay_AUC":auc}
        out[name]=part
    return out

def rank_normalize(data,probe_list):
    # Row-aligned probe ranking; equivalent in ROC space to applying one
    # common reference quantile curve to all complete arrays (tie-averaged).
    ids=list(data)
    x=np.stack([data[p] for p in ids])
    ok=np.isfinite(x).all(axis=1)
    kept=np.asarray(ids)[ok]
    x=x[ok]
    idrow={p:i for i,p in enumerate(kept) if p in probe_list}
    rank=rankdata(x,axis=0,method="average")
    avg=np.sort(x,axis=0).mean(axis=1)
    pz=np.arange(1,len(avg)+1)
    return {p:np.interp(rank[i],pz,avg) for p,i in idrow.items()},len(kept)

def contrast_sensitivity(id, gs, normalized, marks):
    r=curve_probes(id,normalized,marks,gs)
    return r

def paired_51024(m,dat,gs,mp):
    t=m["!Sample_title"][0]; z={}
    for label_, mask in gs.items():
        z[label_]={int(t[i].rsplit(" ",1)[-1]):i for i in np.flatnonzero(mask)}
    common=sorted(set(z["mpm"])&set(z["lung"]))
    assert len(common)==41 and len(z["mpm"])-len(common)==14
    q=[z["mpm"][u] for u in common];r=[z["lung"][u] for u in common]
    collapsed=np.mean(np.stack([dat[p] for p in mp["SLC31A1"]]),axis=0)
    return {"pairs":len(common),"additional_tumor_only":14,
      "all_three_probes_mean":{
        "paired_difference":f(np.mean(collapsed[q]-collapsed[r])),
        "p_paired_t":f(ttest_rel(collapsed[q],collapsed[r]).pvalue),
        "p_paired_wilcoxon":f(wilcoxon(collapsed[q],collapsed[r]).pvalue),
        "unpaired_all_55_41":tests(collapsed[gs["mpm"]],collapsed[gs["lung"]])},
      "SLC31A1":{
        p:{"paired_difference":f(np.mean(dat[p][q]-dat[p][r])),
           "p_paired_t":f(ttest_rel(dat[p][q],dat[p][r]).pvalue),
           "p_paired_wilcoxon":f(wilcoxon(dat[p][q],dat[p][r]).pvalue),
           "unpaired_all_55_41":tests(dat[p][gs["mpm"]],dat[p][gs["lung"]])}
        for p in mp["SLC31A1"]}}
    
def title(s):
    return " ".join(s.strip().split())

class HTMLText(HTMLParser):
    def __init__(self):
        super().__init__()
        self.nodes=[]
    def handle_data(self,data):
        self.nodes.append(data)
    def handle_endtag(self, tag):
        if tag in ("p","div","li","br"):
            self.nodes.append(" ")
    
def he_verified(path):
    H=HTMLText()
    H.feed(path.read_text(encoding="utf8"))
    s=title(" ".join(H.nodes))
    assert "JGSS202604005" in s and "人胸膜间皮瘤中铜死亡相关基因SLC31A1的表达及预后价值研究" in s
    assert "正常胸膜间皮组织" in s and re.search(r"P\s*=\s*0\.004\s*9",s)
    return {"publisher_record":"JGSS202604005","abstract_GSE42977_p":.0049,
            "abstract_uses_normal_pleural_mesothelium_label":True}

def simple_sensitivity(data,mp,groupmap):
    out={}
    for x in (2549,12345,29370):
        d=data[x]; gr=groupmap[x]; mp0=mp[ACCESSIONS[x]]
        spec=[("mpm_primary","reactive_primary")] if x==29370 else [("mpm","pleura")]
        if x==2549: spec.append(("mpm","lung"))
        out[str(x)]={}
        for gene in MARKERS:
            out[str(x)][gene]={}
            for p in mp0[gene]:
                if p not in d:continue
                direction=-1 if gene in ("ACADL","GPD1L") else 1
                out[str(x)][gene][p]={cj:tests(d[p][gr[ci]],d[p][gr[cj]],direction) for ci,cj in spec}
    return out

def subset_bound(data,gs,mp,fig):
    # Enumerate all choices of 7 from the 10 archived normal tissue columns,
    # keeping all 39 MPM columns and official unique symbol probes fixed.
    neg=gs["pleura"]|gs["lung"]|gs["colon"]
    idxs=np.flatnonzero(neg);tum=gs["mpm"]
    columns={gene:data[mp[gene][0]] for gene in MARKERS[:4]}
    signs=(-1,-1,-1,1)
    target=[fig["B"][g]["pixel_replay_AUC"] for g in MARKERS[:4]]
    counts=[0]*4
    full=0
    for s in itertools.combinations(idxs,7):
        eig=[roc(z[tum],z[list(s)],sgn)["auc"] for z,sgn in zip(columns.values(),signs)]
        ok=[int(abs(e-t)<5e-10) for e,t in zip(eig,target)]
        counts=[a+b for a,b in zip(counts,ok)]
        full+=all(ok)
    return {"subsets_tested":120,"marker_matches":dict(zip(MARKERS,counts)),"four_way_matches":full}

def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",default=Path(".cache"),type=Path)
    p.add_argument("--offline",action="store_true")
    p.add_argument("--sources",action="store_true")
    a=p.parse_args()
    if a.sources:
        print(json.dumps(URLS,indent=2,sort_keys=True));return
    files={name:get(name,a.cache,a.offline) for name in URLS}
    mp={g:annotations(g,files) for g in set(ACCESSIONS.values())}
    data={};meta={};grp={};qn={};qn_counts={}
    for g,n in ACCESSIONS.items():
        ps=set(itertools.chain.from_iterable(mp[n].values()))
        meta[g],whole=matrix(files[f"GSE{g}.gz"],None if g in (42977,112154) else ps)
        data[g]={k:v for k,v in whole.items() if k in ps}
        if g in (42977,112154):
            qn[g],qn_counts[g]=rank_normalize(whole,ps)
        grp[g]=group(g,meta[g])
    counts={g:{s:int(w.sum()) for s,w in v.items()} for g,v in grp.items()}
    assert [counts[x]["mpm"] for x in (2549,12345,51024)]==[40,9,55]
    assert [counts[x]["pleura"] for x in (2549,12345)]==[5,4]
    assert counts[42977]=={"mpm":39,"pleura":7,"lung":2,"colon":1,
              "other_tumors":64,"reference_RNA":4,"sarcoma_in_source_name":26}
    assert counts[112154]=={"mpm":45,"peritoneum":3,"dmpm_line":2}
    assert counts[29370]=={"mpm_primary":14,"reactive_primary":2,"mpm_line":5,"transformed_normal_line":1}
    assert counts[51024]["lung"]==41
    fig=paper_curve(files["Yin-gr4_lrg.jpg"])
    out={"source_group_counts":counts,
        "Yin_training_104_50_tissue_counts":{"tumor":[40,9,55],"same_totals_pleura_and_lung":[5,4,41],
                                             "lung_parenchyma_fraction":f(41/50)},
        "Yin_Fig4_from_publisher_pixels":fig,
        "Yin_Fig4B_public_probe_replay":curve_probes(42977,data[42977],mp[6790],grp[42977]),
        "Yin_Fig4D_public_probe_replay":curve_probes(112154,data[112154],mp[10558],grp[112154]),
        "published_external_matrix_quantile_normalization":{
            str(g):{"complete_rows":qn_counts[g],"all_case_source_role_comparisons":
                    contrast_sensitivity(g,grp[g],qn[g],mp[ACCESSIONS[g]])} for g in qn},
        "same_archive_alternative_7_normal_exact_combination_test":subset_bound(data[42977],grp[42977],mp[6790],fig),
        "He_publisher_abstract":he_verified(files["He.html"]),
        "Zhang_COL1A1_published_and_GSE2549_material_verification":{
          "publication_adjacent_same_MESO_patient_wording":
            "Normal tissues were obtained from the adjacent cancer of the same MESO patient"
            in files["Zhang-col1a1.xml"].read_text(encoding="utf8"),
          "GEO_statement_normal_donors_never_diagnosed_MPM":
            "All normal specimens were obtained from patients who were never diagnosed with MPM"
            in files["GSE2549.txt"].read_text(encoding="utf8"),
          "GSE2549_normal_pleural_controls":counts[2549]["pleura"]},
        "He_GSE51024_pair_repeat":paired_51024(meta[51024],data[51024],grp[51024],mp[570]),
        "cross_archives_clinical_control_sensitivity":simple_sensitivity(data,mp,grp),
        "input_sha256":{k:digest(v) for k,v in files.items() if k.endswith((".gz",".jpg",".xml"))},
        }
    print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False))

if __name__=="__main__":
    run()
