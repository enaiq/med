#!/usr/bin/env python3
"""Public PPGL sources; include aggregates only in stdout."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv, gzip, hashlib, itertools, json, re, subprocess, unicodedata
from pathlib import Path
from urllib.request import urlopen
import xml.etree.ElementTree as ET

import numpy as np
from openpyxl import load_workbook
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata, t
import xlrd

GEO="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
PMC="https://pmc-oa-opendata.s3.amazonaws.com"
SOURCES={
 "PUMCH.pdf":"https://xhyxzz.pumch.cn/cn/article/pdf/preview/10.12290/xhyxzz.2024-1093.pdf",
 "Cells.xml":PMC+"/PMC8870215.1/PMC8870215.1.xml",
 "Lin.xml":PMC+"/PMC6873930.1/PMC6873930.1.xml",
 "Zethoven-data3.xlsx":PMC+"/PMC9587261.1/41467_2022_34011_MOESM6_ESM.xlsx",
 "Fishbein-variants-els.xls":"https://ars.els-cdn.com/content/image/1-s2.0-S1535610817300016-mmc3.xls",
 "PCPG-legacy.gz":"https://tcga.xenahubs.net/download/TCGA.PCPG.sampleMap/HiSeqV2.gz",
 "PCPG-starTPM.gz":"https://gdc.xenahubs.net/download/TCGA-PCPG.star_tpm.tsv.gz",
 "GPL6244.gz":"https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz",
 "GPL570.gz":"https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
 **{f"GSE{g}.txt":GEO+f"?acc=GSE{g}&form=text&view=brief&targ=all" for g in (39716,50442,67066)},
 **{f"GSE{g}.gz":f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{g//1000}nnn/GSE{g}/matrix/GSE{g}_series_matrix.txt.gz" for g in (39716,50442,67066)},
}
# Transcription of the 22 exact-P Spearman pairs in print Results, pp. 183–184.
# The p<.001 entries are handled separately, since they do not print an exact P.
PAIRS={
 "SDHA":{"DC":(.157,.034),"TReg":(.155,.036),"iDC":(.150,.043),"T helper":(-.214,.004),"Tcm":(-.148,.045)},
 "SDHB":{"Th17":(.230,.002),"Macrophages":(.196,.008),"Eosinophils":(.192,.009),"T helper":(.181,.014),
         "TReg":(-.160,.030),"CD8 T":(-.147,.047)},
 "SDHC":{"Tem":(.196,.008),"T helper":(.182,.014),"Th2":(.171,.020),"T cells":(.149,.043),"Neutrophils":(.146,.048)},
 "SDHD":{"Eosinophils":(-.224,.002),"NK":(-.173,.019),"NK CD56bright":(-.162,.028)},
 "SDHAF2":{"pDC":(.152,.039),"Macrophages":(-.187,.011),"Tcm":(-.176,.017)},
}
PDC_R={"SDHB":-.377,"SDHC":-.556,"SDHD":-.338}
def stage(p,url,offline):
 if not p.exists():
  if offline:raise FileNotFoundError(p)
  p.parent.mkdir(parents=True,exist_ok=True)
  with urlopen(url,timeout=90) as f: data=f.read()
  if not data:raise ValueError("empty source")
  p.write_bytes(data)
 return p

def read_geo(p):
 out={}
 for block in re.split(r"(?m)^\^SAMPLE = ",p.read_text())[1:]:
  ident=block.splitlines()[0]
  out[ident]={"source":re.findall(r"(?m)^!Sample_source_name_ch1 = (.*)$",block)[0],
              "chars":re.findall(r"(?m)^!Sample_characteristics_ch1 = (.*)$",block),
              "raw":re.findall(r"(?m)^!Sample_supplementary_file = (\S+)",block)}
 return out

def txt(x):return " ".join(" ".join(x.itertext()).split())
def sample_type(r):
 v=[x.split(": ",1)[1] for x in r["chars"] if x.startswith("tissue type: ") or x.startswith("sample type: ")]
 return v[0].split(" (",1)[0]
def prefix(a):return "-".join(a.split("-")[:3])

def corr_p(absr,n):
 return float(2*t.sf(absr*np.sqrt((n-2)/(1-absr*absr)),n-2))
def round_bound(r,p,n):
 r=abs(r)
 return corr_p(r+.0005,n)<p+.0005 and corr_p(r-.0005,n)>=p-.0005
def genomic(p):
 s=xlrd.open_workbook(p).sheet_by_index(0)
 names=[str(z) for z in s.row_values(2)]
 rows=[s.row_values(i) for i in range(3,s.nrows) if str(s.cell_value(i,0)).startswith("TCGA")]
 n={"samples":len(rows),"primary_case_n":len({prefix(q[0]) for q in rows if q[1]=="Primary solid Tumor"}),
    "tumor_type_counts":Counter(q[1] for q in rows),
    "known_germline_columns":sorted(x.split()[0] for x in names if "Germline Mutation" in x)}
 for gene in ("SDHB","SDHD"):
  col=names.index(gene+" Germline Mutation")
  good=[q for q in rows if q[col] not in ("","NA","unknown",0)]
  n[gene]={"specimen_n":len(good),"case_n":len({prefix(q[0]) for q in good}),
           "primary_n":sum(q[1]=="Primary solid Tumor" for q in good)}
 return n

def matrix_types(p):
 with gzip.open(p,"rt") as f: keys=next(f).strip().split("\t")[1:]
 y=Counter(str(a).split("-")[3][:2] for a in keys)
 tumor=[a for a in keys if a.split("-")[3][:2]!="11"]
 return {"specimens":len(keys),"tissue_code_counts":y,"unique_case_prefixes_all":len(set(map(prefix,keys))),
         "unique_case_prefixes_non11":len(set(map(prefix,tumor))),"tumor_non11_samples":len(tumor)}

def yuan(paths):
 pdoc=paths["PUMCH.pdf"]
 page=lambda i:unicodedata.normalize("NFKC",subprocess.check_output(["pdftotext","-f",str(i),"-l",str(i),"-layout",pdoc,"-"]).decode())
 p1,p3,p4,p5=map(page,(1,3,4,5))
 assert "GSVA" in p3 and "Spearman" in p3 and "TPM" in p3 and "Tcm" in p4 and "Tcm" in p5
 n_ok=sorted(set.intersection(*[{n for n in range(3,400) if round_bound(r,p,n)} for g in PAIRS.values() for r,p in g.values()]))
 assert n_ok==[183,184]
 genotype=genomic(paths["Fishbein-variants-els.xls"])
 return {"spearman_exact_pairs_transcription":PAIRS,"exact_pairs_n":sum(map(len,PAIRS.values())),
         "shared_n_compatible_with_rounded_r_P_and_asymptotic_two_sided_t":n_ok,
         "pDC_r_reported_with_P_lt_001":PDC_R,
         "pDC_r_minimum_n_under_t_for_lt_001_including_rounding":{
          g:next(n for n in range(3,400) if corr_p(abs(r)+.0005,n)<.001) for g,r in PDC_R.items()},
         "pDC_r_with_germline_patient_denominators_fishbein_t_approx_P":{
          g:corr_p(abs(PDC_R[g]),genotype[g]["case_n"]) for g in ("SDHB","SDHD")},
         "Fishbein_S2":genotype,
         "public_expression_versions":{"legacy":matrix_types(paths["PCPG-legacy.gz"]),
                                       "STAR_TPM":matrix_types(paths["PCPG-starTPM.gz"])},
         "text_abst_neutrophil_SDHC":{"r":.149,"P":.043},
         "text_results_neutrophil_SDHC":{"r":.146,"P":.048},
         "SDHAF2_Tcm":{"printed_r":-.176,"table2_sign":"--","methods_sign_at_printed_r":"-"}}

def gpl(p,want):
 d={}
 with gzip.open(p,"rt",encoding="utf-8",errors="replace") as f:
  for l in f:
   if l.startswith("ID\t"):break
  sy=l.rstrip().split("\t").index("Gene symbol")
  for l in f:
   a=l.rstrip("\r\n").split("\t")
   if len(a)>sy and a[sy] in want:d[a[0]]=a[sy]
 return d

def series_exp(p,gs):
 with gzip.open(p,"rt",encoding="utf-8") as f:
  for l in f:
   if l.startswith("!series_matrix_table_begin"):break
  ids=next(csv.reader([next(f)],delimiter="\t"))[1:]
  vals={}
  for row in csv.reader(f,delimiter="\t"):
   if row and row[0] in gs:vals[row[0]]=np.array(row[1:],dtype=float)
 return ids,vals

def numpair(a,b):
 return {"sha_uncompressed_equal":sha(a,True)==sha(b,True),
         "sha_compressed_equal":sha(a,False)==sha(b,False)}
def sha(p,decomp=False):
 with (gzip.open(p,"rb") if decomp else p.open("rb")) as f:return hashlib.file_digest(f,"sha256").hexdigest()

def cel_compare(a, geo):
 s1,s2=geo[39716],geo[50442]
 look={k:d["raw"][0].replace("ftp://","https://") for sr in (s1,s2) for k,d in sr.items()}
 pair={}
 for k,v in s2.items():
  if sample_type(v)!="Normal":continue
  cc=re.search(r"(GSM\d+)_(GSM\d+)_",look[k])
  assert cc and cc[1]==k and sample_type(s1[cc[2]])=="Normal"
  pair[cc[2]]=k
 neg=[k for k in s2 if k not in pair.values()]
 assert len(pair)==8 and len(neg)==7
 need=set(pair)|set(pair.values())|set(neg)
 def get(k):
  u=look[k]; return k,stage(a.inputs/"cel"/u.rsplit("/",1)[1],u,a.offline)
 with ThreadPoolExecutor(max_workers=10) as e:fpaths=dict(e.map(get, sorted(need)))
 stats=[numpair(fpaths[x],fpaths[y]) for x,y in pair.items()]
 sig0={sha(fpaths[x],True) for x in pair}
 sig1={sha(fpaths[x],True) for x in neg}
 assert len(sig0)==8 and len(sig1)==7 and not(sig0&sig1)
 out={"raw_CEL_pairs":len(stats),"equal_decompressed_CEL_bytes":sum(x["sha_uncompressed_equal"] for x in stats),
      "equal_gzip_wrappers":sum(x["sha_compressed_equal"] for x in stats),
      "negative_control_new_tumors_n":len(neg),"negative_control_matches_against_eight_normal":len(sig0&sig1)}
 return out,pair

def zinfo(p):
 w=load_workbook(p,read_only=True,data_only=True)
 rv=list(w.active.values);w.close()
 h={k:i for i,k in enumerate(rv[1])}
 rows=rv[2:]
 assert len(rows)==735
 source={}
 for g in (39716,50442):
  rs=[r for r in rows if r[h["Dataset"]]==f"GSE{g}"]
  source[g]={"n":len(rs),"PCPG":Counter(r[h["PCPG"]] for r in rs),"Malignancy":Counter(r[h["Malignancy"]] for r in rs)}
 return {"n":len(rows),"pairs_of_series":source}

def agtr2(paths,geo,pairs):
 maps=gpl(paths["GPL6244.gz"],{"AGTR2"})
 ss={g:series_exp(paths[f"GSE{g}.gz"],maps) for g in (39716,50442)}
 def get(g,keys):
  ids,v=ss[g]
  return np.array([next(iter(v.values()))[ids.index(i)] for i in keys])
 a,b=list(pairs),list(pairs.values()); R1=get(39716,a);R2=get(50442,b)
 blocks={}
 for typ in ("pheochromocytoma","paraganglioma"):
  A=get(39716,[i for i,r in geo[39716].items() if sample_type(r).lower() in (typ,"pheo" if typ.startswith("pheo") else "pgl")])
  B=get(50442,[i for i,r in geo[50442].items() if sample_type(r).lower() in (typ,"pheo" if typ.startswith("pheo") else "pgl")])
  v=A.var(ddof=1)/len(A)+B.var(ddof=1)/len(B)+R1.var(ddof=1)/len(R1)+R2.var(ddof=1)/len(R2)
  C=np.cov(R1,R2,ddof=1)[0,1]/len(R1)
  blocks[typ]={"tumor_samples_n":[len(A),len(B)],"mean_expression_diff":[float(A.mean()-R1.mean()),float(B.mean()-R2.mean())],
               "pooled_equal_weight_diff":float((A.mean()-R1.mean()+B.mean()-R2.mean())/2),
               "naive_independent_se":float(np.sqrt(v)/2),"shared_control_se":float(np.sqrt(v+2*C)/2)}
 return {"GPL6244_probe":next(iter(maps)),"eight_shared_RMA_values_pearson":float(np.corrcoef(R1,R2)[0,1]),"contrasts":blocks}

def lin_fit(paths,geo):
 g=39716
 d=gpl(paths["GPL6244.gz"],{"KCNQ1","SCN2A"})
 ids,data=series_exp(paths[f"GSE{g}.gz"],d)
 keys=[k for k in ids if sample_type(geo[g][k])!="Normal"]
 src={}
 for k in keys:
  cl=[s for s in geo[g][k]["chars"] if s.startswith("tissue type: ")][-1]
  src[k]=cl.split(": ",1)[-1]
 mal={k for k,v in src.items() if v in ("malignant_metastases","extraadrenal_primary_malignant")}
 nonall=set(keys)-mal
 good={k for k in nonall if src[k].endswith("_benign")}
 scn=next(data[p] for p in d if d[p]=="SCN2A")
 kcn=next(data[p] for p in d if d[p]=="KCNQ1")
 def fit(tag, keep, y):
  x=np.column_stack((np.ones(len(keep)),kcn[keep],scn[keep]))
  obj=lambda v:float((np.logaddexp(0,x@v)-y*(x@v)).sum())
  g=lambda v:x.T@(expit(x@v)-y)
  sol=minimize(obj,np.zeros(3),jac=g,method="BFGS",options={"gtol":1e-9})
  assert np.linalg.norm(g(sol.x))<1e-4
  score=x@sol.x;n=int(y.sum());m=len(keep)-n
  return {"N":len(keep),"cases":n,"controls":m,
          "fit_auc_same_data":float((rankdata(score)[y==1].sum()-n*(n+1)/2)/(n*m)),
          "reconstructed_probe_coefs":[float(round(b,9)) for b in sol.x[1:]]}
 out={}
 for name,ctrl,case in [
  ("all_36_other_tumors_vs_nine_explicit_malignant",nonall,mal),
  ("22_labeled_benign_vs_nine_explicit_malignant",good,mal),
  ("only_explicit_primary_3_vs_22",good,{k for k in mal if src[k]!="malignant_metastases"}),
 ]:
  keep=[i for i,k in enumerate(ids) if k in ctrl or k in case]
  y=np.array([int(ids[i] in case) for i in keep])
  out[name]=fit(name,keep,y)
 r=ET.parse(paths["Lin.xml"])
 assert any("0.756" in txt(t) and "GSE39716" in txt(t) for t in r.iter("p"))
 return {"GSE39716_tumor_histology":Counter(sample_type(geo[g][k]) for k in keys),
         "GSE39716_malignant_histology":Counter(sample_type(geo[g][k]) for k in mal),
         "GSE39716_status_and_location_tags":Counter(src.values()),
         "published_Fig9C_AUC":.756,"fixed_two_gene_models_on_GPL6244_public_RMA":out,
         "GSE67066_sample_type":Counter(" | ".join(x for x in r["chars"] if x.startswith("tissue type:")) for r in geo[67066].values())}

def main():
 p=ArgumentParser();p.add_argument("--inputs",type=Path,default=Path("_source_ppgl"));p.add_argument("--offline",action="store_true");a=p.parse_args()
 paths={k:stage(a.inputs/k,u,a.offline) for k,u in SOURCES.items()}
 geo={g:read_geo(paths[f"GSE{g}.txt"]) for g in (39716,50442,67066)}
 cc, pairs=cel_compare(a,geo)
 cells=ET.parse(paths["Cells.xml"])
 tr=[txt(t) for t in cells.iter("tr") if any(g in txt(t) for g in ("GSE39716","GSE50442"))]
 assert len(tr)==4 and any("21 PHEO vs. 8 normal" in l for l in tr) and any("3 PHEO vs. 8 normal" in l for l in tr)
 out={"PUMCH":yuan(paths),"Cells":{"four_actual_table1_comparison_rows":tr,"normal_control_identity":cc,
                                 "AGTR2_diagnostic_SE_sensitivity":agtr2(paths,geo,pairs),
                                 "Zethoven_published_compendium_positive_control":zinfo(paths["Zethoven-data3.xlsx"])},
      "Lin":lin_fit(paths,geo),"source_integrity":{k:{"url":SOURCES[k],"bytes":p.stat().st_size,"sha256":sha(p)} for k,p in paths.items()}}
 print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
if __name__=="__main__":main()
