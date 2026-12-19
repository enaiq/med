#!/usr/bin/env python3
"""Independent risk-set sums from published clinical data, never print patient keys."""
import collections,csv,gzip,hashlib,json,sys,zipfile
from pathlib import Path
base=Path(sys.argv[1])
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def fields(n):
    a=collections.defaultdict(list)
    with gzip.open(base/(n+".matrix.gz"),"rt",encoding="utf-8-sig") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"):break
            if l.startswith("!Sample_"):
                parts=next(csv.reader([l],delimiter="\t"))
                a[parts[0]].append(parts[1:])
    return a
source=fields("GSE91061")
sourcepre={t.split("_")[0] for t in source["!Sample_title"][0] if t.split("_")[1]=="Pre"}
assert len(sourcepre)==51
with (base/"riaz-official-clinical.csv").open(encoding="utf-8-sig",newline="") as f:
    pre=[r for r in csv.DictReader(f) if r["PatientID"] in sourcepre]
assert len(pre)==len({v["PatientID"] for v in pre})==len(sourcepre)
oz={col:[float(r[col]) for r in pre] for col in ("OS","OSWK","PFSWK")}
assert max(abs(v/7-w) for v,w in zip(oz["OS"],oz["OSWK"]))<1e-6
riaz_ticks=list(range(0,169,24))
hr_ticks=[0,12,24,36]
raw=fields("GSE78220")
hugo=[]
for i,_ in enumerate(raw["!Sample_title"][0]):
    r=dict(v[i].split(": ",1) for v in raw["!Sample_characteristics_ch1"] if ": " in v[i])
    if r["overall survival (days)"]!="NA":
        hugo.append((r["biopsy time"],float(r["overall survival (days)"])))
def atrisk(y,x):
    return [sum(v>=t for v in y) for t in x]
rhigh=[18,16,11,9,9,2,2,0];rlow=[33,24,20,16,13,10,5,0]
hhigh=[8,3,1,0];hlow=[19,15,6,0]
with zipfile.ZipFile(base/"w-supp.docx") as f:
    figuredigest=hashlib.sha256(f.read("word/media/image6.tiff")).hexdigest()
r_tot=[a+b for a,b in zip(rhigh,rlow)]
r_weeks=atrisk(oz["OSWK"],riaz_ticks)
assert r_weeks==r_tot
h_tot=[a+b for a,b in zip(hhigh,hlow)]
h_30=atrisk([v/30 for _,v in hugo],hr_ticks)
assert h_tot==h_30
result={
 "source_file_sha256":{k:sha(base/k) for k in ("GSE91061.matrix.gz","GSE78220.matrix.gz","riaz-official-clinical.csv","w-supp.docx")},
 "S6_tiff_embedded_sha256":figuredigest,
 "riaz":{"axis_labels":riaz_ticks,"printed_high":rhigh,"printed_low":rlow,"printed_total":r_tot,
         "official_PRE_with_OS":len(pre),"OS_original_unit_weeks":r_weeks,
         "OS_days_converted_to_months_30_4375_days":atrisk([v/30.4375 for v in oz["OS"]],riaz_ticks),
         "OS_days_converted_to_months_30_days":atrisk([v/30 for v in oz["OS"]],riaz_ticks),
         "PFS_weeks_alternative":atrisk(oz["PFSWK"],riaz_ticks),
         "max_days":max(oz["OS"]),"max_weeks":max(oz["OSWK"]),
         "max_months_30_4375_days":max(oz["OS"])/30.4375},
 "hugo_control":{"axis_labels":hr_ticks,"printed_high":hhigh,"printed_low":hlow,"printed_total":h_tot,
         "n_official_with_observed_OS_days":len(hugo),"n_pre_with_observed_OS_days":sum(t=="pre-treatment" for t,_ in hugo),
         "days_as_months_in_30_day_units":h_30,"days_as_months_in_30_4375_day_units":atrisk([v/30.4375 for _,v in hugo],hr_ticks),
         "days_as_weeks_alternative":atrisk([v/7 for _,v in hugo],hr_ticks)}
 }
print(json.dumps(result,indent=2,sort_keys=True,allow_nan=False))
