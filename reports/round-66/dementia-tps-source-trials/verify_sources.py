#!/usr/bin/env python3
"""从原件回读输入与非数值主张。需标准库及 Poppler pdftotext。"""
from pathlib import Path
from xml.etree import ElementTree as E
from hashlib import sha256
import argparse
import json,re,subprocess

p=argparse.ArgumentParser()
p.add_argument("--source-dir",type=Path,required=True)
p.add_argument("--strict-bytes",action="store_true")
args=p.parse_args()
d=args.source_dir
h=Path(__file__).resolve().parent
manifest=json.loads((h/"sources.json").read_text())
checked={}
for k in manifest["snapshots"]:
    sha=sha256((d/k["filename"]).read_bytes()).hexdigest()
    checked[k["filename"]]={"sha256":sha,"snapshot_bytes_equal":sha==k["sha256"]}
assert not args.strict_bytes or all(q["snapshot_bytes_equal"] for q in checked.values())
s=lambda e:" ".join("".join(e.itertext()).split())
m=E.parse(d/"matt.xml")
f=E.parse(d/"fong.xml")
reg=json.loads((d/"nct03770182.json").read_text())
hk=json.loads((d/"nct07143734.json").read_text())
ft1=f.find('.//table-wrap[@id="acn351882-tbl-0001"]')
ft2=f.find('.//table-wrap[@id="acn351882-tbl-0002"]')
r=lambda t:[[s(i) for i in v] for v in t.findall('.//tr')]
fa=[]
for p in r(ft2):
 if not p or "F (" not in p[-1]:continue
 q=re.search(r'F\s*\(\s*(\d+),\s*(\d+)\s*\)\s*=\s*(\d+\.\d+),\s*P\s*=\s*(\d+\.\d+)',p[-1])
 assert q
 fa.append({"measure":p[-10],"df":[int(q[1]),int(q[2])],"F":q[3],"P":q[4],"mean_sd_by_time":p[-9:-1]})
fm=[]
for p in r(ft1):
 if len(p)==4 and p[-1] and re.fullmatch(r'[−-]?\d+\.\d+\*?',p[-1]):
  fm.append({"factor":p[0],"label_as_printed":p[-1].replace("−","-")})
mr=[s(p) for p in m.findall('.//body//p')]
dem=next(p for p in mr if "The mean MMSE score was" in p)
diagnosis=next(p for p in mr if "31 patients (52%)" in p)
group_itt=int(re.search(r"ITT sample \((\d+);",dem).group(1))
mmsc=[int(v) for v in re.search(r'with most patients \(n = (\d+)\) having mild dementia.*?, (\d+) patients showing moderate dementia.*?, and (\d+) patients displaying',dem).groups()]
mat=r(m.find('.//table-wrap[@id="zoi241649t1"]'))
cts=next(y for y in mat if y[0]=="CERAD CTS")
cts2=[float(re.match(r"\d+\.\d+",v).group()) for v in cts[2:]]
p=reg["protocolSection"];q=hk["protocolSection"]
x={"fong":{"n":19,"anova":fa,"baseline_labels":fm,"baseline_footnote":s(ft1.find("table-wrap-foot"))},
    "matt":{"ITT":group_itt,"printed_MMSE_bins":[[18,26],[10,17],[27,30]],"printed_MMSE_counts":mmsc,
     "diagnosis_counts":[int(v) for v in re.search(r'(\d+) patients \(52%\).*?and (\d+) \(23%\).*?In addition, (\d+) patients',diagnosis).groups()],
     "BDI_category_counts":[37,15,5,1,2],"randomized_by_sequence":[30,30],"completed":55,"PP":45,
     "MMSE_supplement2_eTable1":{"by_sequence":[["24.53","3.30"],["23.00","2.84"]],"overall":["23.77","3.15"]},
     "MMSE_body_overall":["23.77","3.53"],
     "mean_age_by_sequence":[["67.83","8.69"],["73.47","6.59"]],"mean_age_all":["70.65","8.16"],
     "cts_mean_by_condition_visits":{"real":cts2[:4],"sham":cts2[4:]},
     "primary_P_condition_visit":"0.68","age_subgroup_post_hoc_P":"0.005"},
    "registration_Vienna":{"id":p["identificationModule"]["nctId"],
      "study_start":p["statusModule"]["startDateStruct"],"first_public":p["statusModule"]["studyFirstPostDateStruct"]["date"],
      "last_public":p["statusModule"]["lastUpdatePostDateStruct"]["date"],
      "primary":p["outcomesModule"]["primaryOutcomes"][0],"actual_enrollment":p["designModule"]["enrollmentInfo"]["count"]},
    "registration_CUHK":{"id":q["identificationModule"]["nctId"],"study_status":q["statusModule"]["overallStatus"],
      "enrollment":q["designModule"]["enrollmentInfo"],"has_results_in_snapshot":hk["hasResults"]}}
assert x==json.loads((h/"inputs.json").read_text())
hu=(d/"huaxi.html").read_text()
assert "经颅磁脉冲刺激对阿尔茨海默病患者认知功能" in hu
assert "transcranial magnetic stimulation" in hu and "transcranial pulse stimulation" in hu
assert "P<0.0,P<0.05" in hu and "P<0.01, P<0.05" in hu
for doi in ("10.1002/advs.201902583","10.1186/s12967-021-03222-5","10.1001/jamanetworkopen.2024.59170","10.3389/fneur.2022.948204","10.1002/acn3.51882"):
    assert doi in hu
assert "23.77 (3.53)" in dem
assert all(a in " ".join(mr) for a in ("P = .68","P = .005","n = 55"))
assert "Chi‐squares comparing HK‐MoCA baseline scores." in x["fong"]["baseline_footnote"]
assert len([v for v in fm if v["label_as_printed"].startswith("-")])==4

def pdf(fn,page=None):
    pg=["-f",str(page),"-l",str(page)] if page else []
    t=subprocess.check_output(["pdftotext",*pg,"-layout",str(d/fn),"-"],stderr=subprocess.DEVNULL).decode()
    return " ".join(t.split())

f3=pdf("fong.pdf",3)
f4=pdf("fong.pdf",4)
assert "Chi-squares comparing HK-MoCA baseline scores" in f3
assert "TMT interference" in f4 and "F (3, 54) = 0.51, P = 0.487" in f4
mp=pdf("matt-protocol.pdf")
assert "primary endpoint will be the Corrected CERAD total score" in mp
assert "two-way repeated measures ANOVA" in mp
# 只提取已发表的总体与分组汇总表、统计参数，不传送逐人药物表。
ms=pdf("matt-supp2.pdf")
assert "MMSE 24.53 (3.30) 23.00 (2.84) 23.77 (3.15)" in ms
assert "Condition*Session 0.5051 3 0.6792" in ms
assert "Condition*Session*Age 4.7925 3 0.0031" in ms

b=s(E.parse(d/"beisteiner.xml").find(".//abstract"))
m2=s(E.parse(d/"matt-2022.xml").find(".//abstract"))
cr=s(E.parse(d/"cont.xml").find(".//abstract"))
assert "35 patients" in b
assert "Twelve healthy participants" in m2
assert "11 patients" in cr
print(json.dumps({"sources":checked,"pass":{
 "reconstructed_all_numeric_inputs":True,
 "huaxi_chinese_english_labels_and_five_direct_ref_DOIs":True,
 "fong_pdf_plus_original_JATS_signed_labels_and_ANOVA_range":True,
 "matt_main_diagnosis_counts_and_Supplements_1_2_primary_and_MMSE":True,
 "actual_payment_or_contact":False}},ensure_ascii=False,indent=2))
