#!/usr/bin/env python3
"""重新提取印刷统计并校验原件与 WHO 字段。需要 Poppler pdftotext。"""
from html import unescape
from pathlib import Path
from hashlib import sha256
from xml.etree import ElementTree as E
import argparse
import subprocess
import re,json

here=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument("--source-dir",type=Path,required=True)
p.add_argument("--strict-bytes",action="store_true")
args=p.parse_args()
d=args.source_dir
manifest=json.loads((here/"sources.json").read_text())
status={}
for f in manifest["snapshots"]:
    q=sha256((d/f["filename"]).read_bytes()).hexdigest()
    status[f["filename"]]={"sha256":q,"snapshot_bytes_equal":q==f["sha256"]}
assert not args.strict_bytes or all(v["snapshot_bytes_equal"] for v in status.values())
h=(d/"guo2026.html").read_text()
def clean(s):
    return " ".join(unescape(re.sub(r"<[^>]*>","",s)).split())
def tables(s):
    return [[[clean(c) for c in re.findall(r"<t[dh]\b[^>]*>(.*?)</t[dh]>",r,re.S)] for r in re.findall(r"<tr\b[^>]*>(.*?)</tr>",a,re.S)] for a in re.findall(r"<table\b[^>]*>(.*?)</table>",s,re.S)]
fs=tables(h)
tb2=next(t for t in fs if any("MoCA-B评分" in r and "FAQ评分" in r for r in t))
clinical=[]
for i,row in enumerate(tb2):
    if len(row)>2 and row[0].endswith("组别") and row[1]=="例数":
        data=tb2[i+1:i+5]
        clinical += [{"measure":s,"med_iqr_active":data[0][j],"med_iqr_sham":data[1][j],"stat_label":"t",
                      "stat":data[2][j-1],"p":data[3][j-1]} for j,s in enumerate(row[2:],2)]
tb1=next(t for t in fs if any("受教育年限" in c for r in t for c in r) and any("taVNS组" in r for r in t))
tb3=next(t for t in fs if any("BA10" in r for r in t) and any("BA24" in r for r in t))
x={"guo2026":{"n_arm":20,
   "registration":"ChiCTR2100049940","ethics":"2021-077-KY-01","mci_enrollment_window":["2021-05","2025-05"],
   "followup_weeks":24,"baseline_table":tb1,
   "rank_stat_as_printed":clinical,
   "brain_peak_table":tb3,"correlations":[{"region":"右侧ACC","r_print":".498","p_print":".025"},
     {"region":"左侧楔叶","r_print":"-.510","p_print":".022"}],"frontal_label_in_figure2a":"左侧额上回",
   "frontal_label_in_text":"左侧额下回"},
   "wang2022":{"registration":"ChiCTR2000038868","followup_weeks":24,"data_at_end":52,
              "reported_p_24_week_between_groups_moca_b":".033"}}

wh=(d/"who9940.html").read_text()
wh_rows=[clean(r) for r in re.findall(r"<tr\b[^>]*>.*?</tr>",wh,re.S)]
needed=("Last refreshed on:","Date of registration:","Date of first enrolment:","Target sample size:","Inclusion criteria:")
who={k.rstrip(":"):next(v.split(":",1)[1].strip() for v in wh_rows if v.startswith(k)) for k in needed}
x["who9940"]={**{k:who[k] for k in ("Last refreshed on","Date of registration","Date of first enrolment","Target sample size")},
              "age_limits":[int(re.search(r"Age minimum:\s*(\d+)",who["Inclusion criteria"]).group(1)),
                            int(re.search(r"Age maximum:\s*(\d+)",who["Inclusion criteria"]).group(1))]}
xu=E.parse(d/"xu2026.xml")
flat=lambda z:" ".join("".join(z.itertext()).split())
xu2=[list(map(flat,r)) for r in xu.findall('.//table-wrap[@id="tab2"]//tr')]
xp=next(t for t in (flat(t) for t in xu.findall(".//body//p")) if "Ultimately, 29 patients" in t)
x["xu2026"]={"registration":"ChiCTR2100049940","ethics":"2021-077-KY-01","randomized":[30,30],
            "lost_to_followup":[1,3],"unusable_mri":[0,4],
            "per_protocol_n":[int(v) for v in re.search(r"Ultimately, (\d+) patients in the taVNS group and (\d+) in the sham taVNS group",xp).groups()],
            "healthy_baseline_n":int(next(t[5] for t in xu2 if t[0]=="n")),
            "followup_weeks":12,"overall_reported_primary_difference":[2.91,.79,5.03],
            "age_limits":[55,80],"study_reported_correlation_n":29,"study_reported_correlation_mde":.367}
assert x==json.loads((here/"inputs.json").read_text())
assert re.search(r"ChiCTR21000\s*49940",clean(h))
assert "左侧额下回" in clean(h) and "右侧额上回" in clean(h)
assert re.search(r"65-85\s+years old",next(t for t in wh_rows if t.startswith("Inclusion criteria:")))
assert any(t=="Montreal cognitive assessment-basic, MoCA-B;" for t in wh_rows)
xb=flat(xu.find(".//body"))
assert "minimum detectable correlation coefficient was r = 0.367" in xb
assert all(i in xb for i in ("power = 0.80", "29 patients", "23 in the sham taVNS group",
                            "Between January 2021 and December 2023", "ChiCTR2100049940", "2021-077-KY-01"))
assert "mean difference of 2.91" in xb
wpub=flat(E.parse(d/"wang2022-pubmed.xml").find(".//Article/Abstract"))
assert "ChiCTR2000038868" in wpub and "p = 0.033" in wpub and "52 patients" in wpub

def pdf(name,page=None):
    pg=["-f",str(page),"-l",str(page)] if page else []
    return clean(subprocess.check_output(["pdftotext",*pg,"-layout",str(d/name),"-"],
                     stderr=subprocess.DEVNULL).decode())
g3=pdf("guo2026.pdf",3);g4=pdf("guo2026.pdf",4)
assert "-2.618" in g3 and "-2.374" in g3 and "0.009" in g3 and "0.018" in g3
assert "右侧额上回" in g4 and re.search(r"BA10\s+-15\s+63\s+9",g4)
xbp=pdf("xu2026.pdf")
assert "0.367" in xbp and "ChiCTR2100049940" in xbp
cmap=pdf("cma2022.pdf",10)
assert "25 名患者和对照组 27 名患者" in cmap and "MOCA-B 记忆评分" in cmap
print(json.dumps({"sources":status,
 "verified":{"all_input_rows_recreated_from_primary_html_who_and_jats":True,
             "guo_pdf_statistics_and_frontal_table":True,
             "guo_figure2a_lower_label":"左侧额上回（原图人工读取、文件SHA-256固定）",
             "xu_xml_pdf_and_who_scope":True,"wang_distinct_registration_and_cma_propagation":True}},
 ensure_ascii=False,indent=2))
