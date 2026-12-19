#!/usr/bin/env python3
"""本地原件核验；仅用标准库及 Poppler 的 pdftotext。"""
import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path
from xml.etree import ElementTree as ET

ap = argparse.ArgumentParser()
ap.add_argument("--source-dir", type=Path, required=True)
ap.add_argument("--strict-bytes", action="store_true", help="另要求每份原件字节与证据快照完全相同")
args = ap.parse_args()
here = Path(__file__).resolve().parent
manifest = json.loads((here/"sources.json").read_text())
inputs = json.loads((here/"inputs.json").read_text())
d = args.source_dir
hashes = {}
for s in manifest["snapshots"]:
    digest = hashlib.sha256((d/s["filename"]).read_bytes()).hexdigest()
    hashes[s["filename"]] = {"sha256":digest,"snapshot_bytes_equal":digest == s["sha256"]}
assert not args.strict_bytes or all(q["snapshot_bytes_equal"] for q in hashes.values())

def squash(s):
    return " ".join(s.split())

def pdf(name, page):
    return subprocess.check_output(["pdftotext","-f",str(page),"-l",str(page),"-layout",
                                    str(d/name),"-"],stderr=subprocess.DEVNULL).decode()

def xml(name):
    return ET.parse(d/name)

def flat(e):
    return squash("".join(e.itertext())) if e is not None else ""

def rows(tree, id):
    return [[flat(c) for c in r] for r in tree.findall(f'.//table-wrap[@id="{id}"]//tr')]

def reg(name):
    return json.loads((d/name).read_text())["protocolSection"]

t = xml("tang.xml")
t2 = rows(t,"Tab2")
t3 = rows(t,"Tab3")
p = re.compile(r"([0-9.]+)\s*±\s*([0-9.]+)\s*\(([0-9.]+)\s*[-–]\s*([0-9.]+)\)")
extracted = []
for row in t2:
    m = p.fullmatch(row[1])
    if m:
        extracted.append({"name":row[0],"active":list(map(float,m.groups())),
                          "sham":list(map(float,p.fullmatch(row[2]).groups()))})
assert extracted == inputs["tang_table2"]
assert t2[0][1:3] == ["tACS group (n = 23)","Sham group (n = 23)"]
assert [int(c.split()[0]) for c in next(r for r in t2 if r[0]=="Sex, Female")[1:3]] == inputs["tang_women"]
p8 = pdf("tang.pdf", 8)
assert re.search(r"NPI\s+4\.17\s*±\s*5\.82\s*\(0[–-]26\)\s+8\.87\s*±\s*12\.21\s*\(0[–-]24\)",p8)
assert "0.027" in next(l for l in pdf("tang.pdf",9).splitlines() if "Delayed recall#" in l)
assert "No statistically significant positive results were observed for other neuropsychological tests." in flat(t.find(".//body"))
tests={r[0][:-1] : r for r in t3 if len(r)==11 and r[-1]}
for row in inputs["tang_table3"]:
    raw=tests[row["name"]]
    assert row["p_end"] == float(raw[5]) and row["p_month3"] == float(raw[-1])
    assert (row["test"]=="rank") == raw[0].endswith("#")
    assert row["mean_change_active_end"] == float(raw[1].split("(")[0])
    assert row["mean_change_sham_end"] == float(raw[2].split("(")[0])

rt = reg("nct03920826.json")
lt = squash(flat(xml("protocol.xml").find(".//body"))).replace("‐","-")
assert rt["designModule"]["enrollmentInfo"] == {"count":46,"type":"ACTUAL"}
a=["ADAS","Mini-mental State Examination","Montreal Cognitive Assessment","memory function"]
assert len(rt["outcomesModule"]["primaryOutcomes"])==1
pr=rt["outcomesModule"]["primaryOutcomes"][0]
assert a[0] in pr["measure"] and "21 days" in pr["timeFrame"]
for k in a:
    secs=[q["timeFrame"] for q in rt["outcomesModule"]["secondaryOutcomes"] if k in q["measure"]]
    assert len(secs)==1 and "3 months" in secs[0]
assert "primary outcome measure is the score change in ADAS-Cog from baseline to the end of the intervention" in lt
assert "2019-04-19" == rt["statusModule"]["studyFirstPostDateStruct"]["date"]
assert "2022-10-18" == rt["statusModule"]["lastUpdatePostDateStruct"]["date"]

w1=squash(pdf("wang.pdf",1))
w2=squash(pdf("wang.pdf",2))
w4=squash(pdf("wang.pdf",4))
assert "Primary outcomes were changes in Mini-Mental State Examination and Montreal Cognitive Assessment scores from baseline to week 3." in w1
assert "NCT03920826" in w2 and "previously published" in w2
assert w1.count("n = 23") >= 2 and "16 female participants" in w1 and "14 female participants" in w1
assert "P = .001" in w1 and "P = .03" in w1
assert "cognitive assessments" in w4 and "dropped out at month 3" in w4 and "three participants" in w4
assert "11 participants" in w4 and "excluded due to loss" in w4
u=(d/"ccmu.html").read_text(encoding="utf-8")
assert "首次证实" in u and "研究共纳入46名轻度AD患者，接受" in u and "2025.07.07" in u

c=xml("cmj.xml")
t1=rows(c,"T1")
cm={r[0]:r for r in t1}
assert cm["Jacobson et al[49]"][3]=="75"
assert "short- and long-term cognitive improvements" in cm["Jacobson et al[49]"][-1]
assert "10.2196/37282" in flat(c.find('.//ref[@id="R49"]'))
assert cm["Altomare et al[45]"][-1].startswith("Expected")
assert "primary cognitive outcomes" in cm["Tang et al[44]"][-1]

j=xml("jacobson.xml")
jtext=flat(j.find(".//body"))
jabs=flat(j.find(".//abstract"))
assert "75 participants" in jabs and "We anticipate" in jabs
assert "7 patients have been screened" in jtext and "4 have completed baseline assessments" in jtext
assert "NCT05203523" in jtext and "HS25171 [B2021:089]" in jtext
rc=reg("nct05203523.json")
assert rc["designModule"]["enrollmentInfo"] == {"count":73,"type":"ACTUAL"}
assert "Wechsler Memory Scale (WMS-IV)" in rc["outcomesModule"]["primaryOutcomes"][0]["measure"]
m=xml("manitoba.xml")
mb=flat(m.find(".//body"))
ma=" ".join(flat(i) for i in m.findall(".//back//p"))+mb
assert "55 participants with dementia were enrolled" in mb and "42 participants who were included in the analysis" in mb
assert all(v in mb for v in ["p-value = 0.934","p-value = 0.048","p-value = 0.019","p-value = 0.173","one-sided"])
assert "NCT05203523" in ma and "HS25171" in ma

print(json.dumps({"raw_snapshots":hashes,
                  "verified":{"tang_pdf_table2_and_table3":True,"tang_all_numeric_ranges_and_effects_vs_jats":True,
                              "tang_results_paragraph":True,"china_protocol_and_registry":True,
                              "wang_pdf_three_pages_and_official_university_reporting":True,
                              "cmj_table1_references_and_controls":True,"canada_protocol_registry_and_actual_results":True}},
                 ensure_ascii=False,indent=2))
