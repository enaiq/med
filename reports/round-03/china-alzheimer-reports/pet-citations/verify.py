#!/usr/bin/env python3
"""Verify the two-year arithmetic offline or check the selected public documents.
Optional external-source modes need PyMuPDF: --refetch, or --source-dir DIRECTORY.
"""
from pathlib import Path
import argparse, hashlib, html, json, re
import xml.etree.ElementTree as ET
from urllib.request import Request, urlopen
from sys import stderr
HERE=Path(__file__).resolve().parent
FIELDS=json.loads((HERE/"fields.json").read_text(encoding="utf-8"))
def strip(s):
    return "".join(s.split()).lower()
def txt(elem):
    return " ".join(" ".join(elem.itertext()).split())
def check(label, value):
    if not value: raise AssertionError(label)
def check_sources(args):
    import fitz
    blobs={}
    for k,d in FIELDS["sources"].items():
        if args.source_dir:
            blob=(args.source_dir/k).read_bytes()
        else:
            with urlopen(Request(d["url"],headers={"User-Agent":"Mozilla/5.0 (academic citation check)"}),timeout=60) as r:blob=r.read()
        blobs[k]=blob
        h=hashlib.sha256(blob).hexdigest()
        print(k,h,"snapshot match" if h==d["sha256"] else "source changed: confirm version",file=stderr)
    for k,ref in [("ren2021rich.html",20),("wang2024rich.html",33)]:
        s=strip(html.unescape(re.sub(r"<[^>]*>"," ",blobs[k].decode("utf-8"))))
        check((k,"same cited DOI"),re.search(r"\["+str(ref)+r"\]chandra.{0,400}10\.1002/hbm\.24782",s))
        if ref==20:
            check((k,"diagnostic endpoint and ranges"),re.search(r"诊断ad.{0,12}80%[~～]100%.{0,12}66%[~～]96%\["+str(ref)+r"\]",s))
        else:
            check((k,"longitudinal endpoint and citation"),re.search(r"非痴呆受试者进展为ad.{0,18}95%.{1,12}<60%.{0,4}\["+str(ref)+r"\].{0,20}临床前ad",s))
    root=ET.fromstring(blobs["chandra.xml"]);t=root.find(".//table-wrap[@id='hbm24782-tbl-0005']")
    header=[txt(c) for c in t.findall(".//thead/tr")[0]]
    check("Chandra's two endpoints",header[-2:]==["Discriminating AD from healthy controls","Detecting AD‐related neuropathology"])
    amy=next([txt(c) for c in row] for row in t.findall(".//tbody/tr") if txt(row[0])=="Amyloid")
    check("Chandra's simultaneous diagnostic intervals",[re.findall(r"\d+(?:\.\d+)?",v) for v in amy[-2:]]==[["80","100","66","96"],["91","97.9","90","100"]])
    # Validate only links from paragraphs explicitly mentioning conversion from MCI, not references in isolation.
    cited={x.get("rid") for p in root.findall(".//body//p") if "conversion from MCI to AD" in txt(p) for x in p.findall(".//xref[@ref-type='ref']")}
    for pmid in ("23801168","24970906","29799984"):
        refs=[r.get("id") for r in root.findall(".//ref") if pmid in txt(r)]
        check(("progression references",pmid),len(refs)==1 and refs[0] in cited)
    cohorts={a.findtext("PMID"):strip(txt(a.find(".//Abstract"))) for a in ET.fromstring(blobs["key-cohorts.xml"]).findall(".//PubmedArticle/MedlineCitation")}
    check("enrolment",all(needle in cohorts[id] for id,needle in [("23801168","29patientswithmci"),("24970906","45mci"),("29799984","232patientswithamci")]))
    check("Ong two-year exposure and outcomes",all(k in cohorts["24970906"] for k in ["24(53%)mciwerefbb+","18(75%)fbb+progressedtoadcomparedwith2(9.5%)fbb-"]))
    ma=strip(" ".join(txt(a) for a in ET.fromstring(blobs["ma.xml"]).findall(".//abstract")))
    check("Ma comparator",all(k in ma for k in ["352patientswithmci","94.7%","57.2%","11c-pib-pet"]))
    with fitz.open(stream=blobs["applicant2025.pdf"],filetype="pdf") as pdf:
        check("applicant-labelled role","申报材料" in strip(pdf[0].get_text()))
        label=strip(pdf[1].get_text());check("explicitly reproduced limitation","预测痴呆症或其他神经系统疾病的进展情况" in label)
        for i in [6,7]:
            page=strip(pdf[i].get_text())
            excerpt=page.split("临床指南/诊疗规范推荐情况5",1)[1].split("临床指南/诊疗规范中",1)[0]
            check(("guideline field",i+1),"95%" in excerpt and "临床前ad" in excerpt and "特异" not in excerpt)
def main():
    p=argparse.ArgumentParser(description=__doc__);g=p.add_mutually_exclusive_group()
    g.add_argument("--source-dir",type=Path);g.add_argument("--refetch",action="store_true")
    args=p.parse_args()
    if args.source_dir or args.refetch: check_sources(args)
    x=FIELDS["documents"]["Ong2015_two_years"]
    pos=x["baseline_positive"];tp=x["progressed_in_positive"];fn=x["progressed_in_negative"]
    fp=pos-tp;tn=x["n"]-pos-fn
    print(json.dumps({"time_years":2,"n":x["n"],"TP":tp,"FN":fn,"FP":fp,"TN":tn,"sensitivity":tp/(tp+fn),"specificity":tn/(tn+fp)},indent=2))
if __name__=="__main__": main()
