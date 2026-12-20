#!/usr/bin/env python3
"""Check original public source snapshots and principal transcription, offline by default."""
from argparse import ArgumentParser
from decimal import Decimal
from hashlib import sha256
from html import unescape
from pathlib import Path
import json
import re
import struct
import subprocess
import unicodedata
import urllib.request
import xml.etree.ElementTree as ET

HERE=Path(__file__).resolve().parent
I=json.loads((HERE/"inputs.json").read_text())
M=json.loads((HERE/"sources.json").read_text())
arg=ArgumentParser()
arg.add_argument("--cache",type=Path,default=HERE.parent/"raw")
arg.add_argument("--fetch",action="store_true",help="download missing public files from the stated source")
arg.add_argument("--allow-different-bytes",action="store_true",help="allow publisher layout changes; still assert content")
args=arg.parse_args()


def strip(s):
    return " ".join(unescape(re.sub(r"<[^>]*>", " ", s)).split())


def compact(s):
    return re.sub(r"\s+","",unicodedata.normalize("NFKC",s)).casefold()


def mentions(body, tokens):
    b=compact(body)
    for key in tokens:
        assert compact(key) in b, key
    return len(tokens)


def download(url):
    request=urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0 (evidence verification)"})
    with urllib.request.urlopen(request,timeout=30) as fp:
        return fp.read()


def obtain(item):
    name=item["file"]
    path=args.cache/name
    if not path.exists() and args.fetch:
        args.cache.mkdir(exist_ok=True,parents=True)
        if item["kind"] == "jama-png":
            parent=args.cache/"tariot-jama.html"
            if not parent.exists():parent.write_bytes(download(item["url"].split("#")[0]))
            s=parent.read_text(encoding="utf-8")
            m=re.search(r'class="view-large figure-table-link[^"]*" path-from-xml="' +
                        re.escape(item["anchor"]) + r'" href="([^"]+)"',s)
            assert m and "https://cdn.jamanetwork.com/" in m[1]
            body=download(unescape(m[1]))
        else:
            body=download(item["url"])
        path.write_bytes(body)
    return path,path.read_bytes()


def number2(score):
    return [Decimal(i.rstrip('.')) for i in re.findall(r"[0-9]*\.[0-9]+|[0-9]+\.*",score)]


def jama_table(text):
    start=text.index('id="yoa15021t2"')
    end=text.index('id="yoa15021t3"')
    content=text[start:end]
    cells=lambda s:[strip(p) for p in re.findall(r"<entry\b[^>]*>(.*?)</entry>",s,re.S)]
    rows=[cells(s) for s in re.findall(r"<row\b[^>]*>(.*?)</row>",content,re.S)]
    def gather(label):
        index=next(i for i,r in enumerate(rows) if r[0]==label)
        assert rows[index+1][0]=="No. of patients" and rows[index+2][0]=="Score"
        return rows[index+1][1:],rows[index+2][1:]
    assert rows[0][3:]==["12 Months","18 Months","24 Months"]
    assert rows[1]==["PLA","VAL"]*5
    v=I["valid"]
    n,mmse_scores=gather("MMSE total")
    assert list(map(int,n[4:6]))==v["table2_12mo_mmse_n"]
    n,_=gather("ADAS-cog total")
    assert list(map(int,n[4:6]))==v["table2_12mo_adas_cog_n"]
    names={"ADAS-cog":"ADAS-cog total","ADCS-ADL":"ADCS-ADL total",
           "CDR-SOB":"CDR-SOB","CMAI":"CMAI total","ADCS-CGIC":"ADCS-CGIC"}
    for key,label in names.items():
        n,score=gather(label)
        pair=[number2(x) for x in score[-2:]]
        declared=v["month24_endpoints"][key]
        assert list(map(int,n[-2:]))==declared["paper_n"]
        assert [x[0] for x in pair]==list(map(Decimal,declared["paper_mean"]))
        assert [x[1] for x in pair]==list(map(Decimal,declared["paper_sd"]))
    _,scores=gather("CMAI total")
    assert [number2(x)[0] for x in scores]==[Decimal(y) for p in v["table2_cmai"] for y in p]
    for label,k in [("Delusions, NPI","delusions"),("Agitation, NPI","agitation"),
                   ("Hallucinations, NPI","hallucinations")]:
        _,scores=gather(label)
        assert [number2(x)[0] for x in scores[:2]]==list(map(Decimal,v["table2_baseline_npi_domain_means"][k]))
    return {"month12_mmse_n":v["table2_12mo_mmse_n"],"month24_outcome_rows":len(names),
            "cmai_time_cells":10,"baseline_npi_cells":6}


def checked_reg(body):
    data=json.loads(body);v=I["valid"];p=data["protocolSection"];r=data["resultsSection"]
    assert p["identificationModule"]["nctId"]==v["trial_id"]
    dates=p["statusModule"]
    actual=[dates[k]["date"] for k in ("studyFirstPostDateStruct","resultsFirstPostDateStruct","lastUpdatePostDateStruct")]
    assert actual==["2003-10-31","2010-10-20","2014-09-25"]
    pe=p["eligibilityModule"]["eligibilityCriteria"]
    incl=pe.split("Exclusion Criteria:",1)[0]
    assert "Scores of greater than or equal to 1" in incl and "since onset of illness" in incl
    assert "all greater than or equal to 1" in incl
    o=r["outcomeMeasuresModule"]["outcomeMeasures"]
    lab=[]
    for i,q in enumerate(o):
        order={x["title"].lower():x["id"] for x in q["groups"]}
        ids=[order["placebo"],order["valproate"]]
        f=lambda k:[next(x[k] for x in q["classes"][0]["categories"][0]["measurements"] if x["groupId"]==g) for g in ids]
        dn=[int(next(x["value"] for x in q["denoms"][0]["counts"] if x["groupId"]==g)) for g in ids]
        assert q["timeFrame"]=="24 months"
        if i==0:
            assert "no cutoff score" in q["description"]
            assert list(map(int,f("value")))==v["primary_events_registry"]
            assert q["analyses"][0]["pValue"]==v["primary_p"]
            assert q["analyses"][0]["paramValue"]==v["primary_hazard_ratio_registry"]
            continue
        k=list(v["month24_endpoints"])[i-1]
        # inputs preserve actual registry result ordering.
        assert dn==v["month24_endpoints"][k]["registry_n"]
        assert list(map(Decimal,f("value")))==list(map(Decimal,v["month24_endpoints"][k]["registry_mean"]))
        assert list(map(Decimal,f("spread")))==list(map(Decimal,v["month24_endpoints"][k]["registry_sd"]))
        if k=="CMAI":
            assert "29 to 203" in q["description"] and "Community Version" in q["title"]
        lab.append(k)
    pf=r["participantFlowModule"]
    order={x["title"].lower():x["id"] for x in pf["groups"]}
    completed=next(m for m in pf["periods"][0]["milestones"] if m["type"]=="COMPLETED")
    assert [int(next(a["numSubjects"] for a in completed["achievements"] if a["groupId"]==order[k])) for k in v["order"]]==v["registry_month26_overall_completed"]
    return {"nct":v["trial_id"],"record_dates":actual,"tested_outcomes":lab,"figure1_month26_registry_match":True}


def validate(path,body,item):
    kind=item["kind"]
    if kind=="pdf":
        assert body.startswith(b"%PDF")
        out={}
        for page,keys in item["pages"].items():
            t=subprocess.run(["pdftotext","-layout","-f",page,"-l",page,str(path),"-"],capture_output=True,check=True).stdout.decode("utf-8")
            out[page]=mentions(t,keys)
        return {"pages_anchors":out}
    if kind=="jama-png":
        assert body.startswith(b"\x89PNG\r\n\x1a\n")
        dims=list(struct.unpack(">II",body[16:24]))
        assert dims==item["dimensions"]
        return {"png_wh":dims,"visual_location":item["anchor"]}
    if kind=="registry":
        return checked_reg(body)
    if kind=="nlm":
        allrec={z.findtext("MedlineCitation/PMID"):z for z in ET.fromstring(body).findall("PubmedArticle")}
        for pid,keys in item["records"].items():
            t=" ".join(allrec[pid].itertext())
            mentions(t,keys)
        assert [z.attrib["RefType"] for z in allrec["21917762"].findall("./MedlineCitation/CommentsCorrectionsList/CommentsCorrections")]==["CommentIn"]
        return {"tested_pmid":list(item["records"]),"mri_letter_relation":"CommentIn"}
    if kind=="crossref":
        d=json.loads(body)["message"];assert d["DOI"]==item["doi"]
        return {"doi":d["DOI"],"relation_keys":sorted(d.get("relation",{})),"update_to":len(d.get("update-to",[]))}
    text=body.decode("utf-8")
    r={"text_anchor_count":mentions(strip(text),item.get("anchors",[]))}
    if kind=="jama-html":
        r.update(jama_table(text))
    if kind=="bentham":
        a=strip(text)
        one=re.search(r"\[9\] ?Tariot PN, Schneider LS, Cummings J",a)
        two=re.search(r"\[14\] ?Tariot PN, Raman R, Jakimovich L",a)
        assert one and two
        r["references"]=[9,14]
    return r


out={}
for item in M["cached"]:
    path,body=obtain(item)
    raw=sha256(body).hexdigest()
    same=(len(body)==item["bytes"] and raw==item["sha256"])
    assert same or args.allow_different_bytes,(item["id"],"snapshot bytes")
    out[item["id"]]={"sha256":raw,"bytes":len(body),"same_snapshot":same,**validate(path,body,item)}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
