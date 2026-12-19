#!/usr/bin/env python3
"""Check exact public source copies and trial/position-specific anchors."""
import argparse
import hashlib
import html
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

base=Path(__file__).resolve().parent

def normal(t):
    return " ".join(html.unescape(re.sub(r"</?[A-Za-z][^>]*>"," ",t)).split())

def check(name,txt,need):
    for word in need:
        if word not in txt:
            raise AssertionError(f"{name}: missing {word!r}")
    return True

def raw_check(f, pmid, needles, cache):
    pub=ET.parse(cache/f).find(".//result")
    if pub is None or pub.findtext("pmid","")!=pmid:
        raise AssertionError(f"{f}: PMID")
    return check(f,normal(pub.findtext("abstractText","")),needles)

def reg_status(raw, index, step, vals):
    group=raw["resultsSection"]["participantFlowModule"]["periods"][index]
    data=next(x["achievements"] for x in group["milestones"] if x["type"]==step)
    if [int(p["numSubjects"]) for p in data]!=vals:
        raise AssertionError((index,step,data))
    return True

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--cache",type=Path,required=True)
    args=ap.parse_args()
    cache=args.cache
    manifest=json.loads((base/"sources.json").read_text())
    digests={}
    for x in manifest["cached_sources"]:
        f=x["file"]
        sha=hashlib.sha256((cache/f).read_bytes()).hexdigest()
        if sha!=x["sha256"]:
            raise AssertionError(f"source variant: {f}")
        digests[f]=sha
    def pdf(f,p):
        txt=subprocess.check_output(["pdftotext","-f",str(p),"-l",str(p),"-layout",str(cache/f),"-"],text=True)
        return " ".join(txt.split())
    out={}
    out["CMA_2018_term_and_origin"]=check("CMA 2018",normal((cache/"cn-2018.html").read_text()),
                    ["10.1002/gps.1788","7.2%","23.1%","胃肠反应较小","10.1159/000340056","10.1111/cns.12158"])
    out["2025_print_p10_term"]=check("2025 p10",pdf("cn-2025.pdf",3),["胃肠反应较小","7.2%","23.1%","IDEAL"])
    out["2025_print_p15_ref_20_and_21"]=check("2025 refs",pdf("cn-2025.pdf",8),["[20] Winblad B","456-467","[21] Blesa R","S23-28"])
    out["IDEAL_original_nausea_vs_vomiting"]=raw_check("ideal-xml.xml","17380489",
                   ["Rates of nausea","7.2% and 23.1%","rates of vomiting were 6.2% and 17.0%","0.054"],cache)
    out["Blesa_same_trial_preference_not_new_randomization"]=raw_check("caregiver-nlm.xml","17646620",
                   ["prospective outcome of the IDEAL","1,059 caregivers","More than 70%"],cache)
    out["Chinese_original_noninferiority_and_GI"]=raw_check("china-nlm.xml","27012596",
                   ["noninferiority for ADAS-Cog was not established","248","253","-1.2; 1.5","15.8% vs. 28.7%"],cache)
    out["OPTIMA_p348_main_and_sensitivity"]=check("OPTIMA p348",pdf("optima-maint.pdf",8),
                   ["238 0.9 238 2.1","–1.3 (–2.5, 0.1)","0.035","–0.8 (–2.1, 0.5)","0.227","analysis of covariance model"])
    out["OPTIMA_p349_intervals_reference_for_visual_sign_check"]=check("OPTIMA p349",pdf("optima-maint.pdf",9),
                   ["Table 3.","TMT-B","–9.9, 13.1","–10.1, 11.8","–0.7, 1.2"])
    out["FDA_2012_OPTIMA_repeated_CI_and_P"]=check("FDA p101",pdf("fda-optima.pdf",101),
                   ["[DLSM of -1.3 (-2.5, 0.1) p=0.035]","p=0.027","p=0.227"])
    optima=json.loads((cache/"optima-reg.json").read_text())
    action=json.loads((cache/"action-reg.json").read_text())
    for j, nct, sid in ((optima,"NCT00506415","CENA713D2340"),(action,"NCT00948766","CENA713DUS44")):
        ident=j["protocolSection"]["identificationModule"]
        if ident["nctId"]!=nct or ident["orgStudyIdInfo"]["id"]!=sid:
            raise AssertionError(nct)
    out["OPTIMA_registration_DB_started"]=reg_status(optima,1,"STARTED",[0,286,280,0])
    out["OPTIMA_registration_DB_completed"]=reg_status(optima,1,"COMPLETED",[0,203,207,0])
    o=optima["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"][:2]
    expected=[([268,264],["4.9","4.1"]),([271,265],["-6.2","-4.4"])]
    for x,(nums,vals) in zip(o,expected):
        n=[int(a["value"]) for a in x["denoms"][0]["counts"]]
        y=[a["value"] for a in x["classes"][0]["categories"][0]["measurements"]]
        if n!=nums or y!=vals or x["type"]!="PRIMARY" or "Week 48" not in x["title"]:
            raise AssertionError((x["title"],n,y))
    out["OPTIMA_registry_48week_descriptive_both_endpoints"]=True
    out["ACTION_registration_core_started"]=reg_status(action,0,"STARTED",[356,360])
    out["ACTION_registration_core_completed"]=reg_status(action,0,"COMPLETED",[229,234])
    out["ACTION_registration_extension_started"]=reg_status(action,1,"STARTED",[397,0])
    out["ACTION_registration_extension_exposed"]=reg_status(action,1,"Exposed to Study Medication",[396,0])
    out["ACTION_author_summary"]=raw_check("action-nlm.xml","23924050",
                   ["716 were randomized","356","360","229","234"],cache)
    print(json.dumps({"hash_verified":digests,"content_anchors":out,
     "visual_only_corrections":["OPTIMA Table 3 correct positive signs +1.6 +0.8 +0.2 from print despite extracted extra minus", "OPTIMA Table 2 positive OC week24 CI upper confirmed from print", "2025 official text GI label and references"],
     "interactive_anchors":["IDEAL printed adverse-event Table 5 and Methods/Table 2/Discussion", "Zhang Chinese study predefined 1.25 noninferiority margin"]},
     ensure_ascii=False,sort_keys=True,indent=2))

if __name__=="__main__":
    main()
