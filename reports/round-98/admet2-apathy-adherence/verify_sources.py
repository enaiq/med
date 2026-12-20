#!/usr/bin/env python3
"""Verify public source identities and short extract anchors."""
import argparse
import hashlib
import html
import json
import re
import subprocess
import tarfile
import unicodedata
from pathlib import Path
import xml.etree.ElementTree as ET

p=argparse.ArgumentParser();p.add_argument("--cache",type=Path,required=True);args=p.parse_args()
here=Path(__file__).resolve().parent
manifest=json.loads((here/"sources.json").read_text());d=json.loads((here/"inputs.json").read_text())
out={"cached":[],"manual_public_sources":[x["id"] for x in manifest["manual_public_sources"]]}

def norm(sc):
    s=unicodedata.normalize("NFKC",html.unescape(sc))
    s=re.sub(r"[-–—−]","-",s).replace("’","'").replace("·",".")
    return re.sub(r"\s+","",s).lower()

def test(x,a,name):
    for y in a:
        if norm(y) not in norm(x):raise AssertionError((name,y))

for item in manifest["cached"]:
    path=args.cache/item["file"];b=path.read_bytes()
    sha=hashlib.sha256(b).hexdigest()
    assert sha==item["sha256"] and len(b)==item["bytes"],item["id"]
    k=item["kind"];an=0
    if k=="pdf":
        assert b.startswith(b"%PDF-")
        for page,checks in item["pages"].items():
            t=subprocess.check_output(["pdftotext","-layout","-f",page,"-l",page,str(path),"-"],text=True)
            test(t,checks,(item["id"],page));an+=len(checks)
    elif k=="nlm":
        node=ET.fromstring(b)
        pubs={z.findtext(".//PMID"):z for z in node}
        assert set(pubs)==set(item["records"])
        for pmid,checks in item["records"].items():
            x=" ".join("".join(e.itertext()) for e in pubs[pmid].findall(".//AbstractText"))
            test(x,checks,pmid);an+=len(checks)+1
    elif k=="registration":
        j=json.loads(b);a=j["protocolSection"];v=j["resultsSection"]
        assert a["identificationModule"]["nctId"]=="NCT02346201"
        assert a["statusModule"]["studyFirstPostDateStruct"]["date"]=="2015-01-26"
        assert a["statusModule"]["resultsFirstPostDateStruct"]["date"]=="2023-06-13"
        mm={o["type"]:[int(x["numSubjects"]) for x in o["achievements"]] for o in v["participantFlowModule"]["periods"][0]["milestones"]}
        assert mm["STARTED"]==d["randomized"] and mm["COMPLETED"]==d["completed_or_in_month6_ITT"]
        z=[o for o in v["outcomeMeasuresModule"]["outcomeMeasures"] if o["type"]=="PRIMARY"]
        assert len(z)==2
        assert all([int(y["value"]) for y in o["denoms"][0]["counts"]]==d["table2_and_registry_6m_observed"] for o in z)
        assert [float(y["value"]) for y in z[0]["classes"][0]["categories"][0]["measurements"]]==[s[0] for s in d["table2_NPI_change_raw_means_sd"]]
        assert [int(y["value"]) for y in z[1]["classes"][0]["categories"][0]["measurements"]]==[sum(s[:3]) for s in d["table2_CGIC_6m_categories"]]
        aa=v["adverseEventsModule"];eg=aa["eventGroups"]; ag=[k["id"] for k in eg]
        assert [x["seriousNumAffected"] for x in eg]==d["CTgov_2023_SAE_people_by_arm"]
        assert [x["otherNumAffected"] for x in eg]==d["CTgov_2023_other_AE_people_by_arm"]
        assert len(aa["seriousEvents"])==d["CTgov_2023_number_of_SAE_event_terms"]
        assert [sum(s.get("numEvents",0) for r in aa["seriousEvents"] for s in r["stats"] if s["groupId"]==i) for i in ag]==d["CTgov_2023_SAE_posted_event_mentions_by_arm"]
        an=14
    elif k=="archive":
        with tarfile.open(path,"r:gz") as tg:
            member=tg.getmember("Hmisc/R/popower.s")
            assert member.isfile() and member.size<30000
            s=tg.extractfile(member).read().decode()
        fun=s.split("print.popower")[0]
        test(fun,["function(p, odds.ratio, n","power <- pnorm","list(power=power, eff=eff, approx.se="],item["id"])
        an=3
    elif k=="html":
        raw=re.sub(r"</?[a-zA-Z][^>]*>"," ",b.decode("utf8",errors="replace"))
        test(raw,item["checks"],item["id"]);an=len(item["checks"])
    elif k=="crossref":
        c=json.loads(b)["message"]
        assert c["DOI"].lower()=="10.1001/jamaneurol.2021.3356"
        assert not any(c.get(k) for k in ("relation","update-to","updated-by"))
        an=4
    else:raise AssertionError(k)
    out["cached"].append({"id":item["id"],"sha256":sha,"bytes":len(b),"anchors_passed":an})
print(json.dumps(out,ensure_ascii=False,indent=2))
