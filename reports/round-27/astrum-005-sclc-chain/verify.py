#!/usr/bin/env python3
"""ASTRUM-005 clinical audit: risk sets, follow-up, source crosschecks and approximate interactions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal
from datetime import date
import hashlib
from html.parser import HTMLParser
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import time
import unicodedata
import xml.etree.ElementTree as ET
import zipfile
from urllib.request import Request, urlopen


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


from math import exp, log, hypot, sqrt, erfc


def rowtotal(pairs):
    return [sum(x) for x in zip(*pairs)]


def rr(x,y):
    a=log(x[0]/y[0])
    se=hypot(log(x[2]/x[1])/3.91992796908, log(y[2]/y[1])/3.91992796908)
    q=abs(a)/se
    return [exp(a),exp(a-1.95996398454*se),exp(a+1.95996398454*se),erfc(q/sqrt(2))]


def analyze(d):
    t,b,p=(d[k] for k in ("study","biomarker","s7_s8"))
    N=t["randomized"]
    check(t["screened"]-t["excluded"]==sum(N)==585,"screening flow")
    check(rowtotal([t["brain_metastasis"],t["brain_metastasis_no"]])==N,"brain mutually exclusive")
    for k in ("pdl1_strata","cps_strata"):
        check(rowtotal(t[k])==N,"mutually exclusive "+k)
    nl,nh,nu=map(sum,t["pdl1_strata"])
    check((nl,nh,nu)==(469,96,20),"TPS cohorts")
    check(p["pfs_hr_low"][2]<1<p["pfs_hr_high"][2] and p["pfs_hr_high"][0]<1,"TPS confidence exception in the high stratum")
    print("TPS low, high, unknown",nl,nh,nu)
    print("TPS PFS compare high to low",rr(p["pfs_hr_high"],p["pfs_hr_low"]))
    print("TPS OS compare high to low",rr(p["os_hr_high"],p["os_hr_low"]))
    print("Brain OS compare yes to no",rr(p["os_brain_yes"],p["os_brain_no"]))
    n=b["fig4_pfs_risk0"]
    check(n==b["fig4_os_risk0"]==b["s11_n"],"both panel risk sets equal the explicit response validation subsets")
    check([sum(n[:2]),sum(n[2:])]==[b["active_valid"],b["control_valid"]],"zero-time risk totals")
    check(b["train"]+b["active_valid"]+b["control_valid"]==168 and sum(n)==88,"published methods span 168, labelled risk sets 88")
    print("4A/4B at-risk, S11 validation order",n,"selection before split n",b["train"]+sum(n))
    print("S11 validation-only ORR raw % by four cells",[round(100*a/m,3) for a,m in zip(b["s11_confirmed_responders"],n)])
    for k in ("pfs_hr","os_hr"):
        z=rr(b[k]["high"],b[k]["low"]);check(z[1]<1<z[2],k+" rounded CI illustration")
        print("15-protein exploratory",k,"high/low HR ratio, Wald lower/upper, nominal p",z)
    j,u,f=(t[k] for k in ("interim","update","eos"))
    check(j["cutoff"]<t["idmc_meeting"]<t["sponsor_unblinding"]<u["cutoff"]<f["cutoff"]==t["study_completed"],
          "ordered interim steps and followup windows")
    check(t["first_public"]<t["first_enrollment"]<t["protocol_primary_switch"]<t["last_enrollment"]<j["cutoff"],
          "protocol chronology")
    check(j["os_events_total"]<sum(u["os_events"])<sum(f["os_events"]),"increasing available mortality events on repeated cutoffs")
    print("OS events over time",j["os_events_total"],sum(u["os_events"]),sum(f["os_events"]))
    print("Registered no-imaging main outcome; ordinary PFS/OS differences are retained.")
    diff=lambda p:round(p[0]-p[1],1)
    print("Two-year differences across locks, percentage points",diff(j["os_2y"]),diff(u["os_2y"]))
    check(diff(j["os_2y"])==35.2 and diff(u["os_2y"])==13.0,"two separate KM snapshots")
    check(u["figure2_risk0"]==N and sum(u["os_missing_month_arm"])==1,"OS at-risk labels and exception both published")
    print("Fig2 at risk at zero",u["figure2_risk0"],"footnoted missing death date",u["os_missing_month_arm"])


class HTMLText(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.blocks=[]
    def handle_data(self,data):
        self.blocks.append(data)


def normalize(text):
    text=unicodedata.normalize("NFKC",text).casefold().replace("\u00ad","").translate(str.maketrans("‐‑–—−","-----"))
    text=re.sub(r"[-‐‑–—]\s*\n\s*(?=[a-z])","",text)
    text=text.replace("·",".").replace("∙",".").replace("ﬁ","fi").replace("ﬂ","fl")
    return re.sub(r"\s+","",text)


def anchors(k,text,terms):
    s=normalize(text)
    for a in terms:
        check(normalize(a) in s,f"{k}: missing {a!r}")


def retrieve(url):
    headers={"User-Agent":"Mozilla/5.0"}
    for attempt in range(3):
        try:
            with urlopen(Request(url,headers=headers),timeout=13) as h:
                return h.read()
        except Exception:
            if attempt==2:
                raise
            time.sleep(.4+.4*attempt)


def digest(b):
    return hashlib.sha256(b).hexdigest()


def verify_src(row):
    k,s=row
    b=retrieve(s["url"])
    h=digest(b)
    if "sha256" in s:
        check(h==s["sha256"], k+" digest changed: "+h)
    f=s["kind"]
    if f=="pdf":
        for page,a in s["pageanchors"].items():
            text=subprocess.check_output(["pdftotext","-layout","-f",page,"-l",page,"-","-"],input=b).decode("utf8")
            anchors(k+" p"+page,text,a)
    elif f=="xml":
        anchors(k," ".join(ET.fromstring(b).itertext()),s["anchors"])
    elif f=="registry":
        doc=json.loads(b); r=doc["protocolSection"]
        check(r["identificationModule"]["nctId"]=="NCT04063163","trial registry ID")
        check(r["designModule"]["enrollmentInfo"]["count"]==585,"registry enrolment")
        check(r["statusModule"]["studyFirstPostDateStruct"]["date"]=="2019-08-21","first posting")
        check(r["statusModule"]["startDateStruct"]["date"]=="2019-09-12","start")
        check(r["statusModule"]["completionDateStruct"]["date"]=="2024-05-07","actual end")
        primary=r["outcomesModule"]["primaryOutcomes"][0]
        check(primary["measure"]=="OS" and "death regardless of causality" in primary["timeFrame"],"OS registry definition")
    elif f=="docx":
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            root=ET.fromstring(z.read("word/document.xml"))
            for asset, expected in s.get("media_sha256", {}).items():
                check(digest(z.read(asset))==expected,k+" embedded figure "+asset)
        anchors(k," ".join(" ".join(x.itertext()) for x in root.findall(".//{http://schemas.openxmlformats.org/wordprocessingml/2006/main}p")),s["anchors"])
    elif f=="html":
        text=HTMLText()
        text.feed(b.decode("utf-8"))
        anchors(k," ".join(text.blocks),s["anchors"])
    elif f!="binary":
        raise ValueError("unsupported source kind: "+f)
    return k,h


def canonical(x):
    return re.sub(r"^https?://(?:dx\.)?doi\.org/","",x.strip().lower())


def scan(row,dois):
    k,c=row
    b=retrieve(c["url"])
    r=list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
    check(digest(b)==c["sha256"] and len(r)==c["n"],k+" catalog version")
    hits=sorted({canonical(x[c["field"]]) for x in r}&dois)
    check(not hits,k+" catalog intersection changed")
    return k,len(r),hits


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true")
    p.add_argument("--catalogs",action="store_true")
    p.add_argument("--evidence",type=Path,default=Path(globals().get("__file__","verify.py")).with_name("evidence.json"))
    a=p.parse_args()
    d=json.load(sys.stdin) if str(a.evidence)=="-" else json.loads(a.evidence.read_text(encoding="utf8"))
    analyze(d)
    if a.sources:
        reqs=[(k,v) for k,v in d["sources"].items() if "url" in v]
        with ThreadPoolExecutor(max_workers=6) as pool:
            jobs={k:pool.submit(verify_src,(k,s)) for k,s in reqs}
            fails=[]
            for key,job in jobs.items():
                try: print("SOURCE",*job.result())
                except Exception as exc:
                    print("SOURCE ERROR",key,repr(exc)); fails.append(key)
            check(not fails,"verify anchors or source access: "+str(fails))
    if a.catalogs:
        dois={canonical(x) for s in d["sources"].values() for x in ([s["doi"]] if "doi" in s else [])+s.get("indexed_variants",[])}
        with ThreadPoolExecutor(max_workers=3) as pool:
            for result in pool.map(lambda row:scan(row,dois),d["catalogs"].items()):
                print("CATALOG",*result)
    print("OK")


if __name__=="__main__":
    main()
