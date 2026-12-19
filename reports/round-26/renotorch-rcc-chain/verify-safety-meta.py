#!/usr/bin/env python3
"""RENOTORCH follow-up: reverse the RevMan M-H/DL five-trial safety pools."""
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


from math import exp, log, sqrt, erfc


def pool(rows):
    es=[log((a/n)/(b/m)) for a,n,b,m in rows]
    v=[1/a+1/b-1/n-1/m for a,n,b,m in rows]
    w=[1/x for x in v]
    mh=log(sum(a*m/(n+m) for a,n,b,m in rows)/sum(b*n/(n+m) for a,n,b,m in rows))
    q=sum(wi*(ei-mh)**2 for wi,ei in zip(w,es))
    df=len(rows)-1
    tau=max(0,(q-df)/(sum(w)-sum(i*i for i in w)/sum(w)))
    wt=[1/(x+tau) for x in v]
    est=sum(a*b for a,b in zip(wt,es))/sum(wt)
    se=1/sqrt(sum(wt)); z=est/se
    return dict(total=[sum(x) for x in zip(*rows)], RR=exp(est), CI=[exp(est-1.959963984540054*se),exp(est+1.959963984540054*se)], P=erfc(abs(z)/sqrt(2)), I2=max(0,(q-df)/q), Q=q,tau=tau,weights=[100*x/sum(wt) for x in wt])


def analyze(d):
    check("RENOTORCH" not in d["published_study_order"],"excluded from safety pool")
    for k,total,rr,q in [("any",[1756,1799,1706,1788],[1.02,1.00,1.04],16.62),("high",[1272,1799,1131,1787],[1.12,1.04,1.20],10.04)]:
        x=pool(d[k]); a=[v[:] for v in d[k]]
        check(x["total"]==total and [round(b,2) for b in [x["RR"],*x["CI"]]]==rr and round(x["Q"],2)==q,"match Figure 5 "+k)
        a[-1]=d["alternate_keynote"][k]
        if k=="high": a[2][3]=d["eter_safety_n"][1]
        print(k,"Figure 5",x)
        print(k,"selected-source sensitivity",pool(a))
    k=d["keynote_orr"]
    check(round(100*k["count"]/k["itt"],1)==k["trial_pct"] and k["meta_pct"]!=k["trial_pct"],"KEYNOTE ORR table percentage")
    print("KEYNOTE ORR",k["count"],k["itt"],round(100*k["count"]/k["itt"],4))
    r=d["reno"]
    for k in ("meta_any","meta_high","trae_any","trae_high"):
        print("RENOTORCH",k,[round(a/b*100,3) for a,b in zip(r[k],r["safety_n"])])
    print("RENOTORCH exploratory OS deaths and share of approximate final target",sum(d["reno_os"]["deaths"]),sum(d["reno_os"]["deaths"])/d["reno_os"]["approx_final_target"])
    print("RENOTORCH duration of response original panel",d["reno_dor"])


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
        d=json.loads(b); p=d["protocolSection"]
        check(p["identificationModule"]["nctId"]=="NCT04394975",k+" registry ID")
        check(p["designModule"]["enrollmentInfo"]=={"count":421,"type":"ACTUAL"},k+" enrolment")
        status=p["statusModule"]
        check(status["studyFirstPostDateStruct"]["date"]=="2020-05-20",k+" first posting")
        check(status["startDateStruct"]["date"]=="2020-08-20",k+" actual start as registered")
        zz=p["outcomesModule"]
        check(zz["primaryOutcomes"][0]["measure"]=="PFS assessed by IRC per RECIST 1.1.",k+" primary")
        check(any(x["measure"]=="PFS assessed by investigators per RECIST 1.1;" for x in zz["secondaryOutcomes"]),k+" investigator PFS as secondary")
        check(any(x["measure"].startswith("OS assessed by investigators") for x in zz["secondaryOutcomes"]),k+" OS as secondary")
        ic=p["eligibilityModule"]["eligibilityCriteria"]
        anchors(k,ic,["clear cell component with or without sarcomatoid features","prior cytokine therapy was allowed","medium to high risk"])
        print(k,"first public date",status["studyFirstPostDateStruct"]["date"],"results module currently present",d.get("hasResults"))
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
    p.add_argument("--evidence",type=Path,default=Path(globals().get("__file__","verify.py")).with_name("safety-meta-evidence.json"))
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
