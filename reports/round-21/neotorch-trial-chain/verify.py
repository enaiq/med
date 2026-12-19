#!/usr/bin/env python3
"""Neotorch: reconstruct published aggregate denominators and version differences."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal
import hashlib
from html.parser import HTMLParser
import io
import json
import math
from pathlib import Path
import re
import struct
import subprocess
import sys
import time
import unicodedata
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def counts_at(pct, n):
    target=Decimal(str(pct))
    return [k for k in range(n+1) if target-Decimal("0.05") <= Decimal(100)*k/n < target+Decimal("0.05")]


def exact_ci(k,n,alpha=.05):
    def quantile(predicate):
        a,b=0.,1.
        for _ in range(55):
            m=(a+b)/2
            if predicate(m):
                b=m
            else:
                a=m
        return (a+b)/2
    def cdf(p,right):
        return math.fsum(math.comb(n,j)*p**j*(1-p)**(n-j) for j in range(right+1))
    lo=0. if k==0 else quantile(lambda p: cdf(p,k-1)<=1-alpha/2)
    hi=1. if k==n else quantile(lambda p: cdf(p,k)<=alpha/2)
    return [round(100*lo,1),round(100*hi,1)]


def analyze(d):
    i,f,c=d["interim"],d["final"],d["propagated"]
    a=i["analyzed_clinical_stage_iii"]
    check([x+y for x,y in zip(f["stage_ii"],f["stage_iii"])]==f["itt"],"final cohort rows")
    check(a==f["stage_iii"] and sum(a)+i["stage_ii_excluded"]==i["all_randomized_reported"]==sum(f["itt"]),"stage/total contrast")
    print("RANDOMIZED",f["itt"],"II",f["stage_ii"],"III interim and final",a)
    check(i["screened_as_reported"]-f["screened"]==19,"screening counts differ")
    print("SCREENING", i["screened_as_reported"],"vs",f["screened"],"(both separately report 501 randomized)")
    for nm,p in [("MPR",i["mpr_bp"]),("pCR",i["pcr_bp"])]:
        pcts=p["rates_pct_1dp"]
        ss=[counts_at(x,n) for x,n in zip(pcts,a)]
        fs=[counts_at(x,n) for x,n in zip(pcts,f["itt"])]
        check(ss==[[x] for x in p["n"]],nm+" reconstructed III")
        ci=[exact_ci(k,n) for k,n in zip(p["n"],a)]
        check(ci==p["cc_ci_pct"],nm+" Clopper–Pearson")
        print(nm,"III",ss,"CP",ci,"if final ITT denominators",fs)
        check(fs[0 if nm=="MPR" else 1]==[],nm+" impossible printed endpoint in one final arm")
        check(c["chongqing"][nm.lower()+"_pct"]==pcts,nm+" printed Chongqing matches interim")
    s=i["surgery"]
    check([counts_at(p,n) for p,n in zip(s["rate_randomized_pct"],a)]==[[x] for x in s["n"]],"surgery")
    nn=[counts_at(p,n) for p,n in zip(s["r0_in_surgical_pct"],s["n"])]
    check(nn==[[x] for x in s["r0"]],"R0 conditional denominators")
    check(c["consensus"]["efs_placebo_median"]==i["efs_irc"]["placebo_median"]!=i["efs_main"]["placebo_median"],"INV vs IRC identifiable")
    check(c["chongqing"]["printed_total"]==sum(f["itt"]) and c["chongqing"]["efs_hr"]==i["efs_main"]["hr"] and c["chongqing"]["efs_placebo_median"]==i["efs_main"]["placebo_median"],"downstream combines accrual total and interim EFS")
    print("SURGERY",s["n"],"of",a,"then R0",nn,"of",s["n"],"; placebo median INVESTIGATOR/IRC",i["efs_main"]["placebo_median"],i["efs_irc"]["placebo_median"])
    w=list(i["within_fig2_panel_b"].values())
    check([sum(x["risk_at_0"]) for x in w]==a,"Fig 2B within arms add up")
    check([x["risk_at_0"][0] for x in w]==i["mpr_bp"]["n"],"MPR responders cross-check")
    j=c["jtd"]
    check(j["cis"]==[x["ci"] for x in w] and [x["hr"] for x in w]==[.24,.22] and j["hrs"]==[.22,.22] and j["peer_same_pair"],"Fig 2B vs JTD intervals/points")
    print("FIG2B",[(q["hr"],q["ci"],q["risk_at_0"]) for q in w],"JTD",list(zip(j["hrs"],j["cis"])))
    print("CROSS-ARM conditional EFS HR without MPR / without pCR",i["across_arms_conditional"]["no_mpr_efs_hr"],i["across_arms_conditional"]["no_pcr_efs_hr"])
    o=i["os"]; sap=d["protocol"]["sap"]
    check(.05<o["strat_logrank_p"]<.0505 and round(o["strat_logrank_p"],3)==c["chongqing"]["os_p"],"OS original display vs exact threshold")
    check(o["unstrat_logrank_p"]>.05 and sap["nominal_interim_other_alpha"]<.05 and Decimal(str(sap["nominal_interim_other_alpha"]))+Decimal(str(sap["final_others_alpha"]))==Decimal("0.05"),"OS descriptive/gate")
    print("OS interim log-rank",o["strat_logrank_p"],"/",o["unstrat_logrank_p"],"; printed",o["printed_p"],"; nominal descriptive",sap["nominal_interim_other_alpha"])
    e=f["primary_efs"]; g=f["stage_iii_efs"]
    check(i["efs_main"]["events_total"]>=d["protocol"]["planned_event_triggers"]["iii_interim"],"interim event trigger")
    check(sum(e["n_events"])==223>=d["protocol"]["planned_event_triggers"]["itt_final"],"final event trigger")
    check([x-y for x,y in zip(e["n_events"],g["n_events"])]==[16,17],"II reconstructed EFS events")
    print("FINAL EFS: total",e["hr"],e["ci"],"III",g["hr"],g["ci"],"II",f["stage_ii_efs"]["hr"],f["stage_ii_efs"]["ci"],"events",sum(e["n_events"]))
    print("FINAL OS",f["secondary_os"]["hr"],f["secondary_os"]["ci"],f["secondary_os"]["p"])


class HTMLText(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.blocks=[]
    def handle_data(self,data):
        self.blocks.append(data)


def normalize(text):
    text=unicodedata.normalize("NFKC",text).casefold().replace("\u00ad","").translate(str.maketrans("‐‑–—−","-----"))
    text=re.sub(r"[-‐‑–—]\s*\n\s*(?=[a-z])","",text)
    text=text.replace("·",".").replace("∙",".")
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
    elif f=="image":
        check(b[:8]==b"\x89PNG\r\n\x1a\n" and list(struct.unpack(">II",b[16:24]))==s["pixels"],k+" PNG dimensions")
    elif f=="registry":
        p=json.loads(b)["protocolSection"]
        a=p["designModule"]
        m=a["designInfo"]["maskingInfo"]
        check(a["enrollmentInfo"]["count"]==501 and a["enrollmentInfo"]["type"]=="ACTUAL",k+" enrollment")
        check(m["masking"]=="QUADRUPLE" and m["maskingDescription"]=="No Masking",k+" conflicting structured/free-text masking fields")
    elif f=="nlm":
        r=ET.fromstring(b)
        available={}
        for a in r.findall(".//PubmedArticle"):
            rec=a.find("./MedlineCitation")
            pmid=rec.findtext("./PMID")
            available[pmid]=" ".join(rec.find("./Article").itertext())
        for pmid,a in s["records"].items():
            anchors(k+" "+pmid,available[pmid],a)
    else:
        doc=HTMLText()
        doc.feed(b.decode("utf-8"))
        anchors(k," ".join(doc.blocks),s["anchors"])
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
            for result in pool.map(verify_src,reqs):
                print("SOURCE",*result)
    if a.catalogs:
        dois={canonical(x) for s in d["sources"].values() for x in ([s["doi"]] if "doi" in s else [])+s.get("indexed_variants",[])}
        with ThreadPoolExecutor(max_workers=3) as pool:
            for result in pool.map(lambda row:scan(row,dois),d["catalogs"].items()):
                print("CATALOG",*result)
    print("OK")


if __name__=="__main__":
    main()
