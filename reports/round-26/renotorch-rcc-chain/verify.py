#!/usr/bin/env python3
"""RENOTORCH: recalculate public trial evidence and verify original publisher/registry anchors."""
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


def numbers(count,n):
    return [100*k/m for k,m in zip(count,n)]


def r1(values):
    return [float(Decimal(str(x)).quantize(Decimal("0.1"))) for x in values]


def bins(p, n):
    return [i for i in range(n+1) if r1([100*i/n])==[p]]


def subs(x,y):
    return [sum(t) for t in zip(x,y)]


def delta(x,y):
    return [round(a-b,3) for a,b in zip(x,y)]


def analyze(doc):
    r,j,s = (doc[k] for k in ("reno","jav","safety"))
    n=r["randomized"]
    check(subs(r["imdc_intermediate"],r["imdc_poor"])==n,"RENOTORCH IMDC cells")
    check([x-y for x,y in zip(n,r["treated"])]==[2,1],"RENOTORCH ITT and safety denominators")
    check(r["treated"]==s["reno_denom"],"RENOTORCH shared safety denominator")
    check(sum(n)==421 and r["screened"]-sum(n)==200,"RENOTORCH flow")
    print("RENOTORCH 621 screened, randomized and treated",n,r["treated"])
    for a in ("irc","inv"):
        check(subs(*r[a+"_imdc_orr"])==r[a+"_orr"],a+" pooled response")
        print("RENOTORCH",a,"ORR",r[a+"_orr"],r1(numbers(r[a+"_orr"],n)))
    print("RENOTORCH PFS events",r["irc_pfs_events"],"fraction of planned final events",round(sum(r["irc_pfs_events"])/r["planned_pfs_final_events"],4))
    print("PFS by adjudication: IRC/investigator HR",r["irc_pfs_hr"],r["investigator_pfs_hr"])
    check(subs(j["ia3_intermediate"],j["ia3_poor"])==j["ia3_pooled"],"JAVELIN baseline IMDC")
    check(j["experimental_actual"][0]==j["experimental_in_commentary"][0] and j["experimental_actual"][1]!=j["experimental_in_commentary"][1],"JAVELIN regimen mismatch")
    check(j["commentary_pfs_tuple"]==[j["ia3_pooled_pfs"]["median"][0],j["ia3_pooled_os"]["hr"]],"cross-endpoint numeric tuple")
    check(j["commentary_pfs_tuple"][1]!=j["ia3_pooled_pfs"]["hr"],"JAVELIN PFS HR distinct")
    print("JAVELIN same subgroup:",j["ia3_pooled"],"PFS",j["ia3_pooled_pfs"],"OS",j["ia3_pooled_os"],"review tuple",j["commentary_pfs_tuple"])
    denR,denK=s["reno_denom"],s["keynote_denom"]
    rr={k:numbers(v,denR) for k,v in s["reno_counts"].items()}
    kk={k:numbers(v,denK) for k,v in s["keynote_counts"].items()}
    for tag,data,den in (("RENOTORCH",rr,denR),("KEYNOTE-426",kk,denK)):
        for k,v in data.items():
            print(tag,k,r1(v),"matching integer numerator candidates",[bins(p,n) for p,n in zip(r1(v),den)])
    for k,v in s["commentary_reno_display"].items():
        check(v==r1(rr[k]),"S4 review all-cause row "+k)
    for k,v in s["commentary_keynote_display"].items():
        check(v==r1(kk[k]),"KEYNOTE review related row "+k)
    check(rr["interrupt_all"]!=rr["discontinue_all"],"interruption vs study treatment discontinuation")
    g0=delta(rr["grade_ge3_all"],kk["grade_ge3_related"])
    g1=delta(rr["grade_ge3_related"],kk["grade_ge3_related"])
    check(all(x>0 for x in g0) and all(i<0 for i in g1),"both severe AE comparisons reverse after attribution aligns")
    print("RENOTORCH minus KEYNOTE in percentage points; mixed -> matching related rows")
    print("Severe",g0,g1)
    print("Serious",delta(rr["serious_all"],kk["serious_related"]),delta(rr["serious_related"],kk["serious_related"]))
    check(r1(rr["fatal_related"])==s["esmo_1882o_unqualified_fatal"] and r1(rr["fatal_all"])!=s["esmo_1882o_unqualified_fatal"],"fatal AE attribution in ESMO abstract")
    print("ESMO unqualified 'fatal AEs'",s["esmo_1882o_unqualified_fatal"],"matches related row and differs from all TEAEs",r1(rr["fatal_all"]))
    print("IRC PFS figures by source (HR, P, 12-mo experimental rate):",
          [r["esmo_1882o_pfs_hr"],r["esmo_1882o_pfs_p"],r["esmo_1882o_12mo"][0]],"vs",
          [r["irc_pfs_hr"],r["irc_pfs_p"],r["irc_pfs_12mo"][0]])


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
    else:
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
