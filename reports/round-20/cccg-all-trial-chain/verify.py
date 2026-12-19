#!/usr/bin/env python3
"""CCCG-ALL-2015 aggregate replication. Python stdlib; --sources needs pdftotext."""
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
from statistics import NormalDist
import subprocess
import sys
import time
import unicodedata
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def kb_upper(ctrl, omit):
    """Approximate U from two printed arm-wise 95% CI widths; assumes independence."""
    z = NormalDist().inv_cdf(.975)
    za = NormalDist().inv_cdf(.95)
    a, al, au = ctrl
    b, bl, bu = omit
    return a-b+za*math.hypot((au-al)/(2*z),(bu-bl)/(2*z))


def rounded_bin(x, dp):
    x = Decimal(str(x))
    h = Decimal("0.5") * Decimal(10) ** (-dp)
    return (x-h, x+h)   # conventional round-half-up, positive numbers


def x2_1_p(x):
    return math.erfc(math.sqrt(x/2))


def analyze(d):
    f=d["denominators"]["full"]
    check(f["entered"]-f["removed"]==f["analyzed"]==7640,"full cohort")
    print("FULL", f["entered"], "reference rows ->", f["analyzed"], "analyzed")
    v=d["denominators"]["vd"]
    check(v["registered"]-v["risk_misassignment_exclusions"]==v["evaluable"]==sum(v["evaluable_risk_counts"]),"VD eligibility")
    s=v["analysis_sets"]
    check(sum(s["ITT_low"])+sum(s["ITT_ihr"])==5054,"VD ITT")
    for g in ["low","ihr"]:
        check(sum(s["ITT_"+g])==sum(s["AT_"+g]),"VD arm totals "+g)
        print("VD",g,"ITT",s["ITT_"+g],"AT",s["AT_"+g])
    print("VD FLOW",v["registered"],"->",v["evaluable"],"-> 5054 randomized")
    t=d["denominators"]["tcf"]
    check(sum(t["pre_random_exclusion_counts"])==t["pre_random_exclusion"],"TCF3 exclusion reasons")
    check(t["qualified_genotype"]-t["pre_random_exclusion"]==sum(t["itt"])==sum(t["as_treated"])==263,"TCF3 totals")
    net=t["as_treated"][0]-t["itt"][0]
    switched=t["switched"]
    check((switched+net)%2==0,"TCF3 integer decomposition")
    b_to_a=(switched+net)//2
    a_to_b=switched-b_to_a
    check([a_to_b,b_to_a]==[2,29],"TCF3 directions")
    check(t["itt"][1]-b_to_a+a_to_b==t["as_treated"][1],"TCF3 B conservation")
    print(f"TCF3 switches A->B {a_to_b}/{t['itt'][0]} ({a_to_b/t['itt'][0]:.2%}); B->A {b_to_a}/{t['itt'][1]} ({b_to_a/t['itt'][1]:.2%})")

    n=d["noninferiority"]
    m=n["margin"]
    results={}
    for k,row in n["rows"].items():
        u=row.get("u")
        if "u_print" in row:
            l,h=rounded_bin(row["u_print"],row["u_decimals"])
            msg=f"print {row['u_print']:.2f} -> [{l}, {h})"
            if l<=Decimal(str(m))<h:
                msg+=" straddles strict boundary"
        else:
            msg=f"U={u:.3f} {'below' if u<m else 'at/above'} margin"
        if "ctrl" in row:
            up=kb_upper(row["ctrl"],row["omit"])
            results[k]=up
            msg+=f"; A-B={row['ctrl'][0]-row['omit'][0]:+.5f}, aggregate approximate U={up:.6f}"
            if u is not None:
                check((up<m)==(u<m),k+" sign around margin")
        print("EFS",k,msg)
    check(round(results["lancet_lrit"],3)==.024,"low-risk published control")
    check(round(results["lancet_ihrit_accepted_abstract"],3)==.055,"manuscript I/HR control")
    check(round(results["chinese_ihrit"],2)==.05 and results["chinese_ihrit"]<m,"Chinese plausible rounded reproduction")
    check(n["rows"]["tcf_itt"]["u"]>m>n["rows"]["tcf_at"]["u"],"TCF3 differs by analysis population")
    check(n["rows"]["lancet_ihrit"]["u"]>m and n["rows"]["lancet_ihrat"]["u"]>m,"Lancet I/HR both exceed")
    check(n["rows"]["lancet_ihrit"]["os_u"]<m and n["rows"]["tcf_itt"]["os_u"]<m,"separate endpoint positive controls")

    c=d["denominators"]["ph"]
    check(c["diagnosed"]-c["declined"]-c["died_before_treatment"]==sum(c["itt"])==189,"Ph+ enrollment")
    p=d["ph_check"]
    print("Ph+ FLOW",c["parent_then"],"->",c["diagnosed"],"->",c["itt"])
    for outcome in ["efs","os"]:
        j=p["jama_"+outcome]
        q=p["cn_"+outcome]
        print(f"Ph+ {outcome.upper()} differences, four vs five years from separately printed versions: {100*(j[0]-j[1]):+.1f} vs {100*(q[0]-q[1]):+.1f} pp")
    x=p["cn_efs_chisq"]
    l,h=rounded_bin(x,p["cn_efs_chisq_dp"])
    low,high=x2_1_p(float(h)),x2_1_p(float(l))
    a,b=rounded_bin(p["cn_efs_p"],3)
    check(high<float(a) or low>=float(b),"chi-square/P overlap")
    check(low>float(b),"chi-square values imply larger P at displayed precision")
    print(f"Ph+ Chinese five-year printed chi-square={x:.2f} -> asymptotic P={x2_1_p(x):.8f}; ordinary rounding range ({low:.8f}, {high:.8f}], vs printed {p['cn_efs_p']:.3f}")
    hr=p["blood_efs_hr"]
    l,h=p["blood_efs_hr_ci"]
    se=math.log(h/l)/(2*NormalDist().inv_cdf(.975))
    p_hr=math.erfc(math.log(hr)/se/math.sqrt(2))
    print(f"Ph+ Blood HR Wald P approximation={p_hr:.6f}; separate published log-rank P={p['jama_efs_logrank_p']:.3f}")
    check(round(p_hr,3)==p["blood_efs_hr_p"],"Ph+ HR CI positive control")


class HTMLText(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.blocks=[]
    def handle_data(self,data):
        self.blocks.append(data)


def normalize(text):
    text=unicodedata.normalize("NFKC",text).casefold().replace("\u00ad","")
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
    elif f=="xml":
        r=ET.fromstring(b)
        anchors(k," ".join(r.itertext()),s["anchors"])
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
        dois={canonical(s["doi"]) for s in d["sources"].values() if "doi" in s}
        with ThreadPoolExecutor(max_workers=3) as pool:
            for result in pool.map(lambda row:scan(row,dois),d["catalogs"].items()):
                print("CATALOG",*result)
    print("OK")


if __name__=="__main__":
    main()
