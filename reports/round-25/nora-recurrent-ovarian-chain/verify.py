#!/usr/bin/env python3
"""NORA clinical evidence audit: reproduce public denominators and check source anchors."""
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


def rounded_count(p,n):
    a=Decimal(str(p))
    return [k for k in range(n+1) if a-Decimal(".05") <= Decimal(100*k)/n < a+Decimal(".05")]


def analyze(doc):
    f,r,e,m,h = (doc[k] for k in ("flow","response","efficacy","media","economics"))
    n=f["randomized"]
    check(f["screened"]-f["not_randomized"]==sum(n)==265,"screen/random denominators")
    f_i=[a-b for a,b in zip(n,f["dose_fixed"])]
    check(sum(f_i)==f["dose_personalized_total"]==249 and sum(f["dose_fixed"])==16,"dosing protocol eras")
    n_300=f["personalized_300_either_arm"]
    n_200=f["personalized_200_either_arm"]
    check(n_200+n_300==sum(f_i),"200 and 300 mg or placebo allocation")
    compatible=[x for x in range(f_i[0]+1) if 0<=n_200-x<=f_i[1]]
    check(compatible[0]==152 and compatible[-1]==166,"bounds on active 200 mg without arm split")
    rate_200=100*n_200/sum(n)
    check(round(rate_200,1)==88.7 and m["reported_active_200_pct"]>round(100*compatible[-1]/n[0],1),
          "200 mg statement versus all-trial proportion and active-arm maximum")
    print("Flow (experimental/control)",n,"fixed",f["dose_fixed"],"personalized",f_i,
          f"assigned to 200 mg or placebo: {n_200}/{sum(n)} = {rate_200:.3f}%",
          "possible active 200mg counts",compatible[0],compatible[-1])
    def protocol_rule(w,p,t="official"):
        if t=="official": return 300 if w>=m["bodyweight_kg"] and p>=m["platelets_per_ul"] else 200
        return 300 if w>m["bodyweight_kg"] and p>m["platelets_per_ul"] else 200
    for w,p in ((77,150000),(77,151000),(78,150000),(78,151000),(76,160000)):
        print("DOSE threshold logic, illustration only",w,p,protocol_rule(w,p),protocol_rule(w,p,"press"))
    check(protocol_rule(77,150000)==300 and protocol_rule(77,150000,"press")==200,"threshold boundary")
    baseline=[a+b for a,b in zip(r["table_1_cr"],r["table_1_pr"])]
    forest=[a+b for a,b in zip(r["figure_3_cr_den"],r["figure_3_pr_den"])]
    events=[a+b for a,b in zip(r["figure_3_cr_events"],r["figure_3_pr_events"])]
    check(baseline==n and forest==[176,88] and events==r["figure_3_overall_events"],"response n / events")
    check([a-b for a,b in zip(n,forest)]==r["sgocr_stable_excluded"] and sum(r["sgocr_stable_excluded"])==1,
          "SGO confirms one excluded stable response case in this analysis")
    check(r["table_1_cr"]==r["final_table_1_cr"] and r["table_1_pr"]==r["final_table_1_pr"],"persistent Table 1")
    for k in ("other_partition_age","other_partition_brca","other_partition_penultimate"):
        check([sum(x) for x in zip(*r[k])]==n,k)
    print("Response CR/PR baseline",r["table_1_cr"],r["table_1_pr"],"forest numerators",r["figure_3_cr_events"],
          r["figure_3_pr_events"],"denominators",r["figure_3_cr_den"],r["figure_3_pr_den"],"forest sums",forest)
    ee=e["tfst_final"]["events"]
    any_later=e["final_any_subseq_therapy_after_discontinuation"]
    check(e["tfst_primary"]["event"]!=e["tfst_final"]["event"],"two published TFST definitions")
    print("TFST primary & final",e["tfst_primary"],e["tfst_final"],"over S2 counts",[a-b for a,b in zip(ee,any_later)],
          "differently defined fields; these differences are not individual death counts")
    for key,name,b in [("os_main_deaths","primary",sum(e["os_main_deaths"])),
                       ("os_interim_deaths_total","ad hoc",e["os_interim_deaths_total"]),
                       ("os_final_deaths","final",sum(e["os_final_deaths"]))]:
        print("OS",name,"events",b,"maturity %",round(100*b/sum(n),1))
    check([sum(v) for v in zip(e["os_final_deaths"],e["os_final_study_on"],e["os_final_lost"],
                               e["os_final_self_withdraw"],e["os_final_unblind_withdraw"])]==n,
          "OS status flow reconciles by initial randomized arms")
    check(e["os_main_nominal_p"]>.05,"contemporaneous primary cutoff OS nominal P")
    print("FIRST CUTOFF OS supplement S2C",e["os_main_hr"],"nominal P",e["os_main_nominal_p"])
    check(all(a[1]<1<a[2] for a in (e["os_main_hr"],e["os_interim_itt_hr"],e["os_interim_subseq_adjusted_hr"],e["os_final_itt_hr"],
                                   e["os_final_gbrcam_hr"],e["os_final_nongbrcam_hr"])),"descriptive OS interval bounds")
    for k,zz in (("final_subseq_parpi",n),("gbrcam_subseq_parpi",r["other_partition_brca"][0]),
                 ("nongbrcam_subseq_parpi",r["other_partition_brca"][1])):
        print("Subsequent PARPi coverage",k,e[k], [round(100*a/b,1) for a,b in zip(e[k],zz)])
    check([a+b for a,b in zip(e["gbrcam_subseq_parpi"],e["nongbrcam_subseq_parpi"])]==e["final_subseq_parpi"],"class-level counts are additive across BRCA groups")
    a,b=(date.fromisoformat(f[k]) for k in ("china_initial_approval","main_dco"))
    check((b-a).days==36,"approval and dated primary analysis belong to distinct steps")
    print("Initial market approval to primary data cutoff (days)",(b-a).days)
    pr=[round(h["simulations"]*v/100) for v in h["probabilistic_pct"]]
    check(pr==[3073,1174],"displayed probabilities mapped to equally weighted simulation outputs")
    print("Economic output percentages map to draws if one equal 10k per cohort",pr,
          "not patient outcome frequencies; WTP threshold",h["wtp"])
    for costs,icer,pair in zip(h["delta_cost"],h["icer"],h["display_ql_pairs"]):
        print("Economic ICER implied incremental QALY",round(costs/icer,5),"printed arm difference",round(pair[0]-pair[1],2))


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
        check(p["identificationModule"]["nctId"]=="NCT03705156",k+" registry ID")
        check(p["identificationModule"]["orgStudyIdInfo"]["id"]=="ZL-2306-001",k+" protocol ID")
        check(p["designModule"]["enrollmentInfo"]=={"count":265,"type":"ACTUAL"},k+" enrolment")
        zz=p["outcomesModule"]
        check(zz["primaryOutcomes"][0]["measure"]=="Progression-free survival (PFS)",k+" primary")
        tfst=next(v for v in zz["secondaryOutcomes"] if v["measure"].endswith("(TFST)"))
        anchors(k,tfst["description"],["when the first subsequent anti-tumor treatment starts"])
        check(any(x["measure"]=="Overall survival (OS)" for x in zz["secondaryOutcomes"]),k+" OS as secondary")
        print(k,"first public date",p["statusModule"]["studyFirstPostDateStruct"]["date"],"hasResults",d.get("hasResults"))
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
