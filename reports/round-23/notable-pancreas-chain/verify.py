#!/usr/bin/env python3
"""NOTABLE pancreatic cancer trial; repeat public model, population and reporting checks."""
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


def chisq_2x2(a,b,c,d):
    q=(a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return q, math.erfc(math.sqrt(q/2))


def reverse_wald(h,l,u):
    se=math.log(u/l)/(2*NormalDist().inv_cdf(.975))
    return math.erfc(abs(math.log(h))/se/math.sqrt(2))


def rounded_count(p,n):
    a=Decimal(str(p))
    return [k for k in range(n+1) if a-Decimal(".05") <= Decimal(100*k)/n < a+Decimal(".05")]


def analyze(doc):
    d,t,c,e=[doc[k] for k in ("design","trial","reported_chain","economics")]
    check(d["screened"]-d["pre_random_exclude"]==d["randomized"]==92,"screening flow")
    check(d["randomized"]-d["not_allocated"]==sum(d["treated_ss"])==90,"randomized vs treated")
    f=[s-m-h for s,m,h in zip(d["treated_ss"],d["not_wt"],d["not_pdac"])]
    check(f==d["fas"]==[41,41] and sum(d["deaths"])>=d["revised_trigger"],"FAS and event threshold")
    print("FLOW",d["screened"],d["randomized"],d["treated_ss"],f,"deaths",d["deaths"])
    print("DESIGN targets",d["planned_original"],d["planned_revised"],"ratios of medians only under exponential power model",d["original_assumed_os_median"][1]/d["original_assumed_os_median"][0],d["revised_assumed_os_median"][1]/d["revised_assumed_os_median"][0])
    o,p,ttp=t["os"],t["pfs"],t["ttp"]
    rm0=o["rmst"][1]/o["rmst"][0]
    dp=o["rmst"][0]-o["rmst"][1]
    check(round(rm0,2)==o["rmst_ratio_c_over_i"],"OS control/therapy RMST")
    check(round(dp,2)==6.91 and round(1-rm0,2)==o["jco_discussion_death_reduction_rmst"],"reported reinterpretation arithmetic")
    print(f"RMST control/treatment {rm0:.9f}, additive difference {dp:.2f} months; relative restricted-lost-time ratio {(o['tau']-o['rmst'][0])/(o['tau']-o['rmst'][1]):.6f}")
    for key in ("km_one_year","km_three_year"):
        a,b=o[key];rr=(1-a)/(1-b)
        print(f"RISK of death {key}: {1-a:.3f}/{1-b:.3f}, RR={rr:.6f}; absolute survival difference {a-b:.3f}")
    check(o["rmst_p"]<.05<o["logrank"],"distinct tests relative to nominal .05")
    print("OS Cox Wald proxy from rounded CI =",reverse_wald(o["hr"],*o["ci"]),"log-rank",o["logrank"],"RMST",o["rmst_p"])
    check(t["ttp"]["p_text_logrank"]!=t["ttp"]["p_table"] and min(t["ttp"][k] for k in ('p_text_logrank','p_table'))>.05,"TTP published difference")
    print("TTP",ttp["median"],"Table 2 P",ttp["p_table"],"text P",ttp["p_text_logrank"])
    tt=o["risk_months"]
    upper=[]
    for n,rr in zip(f,o["risk_rows"]):
        check(rr[0]==n and rr[-1]==0 and all(m>=v for m,v in zip(rr,rr[1:])),"risk entries")
        upper.append(sum(a*(t2-t1) for a,t1,t2 in zip(rr,tt,tt[1:]))/n)
    check(all(a<b for a,b in zip(upper,o["mean_followup_reported"])),"ordinary observed-time average differs from label")
    print("UPPER raw mean observed follow-up (monotone left Riemann)",upper,"reported label",o["mean_followup_reported"])
    r=t["orr"]
    check([rounded_count(pp,n) for pp,n in zip(r["pct"],f)]==[[k] for k in r["count"]],"ORR FAS reconcilable")
    print("ORR inferred count for FAS versus treated",r["count"],[rounded_count(pp,n) for pp,n in zip(r["pct"],d["treated_ss"])])
    a,b=t["dcr"]["count"]; f1,f0=f
    _,pv=chisq_2x2(a,f1-a,b,f0-b)
    check(round(pv,3)==t["dcr"]["p_table"],"DCR Pearson control")
    print("DCR",t["dcr"]["count"],"Pearson P",pv)
    check(c["nhsa23_unlabelled_pop"]==c["cancer_innovation_pps_os"][:2]!=o["median"],"early PPS cited under unlabelled outcomes")
    check(c["nhsa24_os"]==c["nhsa25_os"]==[o["hr"],c["asco_slide_os_p"]] and c["nhsa25_os"][1]!=o["logrank"],"same mixed OS pair in distinct years")
    check(c["nhsa24_pfs"]==c["nhsa25_pfs"] and round(c["nhsa25_pfs"][1],2)==p["logrank"] and c["nhsa25_pfs"][0]==p["hr"],"PFS positive match at printed precision")
    early=c["asco_os_label_est"]; l,u=c["asco_os_label_ci"]
    print(f"ASCO estimate {early:.2f} is arithmetic midpoint {(l+u)/2:.3f}; geometric midpoint {math.sqrt(l*u):.3f}; if log(treatment/control), inverse exp={math.exp(-early):.4f} [{math.exp(-u):.4f}, {math.exp(-l):.4f}] (conditional, not an original fitted result)")
    aa=e["costs_abstract"][0]-e["costs_abstract"][1]
    bb=e["costs_body"][0]-e["costs_body"][1]
    q1,q2=aa/e["icer_abstract"],bb/e["icer_body"]
    check(aa-bb==6316 and abs(q1-q2)<.00001 and round(q1,2)==round(q2,2)==1.11,"distinct costs but near-identical implied QALYs")
    print(f"ECON delta cost {aa} vs {bb}; ICER {e['icer_abstract']} vs {e['icer_body']}; implied delta QALY {q1:.9f} vs {q2:.9f}")
    nominal,low,hi=e["printed_drug_followup_cost_range"]
    print(f"ECON printed range high/baseline {hi/nominal:.5f}, 20% high would be {1.2*nominal:.2f}")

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
    elif f=="image":
        check(b[:3]==b"\xff\xd8\xff",k+" JPEG marker")
    elif f=="registry":
        doc=json.loads(b)
        p=doc["protocolSection"]
        check(p["designModule"]["enrollmentInfo"]=={"count":90,"type":"ACTUAL"},k+" enrollment")
        res=doc["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
        a=next(x for x in res if "Overall Survival" in x["title"])
        check([x["value"] for x in a["denoms"][0]["counts"]]==["41","41"],k+" FAS OS denominators")
        check([x["value"] for x in a["classes"][0]["categories"][0]["measurements"]]==["10.9","8.5"],k+" OS")
        check(p["outcomesModule"]["primaryOutcomes"][0]["timeFrame"]=="up to 3 years",k+" registry OS horizon")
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
