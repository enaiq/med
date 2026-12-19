#!/usr/bin/env python3
"""POUT and domestic UTUC evidence chain: reproduce public aggregate checks."""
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


def chisq_2x2(m):
    n=sum(sum(r) for r in m)
    a,b=m[0];c,d=m[1]
    q=n*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return q, math.erfc(math.sqrt(q/2))


def rounded_pct(k,n):
    return Decimal(100*k/n).quantize(Decimal(".1"))


def wald(h,l,u):
    z=NormalDist().inv_cdf(.975)
    se=math.log(u/l)/(2*z)
    return math.erfc(abs(math.log(h))/se/math.sqrt(2))


def approx_interact(x,y):
    a,al,au=x;b,bl,bu=y
    z=NormalDist().inv_cdf(.975)
    se=math.hypot(math.log(au/al),math.log(bu/bl))/(2*z)
    v=math.log(b/a)
    return math.exp(v),math.exp(v-z*se),math.exp(v+z*se),math.erfc(abs(v)/se/math.sqrt(2))


def analyze(d):
    c,p=d["domestic"],d["pout"]
    assert c["ward_procedures"]==468 and sum(c["analytic_n"])==398
    counts={}
    discord=[]
    for t in ("os","css","bladder"):
        n=0
        for r in c[t]:
            for label in ("univ","multi"):
                if label not in r:
                    continue
                pv,h,l,u=r[label]
                n+=1
                # Truth values within independent rounding bins for all three displayed numbers.
                center=(math.sqrt((l-.0005)*(u-.0005)),math.sqrt((l+.0005)*(u+.0005)))
                inside=l<=h<=u
                compatible=h+.0005>=center[0] and h-.0005<=center[1]
                if not inside or not compatible:
                    discord.append((t,r["name"],label))
                    check(not inside and not compatible,"both interval and center contradictions")
                    m=math.sqrt(l*u)
                    q=1/(l*u)
                    check(abs(q-h)<.0005,"reciprocal-squared center reproduces HR")
                    check(not 1/u<=h<=1/l,"simple reciprocal doesn't fix interval")
                    check(1/u**2<=h<=1/l**2,"squared reciprocal compatibility")
                    wp=wald(m,l,u)
                    check(wp<.001 if "＜" in pv else round(wp,3)==float(pv),"p reconstructed from the printed original interval")
                    print(f"COX {t} {r['name']} HR {h:.3f} outside [{l:.3f}, {u:.3f}]; center {m:.6f}; reciprocal interval [{1/u:.6f}, {1/l:.6f}]; reciprocal-squared center {q:.6f}, CI [{1/u**2:.6f}, {1/l**2:.6f}]; CI-derived Wald P={wp:.7f}")
        counts[t]=n
    check(discord==[("os","性别","univ"),("os","即刻辅助化疗","univ")],"expected scope of center inconsistency")
    print("COX table estimate counts (OS, CSS, bladder):",counts)
    mismatches=[];large=[]
    for r in c["tox"]:
        for grade,(n,printed) in enumerate(r["values"],1):
            correct=rounded_pct(n,c["analytic_n"][0])
            if correct!=Decimal(str(printed)):
                mismatches.append((r["name"],grade,n,printed,correct))
                if abs(Decimal(str(printed))-correct)>1:
                    possible=[b for b in range(n,1001) if rounded_pct(n,b)==Decimal(str(printed))]
                    check(not possible,"alternate simple integer denominator")
                    large.append((r["name"],grade,n,printed,str(correct)))
    check(large==[("粒细胞下降",2,5,47.6,"4.8"),("粒细胞下降",3,5,47.6,"4.8"),("血尿",1,5,47.6,"4.8"),("静脉炎",1,5,47.6,"4.8")],"large toxicity cells")
    print("TOXICITY large cells",large,"; additional differences at displayed precision",len(mismatches)-len(large))
    plus,minus=c["nodal_plus"],c["nodal_minus"]
    confirm=[rounded_pct(k,n) for k,n in zip(plus,c["analytic_n"])]
    check(confirm==[Decimal("46.7"),Decimal("26.6")] and rounded_pct(plus[1],sum(c["analytic_n"]))==Decimal("19.6"),"baseline denominator fingerprint")
    stat,cp=chisq_2x2([plus,minus])
    check(round(stat,3)==c["nodal_x2_print"],"baseline Pearson control")
    print(f"N+ treatment/control correct {confirm}; total denominator gives 19.6%; chi-square {stat:.6f}, P {cp:.8f}")
    k=c["bladder_recurrences"]
    br=chisq_2x2([k,[n-i for n,i in zip(c["analytic_n"],k)]])
    print("LOCAL bladder recurrence crude Pearson (distinct from the Cox endpoint):",br)

    i=p["interim2017"]; a=p["lancet_followup"]; b=p["asco2021"]; f=p["final"]; g=p["downstream"]
    check([u-v for u,v in zip(p["randomized"],p["withdrawn"])]==p["itt"],"ITT")
    check(p["chemotherapy_started"]==p["started_assigned_chemo"]+p["start_from_observation"],"chemotherapy starts")
    check(i["dfs"][3]<p["efficacy_interim_rule"] and sum(i["itt_before_early_closure"])==248 and sum(p["randomized"])==261<p["target"],"early stop design")
    check(sum(f["deaths"])>=p["os_death_threshold"] and sum(a["dfs_events"])==95 and sum(f["dfs_events"])==117,"event counts")
    print("POUT time order (months):",i["median_fu"],a["median_fu"],b["median_fu"],f["median_fu"],"; ITT",p["itt"],"; domestic cited median",c["reference_16_median_months"])
    check(g["editorial_dfs_p"]==g["editorial_os_p"]==f["os_univ"][3]!=f["dfs_univ"][3],"editorial mapping")
    check(Decimal(str(g["eau25_os_p"]))==Decimal(str(g["eau26_os_p"]))==10*Decimal(str(f["os_univ"][3])),"EAU decimal difference")
    check(g["eau26_ascribed_to_lancet"]["three_year_dfs"]!=a["three_year_dfs"],"EAU historical DFS reference")
    for en in ("dfs","os"):
        print("FINAL",en.upper(),"univ",f[en+"_univ"],"multi",f[en+"_multi"])
    for lab,x,term in [("early",a,"dfs"),("final",f,"dfs"),("final",f,"os")]:
        result=approx_interact(*x["planned_"+term+"hr"])
        print(f"INTERACTION {lab} {term}, carb/cis ratio={result[0]:.3f}, CI [{result[1]:.3f}, {result[2]:.3f}], P≈{result[3]:.3f} (rounded separate CIs)")
    check(sum(a["planned_counts"])==sum(f["planned_counts"])==sum(p["itt"]),"planned strata row reconciliation")
    print("PLANNED strata published",a["planned_counts"],"to",f["planned_counts"])
    rr=f["risk_per_panel"]
    check(rr["DSS"]==rr["OS"] and rr["DFS"]!=rr["MFS"] and f["dss_urothelial_deaths"]!=f["deaths"],"repeated risk sets vs distinct events")
    print("CONTROL DFS/MFS distinct; DSS/OS share risk rows; death counts",f["dss_urothelial_deaths"],f["deaths"])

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
    elif f=="registry":
        p=json.loads(b)["protocolSection"]
        a=p["designModule"]["enrollmentInfo"]
        check(a=={"count":261,"type":"ACTUAL"},k+" enrollment")
        o=p["outcomesModule"]
        check(o["primaryOutcomes"][0]["measure"]=="Disease-free survival (DFS)" and o["primaryOutcomes"][0]["timeFrame"]=="3 years",k+" DFS")
        check(o["secondaryOutcomes"][0]["measure"]=="Overall survival",k+" secondary OS")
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
