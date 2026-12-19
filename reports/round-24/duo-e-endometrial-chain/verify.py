#!/usr/bin/env python3
"""DUO-E: reproduce publication comparisons and check evidence sources."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal
from datetime import date
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import time
import unicodedata
import xml.etree.ElementTree as ET
from urllib.request import Request, urlopen


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def rounded_count(p,n):
    a=Decimal(str(p))
    return [k for k in range(n+1) if a-Decimal(".05") <= Decimal(100*k)/n < a+Decimal(".05")]


def analyze(doc):
    d, p, os = [doc[k] for k in ("display", "pfs", "os")]
    n = d["global_random"]
    ch = d["china_random"]
    pmmr, dmmr = d["global_pmmr"], d["global_dmmr"]
    check(d["global_screened"]-d["global_screen_excluded"]==sum(n)==718,"global randomized")
    check([a-b for a,b in zip(n,d["global_none_treated"])]==d["global_treated"],"global treatment denominator")
    check([a+b for a,b in zip(pmmr,dmmr)]==n,"MMR subgroup partition")
    check(sum(n)+sum(ch)-d["china_overlap"]==d["study_distinct"]==805,"cohort union")
    check(sum(ch)-d["china_overlap"]==87,"China-only cohort")
    check(sum(d["global_treated"])==709 and sum(d["global_maintenance"])==544,"other populations")
    check(d["cn_consensus_enrolled"]==d["planned_global"]==699 and sum(n)-699==19,"planned and randomized")
    print("FLOW A/B/C",n,"treated",d["global_treated"],"maintenance",d["global_maintenance"],
          "China",ch,"shared",d["china_overlap"],"distinct 805; China-only 87")
    pg = p["global_pmmr"]
    check(pg["medians"][1:]==d["cn_review_pmmr_juxtaposed_medians"],"pMMR displayed medians belong to B,C")
    reduction=[100*(1-pg[k][0]) for k in ('BA','CA','CB')]
    check(round(reduction[1])==d["cn_review_pmmr_reduction"] and round(reduction[2])==24,"match 43% to C/A")
    print("GLOBAL pMMR medians A/B/C",pg["medians"],"HR B/A C/A C/B",
          [pg[k] for k in ('BA','CA','CB')],"relative hazard contrasts",[round(x) for x in reduction])
    pmmr_difference=sum(pmmr)-d["esmo23_pmmr_in_prose"]
    check(d["esmo23_dmmr_in_prose"]==sum(dmmr) and sum(n)-sum(dmmr)==sum(pmmr) and pmmr_difference==30,"ESMO LBA41 prose versus own table")
    print("ESMO LBA41 pMMR prose",d["esmo23_pmmr_in_prose"],"vs published table",pmmr,"sum",sum(pmmr),"difference",pmmr_difference)
    print("GLOBAL dMMR direct C/B",p["global_dmmr"]["CB"],"global ITT direct C/B",p["global_itt"]["CB"])
    ep=d["global_pfs_events"]
    check(ep[0]+ep[1]==312 and ep[0]+ep[2]==299,"PFS primary pairwise event totals")
    print("GLOBAL PFS event totals B/A",ep[0]+ep[1],"(n=479); C/A",ep[0]+ep[2],"(n=480)")
    ra,rb=d["china_pfs_maturity_pct"]
    ab=rounded_count(ra,ch[0]+ch[1]); ac=rounded_count(rb,ch[0]+ch[2])
    possibles=[(a,b,c) for a in range(ch[0]+1) for b in range(ch[1]+1) for c in [d["china_pfs_all_events"]-a-b]
               if 0<=c<=ch[2] and a+b in ab and a+c in ac]
    check(possibles==[tuple(d["china_pfs_events_aggregate_inferred"])],"unique marginal event reconstruction")
    print("CHINA PFS event counts inferred from rounding",possibles,"PFS C/B",p["china_itt"]["CB"],
          "C/A divided by B/A point estimates (not C/B)",p["china_itt"]["CA"][0]/p["china_itt"]["BA"][0])
    for drug,starting in (("d",d["global_jcofig_d_received"]),("o",d["global_maintenance"])):
        stopped=d["global_jcofig_"+drug+"_stopped"]
        ongoing=d["global_jcofig_"+drug+"_ongoing"]
        check([a-b for a,b in zip(starting,stopped)]==ongoing,"archived CONSORT label count arithmetic")
        print("CONSORT",drug,starting,"minus",stopped,"equals",ongoing)
    check(sum(d["global_os1_deaths"])==199 and round(100*sum(d["global_os2_deaths"])/sum(n),1)==52.1,"global OS interim maturities")
    check(os["global_ia1"]["BA"][3]>d["global_os1_alpha_BA"] and os["global_ia1"]["CA"][3]>d["global_os1_alpha_CA"],"EMA OS IA1 thresholds")
    print("OS FIRST INTERIM B/A P",os["global_ia1"]["BA"][3],"alpha",d["global_os1_alpha_BA"],"C/A P",os["global_ia1"]["CA"][3],"alpha",d["global_os1_alpha_CA"])
    check(d["global_os2_p_BA"]>d["global_os2_alpha_BA"] and d["global_os2_p_CA"]>d["global_os2_alpha_CA"],"global OS IA2 thresholds")
    check(d["global_os2_nominal_CA_ci"][1]<1 and round(d["global_os2_medians"][2]-d["global_os2_medians"][0],1)==11.5,
          "nominal CI and median difference are distinct from alpha spending")
    print("OS SECOND INTERIM B/A",os["global_ia2"]["BA"],"alpha",d["global_os2_alpha_BA"],
          "C/A",os["global_ia2"]["CA"],"alpha",d["global_os2_alpha_CA"],"median difference 11.5")
    print("CHINA OS maturity",f'{100*d["china_os_all_deaths"]/sum(ch):.1f}%',"C/B",os["china_ia"]["CB"])
    dates={key:date.fromisoformat(d[key]) for key in ("global_enroll_first","global_enroll_last","sap_primary_revision","futility_dco","global_pfs_dco")}
    print("VERSION days after last randomization change and before futility DCO",
          (dates["sap_primary_revision"]-dates["global_enroll_last"]).days,(dates["futility_dco"]-dates["sap_primary_revision"]).days)
    print("DATE audit first/last to futility:",[(dates["futility_dco"]-dates[k]).days for k in ("global_enroll_first","global_enroll_last")],
          "first to main PFS:",(dates["global_pfs_dco"]-dates["global_enroll_first"]).days)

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
        doc=json.loads(b)
        p=doc["protocolSection"]
        check(p["identificationModule"]["nctId"]=="NCT04269200",k+" study ID")
        check(p["designModule"]["enrollmentInfo"]=={"count":805,"type":"ACTUAL"},k+" distinct enrollment")
        flow=doc["resultsSection"]["participantFlowModule"]
        def starts(per):
            return [int(r["numSubjects"]) for r in next(x for x in per["milestones"] if x["type"]=="STARTED")["achievements"]]
        check([starts(per) for per in flow["periods"]]==[[241,238,239],[44,43,42]],k+" flow arms")
        anchors(k,flow["recruitmentDetails"],["with 42 patients overlapping", "12 Apr 2023","08 Jul 2024"])
        outcomes=doc["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
        a=next(x for x in outcomes if x["title"].startswith("Progression-free Survival (PFS)"))
        check([x["value"] for x in a["denoms"][0]["counts"]]==["241","238","239","44","43","42"],k+" PFS denominators")
        check([x["value"] for x in a["classes"][0]["categories"][0]["measurements"]]==["9.6","10.2","15.1","9.7","9.9","9.9"],k+" PFS medians")
        H={tuple(x["groupIds"]):[float(x[v]) for v in ("paramValue","ciLowerLimit","ciUpperLimit")] for x in a["analyses"]}
        check([H[q] for q in (("OG000","OG001"),("OG000","OG002"),("OG003","OG004"),("OG003","OG005"))]
              ==[[.71,.57,.89],[.55,.43,.69],[.73,.42,1.25],[.96,.57,1.61]],k+" PFS contrasts")
        raw_status=next(a.get("reportingStatus") for a in outcomes if a["title"]=="Overall Survival (OS) Analysis")
        print(k,"current OS module:",raw_status,"last public update:",p["statusModule"]["lastUpdatePostDateStruct"]["date"])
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
