#!/usr/bin/env python3
"""MISICH public aggregate checks, standard library. --sources requires pdftotext."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import hashlib
import io
import json
from math import comb, erfc, exp, log, sqrt
from pathlib import Path
import re
import subprocess
import sys
import time
import unicodedata
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def check(cond, msg):
    if not cond:
        raise ValueError(msg)


def pearson(events, totals):
    check(len(events) == len(totals) and len(totals) in (2, 3), "Pearson expects 2 or 3 groups")
    p = sum(events) / sum(totals)
    chi = sum((e - n*p)**2/(n*p*(1-p)) for e,n in zip(events,totals))
    return chi, erfc(sqrt(chi/2)) if len(totals) == 2 else exp(-chi/2)


def fisher(a,n,b,m):
    s = a+b
    w = lambda x: comb(n,x)*comb(m,s-x)
    obs = w(a)
    return float(Fraction(sum(i for x in range(max(0,s-m),min(s,n)+1)
                              if (i:=w(x)) <= obs), comb(n+m,s)))


def recover(n, percent):
    step = Decimal("0.1")
    return [k for k in range(n+1)
            if (Decimal(100*k)/Decimal(n)).quantize(step, rounding=ROUND_HALF_UP)
            == Decimal(str(percent)).quantize(step)]


def mh_rr(strata):
    r=s=q=0.0
    for a,n,c,m in strata:
        k = n+m
        r += a*m/k
        s += c*n/k
        q += (n*m*(a+c)-a*c*k)/(k*k)
    rr = r/s
    se = sqrt(q/(r*s))
    return rr, exp(log(rr)-1.96*se), exp(log(rr)+1.96*se)


def analyze(d):
    f,o,z = [d[k] for k in ("flow","primary","death")]
    n=f["observed6m"]; treated=f["treated_analysis_label"]; rnd=f["randomised"]
    check(f["screened"] - sum(f["excluded_screen"]) == sum(rnd), "screening")
    check([x-y-w for x,y,w in zip(rnd,f["hematoma_eligibility_postrandom"],f["withdrawn_consent_postrandom"])] == treated,
          "randomised → treated")
    check([x-y for x,y in zip(treated,f["lost6m"])] == n,"treated → followup")
    x=o["mrs02"]
    check([a+b for a,b in zip(x,o["mrs36"])]==n,"Table 3 outcome partition")
    check([a+b for a,b in zip(o["deep_n"],o["lobar_n"])]==n,"depth partition of denominators")
    check([a+b for a,b in zip(o["deep_events"],o["lobar_events"])]==x,"depth partition of events")
    check(sum(f["crossed"])==37,"known crossovers")
    print(f"FLOW screened {f['screened']} -> randomised {sum(rnd)} -> treated {sum(treated)} -> observed {sum(n)}")
    estimates = (("primary",x,n,o["reported_primary_p"]),
                 ("death text",z["text_count"],n,z["text_printed_p"]),
                 ("death table",z["table_count"],n,z["table_printed_p"]),
                 ("death 30 days",z["at30days"],treated,z["at30days_p"]))
    for label,v,den,printed in estimates:
        chi,p=pearson(v,den)
        check(round(p,3)==printed,label)
        print(f"{label}: values={v}; X2={chi:.8f}; P={p:.9f}")
    fig6=[recover(den, pp) for den,pp in zip(n,z["mrs6_printed_percent"])]
    check(fig6==[[a] for a in z["table_count"]],"Fig. 2 mRS6 unique restoration")
    print("Figure mRS 6 integer restoration:", fig6)

    l=d["laterality"]
    left,right=sum(l["left_by_arm"]),sum(l["right_by_arm"])
    check(left+right==sum(treated) and l["followed_n"][1]-right==32,"right subgroup headcount")
    check(sum(l["followed_n"])==sum(n) and sum(l["favorable_count"])-sum(x)==2,"subgroup cannot partition overall good outcomes")
    cl,pl=pearson(l["favorable_count"],l["followed_n"])
    print(f"Laterality 326 -> 358, 192 vs 194; X2={cl:.8f}; P={pl:.9f} vs published {l['published_p']}")
    print("Reviewer-response V1 deep percentage from 135/577:", 100*135/577)
    check(sum(d["sex"]["table_men"])==496 and sum(d["sex"]["table_women"])==225,"Table 1 sex counts")

    for i in (0,1):
        print(f"Primary pair {i} vs control Fisher: {fisher(x[i],n[i],x[2],n[2]):.9f}")
        lower=100*(x[i]/rnd[i] - (x[2]+rnd[2]-n[2])/rnd[2])
        upper=100*((x[i]+rnd[i]-n[i])/rnd[i] - x[2]/rnd[2])
        print(f"Full-randomisation sharp risk-difference bounds (percentage points): {lower:.6f}, {upper:.6f}")
    scenarios=[pearson([x[0],x[1],x[2]+k],treated)[1] for k in range(treated[2]-n[2]+1)]
    k,p=next((k,p) for k,p in enumerate(scenarios) if p>=.05)
    check(k==4 and round(p,6)==.060598,"tipping point")
    print(f"All missing in micro arms coded unfavorable; control missing favorable {k}; complete treated N={sum(treated)}; P={p:.9f}")

    for j in ("table_count","text_count"):
        print(f"MISICH endoscopy/open mortality {j} RR: {(z[j][0]/n[0])/(z[j][2]/n[2]):.9f}")
    a=d["pooled2025"]
    base=a["death_table_variant"]
    sensitivity=base[:-1]+[a["death_prose_sensitivity_last"]]
    check(base[-1]==[z["table_count"][0],n[0],z["table_count"][2],n[2]],"death forest vs MISICH table")
    check(sensitivity[-1]==[z["text_count"][0],n[0],z["text_count"][2],n[2]],"death forest counterfactual vs text")
    print("Meta death (table from Xu)", mh_rr(base))
    print("Meta death (Xu narrative only changes)", mh_rr(sensitivity))
    check(round(mh_rr(base)[0],3)==1.026 and round(mh_rr(sensitivity)[0],3)==.905,"MH mortality RRs")
    q=[recover(n[i],row[3]) for i,row in enumerate(d["fig2_percent"])]
    check(q==[[47],[38],[48]],"Fig. 2 grade 3")
    check([x[0]+q[0][0],n[0],x[2]+q[2][0],n[2]]==a["meta_mrs03"][-1],"0–3 positive control")
    pn=[sum(row[i] for row in a["meta_mrs03"]) for i in (1,3)]
    check(pn==a["efficacy_figure_n"] and sum(pn)==737 and a["efficacy_text_n"]==653,"Guo efficacy sample")
    print("Guo Fig. 3 mRS 0–3; arm totals",pn,"prose n",a["efficacy_text_n"],"fixed-effect RR/CI",mh_rr(a["meta_mrs03"]))

    g=d["supp_logistic"]
    check(len(g["listed_ors"])==len(g["article_variable_labels"])+1,"main text labels vs ORs")
    for label,b,rr in zip(g["table_row_labels"],g["B"],g["listed_ors"]):
        check(abs(log(rr)-b)<.002,f"Supp. B to OR: {label}")
    print("Supp. B/OR positive control; OR 6.159:", g["table_row_labels"][2])


def retrieve(url):
    headers={"User-Agent":"Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/131.0.0.0 Safari/537.36"}
    for i in range(3):
        try:
            with urlopen(Request(url,headers=headers),timeout=14) as h:
                return h.read()
        except Exception:
            if i==2:
                raise
            time.sleep(.3+.4*i)


def digest(b):
    return hashlib.sha256(b).hexdigest()


def normalize(t):
    t=unicodedata.normalize("NFKC",t).casefold().replace("\u00ad","")
    t=re.sub(r"[-‐‑–—]\s*\n\s*(?=[a-z])","",t)
    return re.sub(r"\s+","",t)


def anchors(name, text, terms):
    v=normalize(text)
    for term in terms:
        check(normalize(term) in v,f"{name} anchor absent: {term!r}")


def source(item):
    k,s=item
    b=retrieve(s["url"])
    h=digest(b)
    if "sha256" in s:
        check(h==s["sha256"],f"{k} source digest changed: {h}")
    if "pageanchors" in s:
        for page,q in s["pageanchors"].items():
            p=subprocess.check_output(["pdftotext","-f",page,"-l",page,"-","-"],input=b).decode("utf8")
            anchors(f"{k} PDF p{page}",p,q)
    if "xmlanchors" in s:
        anchors(k," ".join(ET.fromstring(b).itertext()),s["xmlanchors"])
    if k=="result_xml":
        r=ET.fromstring(b)
        anchors(k," ".join(r.itertext()),["88/293","106/358","33/220","35/212","0.717"])
        per_tab={a.get("id"):a for a in r.findall(".//table-wrap")}
        anchors("XML Table 1"," ".join(per_tab["Tab1"].itertext()),["133(55.6%)","134(54.5%)","128(54.2%)","106(44.4%)","112(45.5%)","108(45.8%)"])
        anchors("XML Table 3"," ".join(per_tab["Tab3"].itertext()),["36 (16.4%)","28 (13.2%)","0.601","73 (33.3%)","72 (32.7%)","47(22.2%)"])
    if "wordanchors" in s:
        with ZipFile(io.BytesIO(b)) as zz:
            root=ET.fromstring(zz.read("word/document.xml"))
        ns='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
        tg=" ".join(n.text or "" for n in root.iter(ns+"t"))
        anchors(k,tg,s["wordanchors"])
    if s.get("current_registry"):
        p=json.loads(b)["protocolSection"]
        check(p["designModule"]["enrollmentInfo"]["count"]==733,k+" current enrollment")
        check(p["outcomesModule"]["primaryOutcomes"][0]["timeFrame"]=="6 months",k+" current mRS timing")
        check(next(o["timeFrame"] for o in p["outcomesModule"]["secondaryOutcomes"] if o["measure"]=="Mortality")=="30 days",k+" current mortality timing")
        check(p["statusModule"]["primaryCompletionDateStruct"]["date"]=="2022-06-30",k+" current primary completed")
    return k,h


def canonical(x):
    return re.sub(r"^https?://(?:dx\.)?doi\.org/","",x.strip().lower())


def scan(item,dois):
    k,c=item
    b=retrieve(c["url"])
    rows=list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
    check(digest(b)==c["sha256"] and len(rows)==c["n"],k+" catalog version")
    hits=sorted({canonical(r[c["field"]]) for r in rows}&dois)
    check(not hits,k+" catalog intersection changed")
    return k,len(rows),hits


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true")
    p.add_argument("--catalogs",action="store_true")
    p.add_argument("--evidence",type=Path,default=Path(globals().get("__file__","verify.py")).with_name("evidence.json"))
    args=p.parse_args()
    d=json.load(sys.stdin) if str(args.evidence)=="-" else json.loads(args.evidence.read_text(encoding="utf8"))
    analyze(d)
    if args.sources:
        with ThreadPoolExecutor(max_workers=6) as pool:
            for r in pool.map(source,[(k,s) for k,s in d["sources"].items() if "url" in s]):
                print("SOURCE",*r)
    if args.catalogs:
        ds={canonical(s["doi"]) for s in d["sources"].values() if "doi" in s}
        with ThreadPoolExecutor(max_workers=3) as pool:
            for r in pool.map(lambda x:scan(x,ds),d["catalogs"].items()):
                print("CATALOG",*r)
    print("OK")


if __name__=="__main__":
    main()
