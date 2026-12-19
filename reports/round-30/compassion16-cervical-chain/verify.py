#!/usr/bin/env python3
"""Reproduce COMPASSION-16 aggregate and source audits; no subject IDs are emitted."""
import argparse
import collections
import concurrent.futures
import csv
from decimal import Decimal as D
import hashlib
from html import unescape
from io import BytesIO, StringIO
import itertools
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import unicodedata
from urllib.parse import unquote
from urllib.request import Request,urlopen

def check(ok, label):
    if not ok:
        raise ValueError(label)


def get(url):
    last = None
    for _ in range(2):
        try:
            with urlopen(Request(url, headers={"User-Agent": "Mozilla/5.0"}), timeout=18) as r:
                return r.read()
        except (OSError, TimeoutError) as exc:
            last = exc
    raise last


def digest(data):
    return hashlib.sha256(data).hexdigest()


def pdf(data, page):
    return subprocess.run(
        ["pdftotext", "-layout", "-f", str(page), "-l", str(page), "-", "-"],
        check=True, capture_output=True, input=data,
    ).stdout.decode()


def normal(s):
    s = unicodedata.normalize("NFKC", s)
    s = s.replace("·", ".").replace("–", "-").replace("—", "-").replace("−", "-").replace("â€“","-")
    return re.sub(r"\s+", "", s).lower()


def htmltext(b):
    src = b.decode("utf-8", errors="replace")
    src = re.sub(r"<(script|style)(?:\s[^>]*)?>.*?</\1>", " ", src, flags=re.S | re.I)
    return unescape(re.sub(r"<[^>]+>", " ", src))


def normcontains(text, expected, label):
    found = normal(text)
    for val in expected:
        check(normal(val) in found, (label, val))

def arm(g):
 if g=='AK104+CPB':return 0
 if g=='PLACEBO+CPB':return 1
 raise ValueError(('bad arm',g))
def km(a,hs):
 at=len(a);surv=1.;vals=[]
 for t,events in itertools.groupby(sorted(a),lambda p:p[0]):
  ev=list(events);d=sum(1-c for _,c in ev)
  surv*=1-d/at;vals.append((t,surv));at-=len(ev)
 m=next((t for t,sv in vals if sv<=.5),None)
 p=[next((v for q,v in reversed(vals) if q<=x),1.) for x in hs]
 rr=[sum(t>=x for t,c in a) for x in hs]
 ev=[sum(t<=x and c==0 for t,c in a) for x in hs]
 return m,p,rr,ev
def cox(a,ties='breslow'):
 chunks=[]
 wt=[sum(i==k for _,i,_ in a) for k in (0,1)]
 for t,w in itertools.groupby(sorted(a),lambda p:p[0]):
  z=list(w);d=[sum(i==k and c==0 for _,i,c in z) for k in (0,1)]
  if sum(d):chunks.append((list(wt),d))
  for _,i,c in z:wt[i]-=1
 def s_g(beta):
  eb=math.exp(beta); sc=0.;im=0.
  for stat,d in chunks:
   n=sum(d);w=stat[0]*eb;sc+=d[0]
   if ties=='breslow':
    pp=w/(w+stat[1]); sc-=n*pp;im+=n*pp*(1-pp)
   else:
    for i in range(n):
     frac=i/n;t0=w-frac*d[0]*eb;t1=stat[1]-frac*d[1];pp=t0/(t0+t1)
     sc-=pp;im+=pp*(1-pp)
  return sc,im
 x=0.
 for i in range(100):
  sc,im=s_g(x);dx=sc/im;x+=dx
  if abs(dx)<1e-12:break
 se=1/math.sqrt(im)
 tail=math.erfc(abs(x/se)/math.sqrt(2))
 return (math.exp(x),math.exp(x-1.959963984540054*se),math.exp(x+1.959963984540054*se),tail)

PANEL_KEY = {
    "Figure 2a": (4,"Y"), "Figure 2b": (4,"N"),
    "Figure 3a": (5,"Y"), "Figure 3b": (5,"N"),
    "Figure 4a": (7,"CPS<1"), "Figure 4b": (7,"CPS 1 - <10"), "Figure 4c": (7,"CPS>=10"),
    "Figure 5a": (6,"Y"), "Figure 5b": (6,"N"),
    "Figure 6a": (8,"Y"), "Figure 6b": (9,"Y"),
    "Figure 7a": (3,"<65"), "Figure 7b": (3,">=65"),
}


def log_contrast(a,b):
    z=1.959963984540054
    se=math.hypot(*(math.log(x[2]/x[1])/(2*z) for x in (a,b)))
    h=math.log(a[0]/b[0])
    return (math.exp(h),math.exp(h-z*se),math.exp(h+z*se),math.erfc(abs(h/se)/math.sqrt(2)))


def offline(d):
    f=d["design"]
    assert sum(f["random"]) == 445 and f["screened"] - 445 == 178
    tr=f["treated_crossover_placebo_to_active"]
    check([f["random"][0]+tr,f["random"][1]-tr] == f["safety"], "safety allocation")
    assert [sum(x) for x in zip(f["chosen_bev"], f["not_chosen_bev"])] == f["random"]
    assert [sum(x) for x in zip(f["pdl1low"],f["pdl1intermediate"],f["pdl1high"],
                               f["pdl1unknown"])] == f["random"]
    y=d["safety"]
    pct=lambda a,b: D(a)*100/D(b)
    candidate=D(y["herald_active_display_percent"])
    n=f["safety"][0]
    bounds=((candidate-D(".05"))*n/100,(candidate+D(".05"))*n/100)
    check(math.ceil(bounds[0]) > math.floor(bounds[1]), "65.8%% count interval excludes integers")
    genuine=[pct(a,n) for a,n in zip(y["related_grade3plus"],f["safety"])]
    allcause=[pct(a,n) for a,n in zip(y["all_grade3plus"],f["safety"])]
    mimic=pct(*y["same_display_placebo_any_neutrophil"])
    check(mimic.quantize(D(".1")) == candidate, "individual placebo event fingerprint")
    print("SAFETY true treatment-related grade >=3:", *(round(x,4) for x in genuine))
    print("SAFETY all-cause:", *(round(x,4) for x in allcause),
          "0 possible count at published value bounds:", *bounds, "placebo single event:", round(mimic,6))
    q=d["response"]
    cr_p=[pct(a,n) for a,n in zip(q["cr"],f["random"])]
    delta=cr_p[0]-cr_p[1]
    check(delta.quantize(D(".1")) == D(str(q["nhsa_delta_cr_pct"])), "CR percentage points")
    check(q["nhsa_reference_bev_pool_n"]+q["nhsa_leftover_control_n"] == f["random"][1],
          "overall comparator mixture")
    print("CR overall: arm response %", *(round(x,6) for x in cr_p),
          "gap pp",round(delta,6),"placebo baseline therapy", f["chosen_bev"][1], f["not_chosen_bev"][1])
    x=d["os_cross"]
    check(sum(x["geo_age_asco"]) == 443 and sum(x["geo_age_nc"]) == 445, "age totals")
    check([sum(a) for a in x["geo_age_nc_by_arm"]] == x["geo_age_nc"], "age by arm")
    check(x["nobeva_med_lancet"] == x["nobeva_med_nc"] == x["nobeva_med_company"]
          and x["nobeva_med_ASCO"][0]-x["nobeva_med_lancet"][0] > .59, "no-bev OS reports")
    check(x["month24_print_lancet"] == x["month24_company_nhsa"]
          and x["month24_igcs"] == x["month24_herald"] == x["month24_company_csco_press"],
          "2-year OS branches")
    print("OS 24-month version treatment arm", x["month24_print_lancet"][0], x["month24_igcs"][0])
    print("OS approximate log-HR ratio (printed CIs):",
          log_contrast(*( [x[k]["hr"],*x[k]["ci"]] for k in ("bevyes_os","bevno_os") )))
    z=d["pfs_cross"]
    vals=log_contrast(*(z["source"][k]["efron"] for k in ("Figure 2a","Figure 2b")))
    check(max(abs(a-b) for a,b in zip(vals,z["updated"]["approx_efron_interaction_bev"]))<1e-6,
          "PFS log-HR contrast")
    print("PFS log-HR ratio",vals)


def workbook(d,b):
    import openpyxl
    w=openpyxl.load_workbook(BytesIO(b),read_only=True,data_only=True)
    flow={}
    fs={}
    for row in list(w["Figure 1"].values)[1:]:
        if row[0] is None:
            continue
        ident=row[0]
        check(ident not in flow,"unique screening ID")
        flow[ident]=row[1:]
        if row[2]=="Y":
            fs[ident]=row[1:]
    des=d["design"]
    check(len(flow)==des["screened"] and len(fs)==sum(des["random"]),"source study flow")
    check(sum(r[0]=="Y" and r[1]=="N" for r in flow.values())==178,"screening failures")
    def strata(col,val):
        return [sum(r[col]==val and arm(r[2])==g for r in fs.values()) for g in (0,1)]
    for col,val,k in [(4,"Y","chosen_bev"),(4,"N","not_chosen_bev"),(7,"CPS<1","pdl1low"),
                      (7,"CPS 1 - <10","pdl1intermediate"),(7,"CPS>=10","pdl1high"),
                      (7,None,"pdl1unknown")]:
        check(strata(col,val)==des[k],k)
    check([strata(3,a) for a in ("<65",">=65")]==d["os_cross"]["geo_age_nc_by_arm"],"age strata")
    unique={}
    found={}
    for k,(col,val) in PANEL_KEY.items():
        want=d["pfs_cross"]["source"][k]
        panel={}
        for r in w[k].iter_rows(min_row=2,values_only=True):
            if all(v is None for v in r):
                continue
            ident,tr,v,met,t,c=r
            check(met=="IRCPFS" and c in (0,1) and ident in fs and ident not in panel and t>=0,
                  k+" raw row / arm validity")
            check(tr==fs[ident][2] and v==val==fs[ident][col], k+" label vs blinded source")
            row=(float(t),arm(tr),c)
            check(ident not in unique or unique[ident]==row,k+" repeated value across expected strata")
            panel[ident]=row
            unique[ident]=row
        check(set(panel)=={i for i,r in fs.items() if r[col]==val},k+" subset equality")
        results=[]
        for g in (0,1):
            ts=[(t,c) for t,a,c in panel.values() if a==g]
            n=len(ts);ev=sum(1-c for t,c in ts);m=km(ts,(12,24))[0]
            s=want["arms"][g]
            check(n==s["n"] and ev==s["events"] and m==s["median"],k+" N / events / median")
            results.append((n,ev,m))
        coxfit=cox(list(panel.values()),"efron")
        check(max(abs(a-b) for a,b in zip(coxfit,want["efron"]))<3e-8,k+" Efron Cox")
        found[k]=coxfit
        print("PANEL",k,results,tuple(round(x,7) for x in coxfit))
    check(set(unique)==set(fs),"445 unique participants across overlapping risk tables")
    urows=[[(t,c) for t,a,c in unique.values() if a==g] for g in (0,1)]
    ue=[sum(1-c for t,c in rows) for rows in urows]
    ums=[km(rows,(12,24))[0] for rows in urows]
    check(ue==d["pfs_cross"]["updated"]["events"] and [round(x,1) for x in ums] ==
          d["pfs_cross"]["updated"]["medians"],"same cutoff pooled arm PFS")
    cp=log_contrast(found["Figure 2a"],found["Figure 2b"])
    print("PFS source all FAS:",ue,ums,"contrast", cp)
    reacted=[0,0];seen=set()
    for ident,t,*cols in list(w["Figure 8"].values)[1:]:
        check(ident in fs and ident not in seen and t==fs[ident][2],"Figure8 assessment set")
        seen.add(ident)
        state=cols[-1]
        check(state in ("Objective Response","Not Objective Response"),"Figure8 response category")
        reacted[arm(t)]+=state=="Objective Response"
    check(seen==set(fs) and reacted==d["response"]["orr"],"Figure8 ORR")
    print("ORR source:",reacted)


def verify_sources(d):
    keys=("trial_mirror","publisher_app_tables","dossier","herald","registry",
          "igcs","nc_pdf","nc_xlsx","sponsor_2025_en","public_peer")
    def one(key):
        spec=d["sources"][key]
        payload=get(spec["url"])
        h=digest(payload)
        if "sha256" in spec:
            check(h==spec["sha256"],(key,"frozen source fingerprint",h))
        print("GET",key,h)
        return key,payload
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as th:
        b=dict(th.map(one,keys))

    tr=b["trial_mirror"]
    normcontains(pdf(tr,5),("Four participants randomly assigned to the placebo",
                            "group accidentally received one dose of cadonilimab",
                            "were included in the cadonilimab group for safety"),"Lancet actual dosing")
    normcontains(pdf(tr,6),("The 24-month overall survival", "was 62.2", "and 48.4%", "survival was 28.2 months"),
                 "Lancet OS same cutoff")
    normcontains(pdf(tr,7),("186 (82%) participants", "173 (79%) in the placebo group",
                            "193 (85%) participants","176 (80%) participants",
                            "95%CI0.48-0.86", "April 30, 2024"),"Lancet safety and OS")
    normcontains(pdf(b["publisher_app_tables"],9),("Table S6","Any grade","Grade 3-5",
                 "Neutrophil count decreased","144 (65.8)","101 (46.1)"),"Lancet Supplement Table S6")
    hb=b["herald"]
    normcontains(pdf(hb,3),("TRAEs发生率","COMPASSION","≥3 级:65.8%","≥3 级:65.9%"),"Herald Table 1")
    normcontains(pdf(hb,4),("24 个月","62.6%和 48.4%"),"Herald text version")
    ig=b["igcs"]
    normcontains(pdf(ig,9),("DCO:2024-4-30","62.6%","48.4%"),"IGCS slide 9")
    normcontains(pdf(ig,8),("DCO:2023-9-4","12.7 (11.6, 16.1)","8.1 (7.7, 9.6)"),"IGCS initial PFS")
    normcontains(pdf(ig,10),("DCO:2024-4-30","13.3 (11.6, 17.1)","8.2 (7.7, 9.6)"),"IGCS later PFS")
    normcontains(pdf(b["dossier"],2),("准的治疗方案为贝伐珠单抗联合化疗",
                                      "卡度尼利单抗肿瘤完全缓解率为35.6%","标准疗法提高12.7%"),
                 "corporate NHSA document comparator")
    normcontains(pdf(b["dossier"],5),("24月OS率从48.4%提高至62.2%","提高13.8%"),"corporate NHSA OS")
    nc=b["nc_pdf"]
    normcontains(pdf(nc,2),("the median OS was 28.2 months","0.65; 95% CI, 0.42, 1.03"),"Nature subgroup")
    normcontains(pdf(nc,3),("0.77; 95% CI, 0.44, 1.34",),"Nature negative OS")
    normcontains(pdf(nc,7),("There is no formal","hypothesis testing in this subgroup analysis"),"Nature analytical scope")
    normcontains(pdf(nc,8),("Age<65 (n=371)","184/222 (82.9%)","153/223 (68.6%)"),"Nature age and ORR")

    sp=htmltext(b["sponsor_2025_en"])
    normcontains(sp,("significantly extended survival in both PD-L1-positive and PD-L1-negative",
                     "mOS HR 0.64, P=0.0011","mOS was 28.2 months","April 30, 2024"),
                 "corporate English release")
    normcontains(pdf(b["public_peer"],3),("updated PFS analysis with the April 30, 2024 cutoff",),
                 "peer record / already reported timing issue")
    reg=json.loads(b["registry"])
    sec=reg["protocolSection"]
    check(sec["identificationModule"]["nctId"]==d["design"]["registry"],"registry ID")
    check(sec["statusModule"]["studyFirstPostDateStruct"]["date"]==d["design"]["first_post"],
          "original post metadata")
    if digest(b["registry"])==d["sources"]["registry"]["snapshot_sha256"]:
        check(sec["statusModule"]["completionDateStruct"]["date"]==d["design"]["completion_actual"],
              "current completion")
        o=sec["outcomesModule"]["secondaryOutcomes"][0]
        check("BICR" in o["measure"] and "assessed by investigator" in o["description"],
              "registry ORR title and description")
    workbook(d,b["nc_xlsx"])
    print("PASS sources and technical reanalysis")

def catalogs(d):
    def one(pair):
        key, spec = pair
        raw = get(spec["url"])
        rows = list(csv.DictReader(StringIO(raw.decode("utf-8-sig"))))
        check(rows and spec["field"] in rows[0], (key, "catalog format"))
        field = spec["field"]
        known = set(x.lower() for x in d["scope_dois"])
        hits = sorted({doi for row in rows for doi in known
                       if doi in unquote(row.get(field) or "").lower()})
        print("CATALOG", key, len(rows), digest(raw), "scope DOI matches", hits)
        if digest(raw) == spec["sha256"]:
            check(len(rows) == spec["n"] and not hits, key + " original scan")
        else:
            print("CATALOG differs from recorded snapshot; this scan uses the current source", key)
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(one, d["catalogs"].items()))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--evidence",default=str(Path(globals().get("__file__","verify.py")).with_name("evidence.json")))
    p.add_argument("--sources",action="store_true")
    p.add_argument("--catalogs",action="store_true")
    a=p.parse_args()
    if a.evidence=="-":d=json.load(sys.stdin)
    else:
        with open(a.evidence,encoding="utf-8") as f:d=json.load(f)
    offline(d)
    if a.sources:verify_sources(d)
    if a.catalogs:catalogs(d)


if __name__=="__main__":
    main()
