#!/usr/bin/env python3
"""CHART document/aggregate audit. No individual records or model estimation."""
import argparse
import concurrent.futures
import csv
from datetime import date
from decimal import Decimal as D
import hashlib
from html import unescape
from io import BytesIO, StringIO
import json
from pathlib import Path
import re
import subprocess
import sys
import unicodedata
from urllib.parse import unquote
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile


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


def reperform(d):
    tl = d["timeline"]
    lag = (date.fromisoformat(tl["sap_v2"]) - date.fromisoformat(tl["pro_ia"])).days
    check(lag == 66, "cutoff / approved SAP V2 chronology")
    check(tl["registry_first_post"] < tl["first_enrollment"] < tl["last_enrollment"],
          "regulatory first-post and actual enrollment dates")
    print("SAP Approval date minus data cutoff, days:", lag)

    c = d["cohorts"]
    check(sum(c["randomized"]) == 654 and sum(c["safety_actual"]) == 647
          and c["screened"] - sum(c["randomized"]) == 138, "participant flows")
    obtained = [c["randomized"][i]-c["no_start"][i]-c["switch_from"][i]+c["switch_from"][1-i]
                for i in range(2)]
    check(obtained == c["safety_actual"], "treated set crossovers")
    check([sum(z) for z in zip(c["country_china"], c["country_other"])] ==
          c["randomized"], "region N sums")
    print("FLOW screening, randomized, safety", c["screened"], c["randomized"], obtained)

    pain = d["pain_comparison"]
    original = pain["main"]
    sa = pain["sensitivity"]
    published = pain["pro_publication"]
    check(original["ci"][0] < 1 < original["ci"][1] and
          sa["ci"][1] < 1 and published["ci"][1] < 1, "CI nominal unity checks")
    check(sa["hr"] == published["hr"] and sa["ci"][0] != published["ci"][0], "precision distinct")
    check(published["same_cutoff"] == tl["pro_ia"], "same declared cut off")
    m, s = [[D(str(p)) for p in x["km24_pct"]] for x in (original, sa)]
    orig_gap, sa_gap = [x[0]-x[1] for x in (m, s)]
    check((orig_gap, sa_gap, sa_gap-orig_gap) == (D(".6"),D("8.7"),D("8.1")), "KM24 gaps")
    print("PAIN KM24 pp gaps main/sens/contrast:", orig_gap, sa_gap, sa_gap-orig_gap)
    generic = pain["threshold_illustration"]
    hit = [int(v-generic["baseline"] >= 2) for v in generic["visit_scores"]]
    check(not any(x and y for x, y in zip(hit, hit[1:])) and hit[-1], "rule contrast illustration")

    rows = d["pro_visits"]["rows"]
    hits = allcells = 0
    for row in rows:
        for i, (reported, a, b) in enumerate(row["values"]):
            recall = D(a)*100 / D(b)
            step = D(1).scaleb(D(reported).as_tuple().exponent)
            check(abs(recall - D(reported)) <= step/2 and 0 < a <= b <= c["randomized"][i%2],
                  (row["visit"], i, a, b, "rounded compliance"))
            if row["visit"] != "Week 177":
                hits += recall > 90
            allcells += 1
        if row["visit"] in ("Baseline","Week 145","Week 161","Week 177"):
            print("PRO", row["visit"], [
                (a, b, round(100*a/b, 4), round(100*a/c["randomized"][i%2],4))
                for i, (_,a,b) in enumerate(row["values"])])
    check(len(rows) == 27 and allcells == 108 and hits == 104, "PRO table breadth")
    w161 = next(r["values"] for r in rows if r["visit"] == "Week 161")
    check(w161[:2] == [["97.2",70,72],["94.7",18,19]] and w161[:2]==w161[2:],
          "week 161 two instruments")
    qa, qc = (r[1] for r in w161[:2])
    allprop = 100*(qa+qc)/sum(c["randomized"])
    cond_gap = 100*(qa/w161[0][2]-qc/w161[1][2])
    cohort_gap = 100*(qa/c["randomized"][0]-qc/c["randomized"][1])
    print("PRO W161 coverage pooled, conditional gap and randomized gap, pp:",
          round(allprop,6), round(cond_gap,6), round(cohort_gap,6))

    b = d["bmc"]
    check(sum(b["baseline_lipid_groups"]) == b["n_actual"] == obtained[0], "BMC observed baseline cohort")
    for end, want in (("pfs",[48,50]),("os",[38,42])):
        events = [n-r-z for n,r,z in zip(b["baseline_lipid_groups"],b[end+"_end_risk"],b[end+"_end_censored"])]
        check(events == want, "BMC final aggregate event bookkeeping")
        print("BMC figure 3",end,"events via N - last risk - cumulative censored", events)

    neg = d["cancer_controls"]
    irc = neg["r_pfs_os_ia_irc"]
    check([sum(z) for z in zip(irc["china_events"],irc["other_events"])] == irc["events"], "region events")
    check(irc["cutoff"] == neg["r_pfs_os_ia_investigator"]["cutoff"], "same interim DCO")
    check(irc["hr"] != neg["r_pfs_os_ia_investigator"]["hr"], "assessor contrast")
    f, fs = (neg["r_pfs_final_investigator"+suffix] for suffix in ("","_sens"))
    check(f["cutoff"] == fs["cutoff"] and f["hr"] == fs["hr"], "final HR vs estimand")
    print("Final investigator rPFS active-arm median delta, months:", D(str(f["median"][0]))-D(str(fs["median"][0])))
    os = neg["os_final"]
    p_death = [x/n*100 for x,n in zip(os["deaths"],c["randomized"])]
    check(sum(os["deaths"]) == 335 > os["planned_events"], "final death threshold")
    check([round(p,1) for p in p_death] == [43.3,59.1], "death percentages")
    print("Final observed deaths:", sum(os["deaths"]), p_death)


def pro_table(data):
    ns = {"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with ZipFile(BytesIO(data)) as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    first = doc.find(".//w:tbl", ns)
    result = []
    for row in first.findall("w:tr", ns)[2:]:
        cs = ["".join(t.text or "" for t in c.findall(".//w:t", ns))
              for c in row.findall("w:tc", ns)]
        values = []
        for c in cs[1:]:
            m = re.fullmatch(r"([\d.]+)\s+\((\d+)/(\d+)\)",c)
            check(m is not None,(cs[0], "docx compliance"))
            s,n,d = m.groups()
            values.append([s,int(n),int(d)])
        result.append({"visit":cs[0],"values":values})
    return result


def verify_primary(d):
    keys = ("clinicaltrials", "appendix", "pro_pdf", "pro_supp", "caca",
            "follow_bmc", "follow_bmc_figure")
    def one(key):
        spec=d["sources"][key]
        binary = get(spec["url"])
        hs = digest(binary)
        if "sha256" in spec:
            check(hs == spec["sha256"], (key, "source byte fingerprint", hs))
        print("GET",key,hs)
        return key,binary
    with concurrent.futures.ThreadPoolExecutor(max_workers=7) as pool:
        b=dict(pool.map(one,keys))

    reg=json.loads(b["clinicaltrials"])
    sec=reg["protocolSection"]
    stat=sec["statusModule"]
    check(sec["identificationModule"]["nctId"] == "NCT03520478" and
          sec["identificationModule"]["orgStudyIdInfo"]["id"] == "SHR-3680-III-HSPC",
          "registry project ID")
    check(stat["studyFirstPostDateStruct"]["date"] == d["timeline"]["registry_first_post"],
          "public first-post")
    check({x["measure"] for x in sec["outcomesModule"]["primaryOutcomes"]} == {"rPFS","OS"},
          "registered primary endpoints")
    if digest(b["clinicaltrials"]) == d["sources"]["clinicaltrials"]["snapshot_sha256"]:
        check(stat["lastUpdatePostDateStruct"]["date"] == d["timeline"]["registry_last_post"] and
              stat["overallStatus"] == "UNKNOWN", "frozen registry snapshot")
    else:
        print("Current registry last update:", stat["lastUpdatePostDateStruct"]["date"],
              "current status:", stat["overallStatus"])

    ap=b["appendix"]
    normcontains(pdf(ap,9),("Time to pain progression", "0.93 (0.69-1.24)",
                            "68.0% (62.2-73.0)", "67.4% (61.0-73.1)",
                            "Pre-specified sensitivity analysis of time to pain progression"),"Table S2 p9")
    normcontains(pdf(ap,10),("0.75 (0.58-0.97)", "64.3% (58.4-69.5)",
                             "55.6% (49.0-61.8)"),"Table S2 p10")
    normcontains(pdf(ap,28),("Figure S2. Independent review committee-assessed",),"original figures p28")
    normcontains(pdf(ap,29),("Figure S3. Investigator-assessed",),"original figures p29")
    normcontains(pdf(ap,128),("V 2.0","Approved Date","05 May, 2022"),"SAP cover")
    normcontains(pdf(ap,132),("02-Jul-2021","05-May-2022","Added the definition and analysis method",
                               "sensitivity analysis for time to Pain Progression"),"SAP history")
    normcontains(pdf(ap,140),("on two consecutive measurements", "4 weeks apart",
                               "Sensitivity analysis", "the last BPI-SF assessment is an event"),"SAP rules")
    normcontains(pdf(ap,152),("Time to Pain Progression","the last BPI-SF assessment is an event"),"SAP methods")
    normcontains(pdf(ap,154),("consecutive","planned scans","Progressed at date","PD or death"),
                "rPFS different censoring rules")
    normcontains(pdf(ap,161),("when 325 OS events are observed",),"SAP final OS threshold")

    pro=b["pro_pdf"]
    normcontains(pdf(pro,1),("HR 0.75 [95% CI 0.57-0.97]","p = 0.026","9.2","6.4"),"STTT abstract")
    normcontains(pdf(pro,2),("cutoff date of February 28, 2022","over 90% compliance"),"STTT Results")
    normcontains(pdf(pro,7),("indicated progression but there was no confirmed progression",
                              "last assessment was treated as an event"),"STTT outcomes")
    normcontains(pdf(pro,8)+pdf(pro,7),("at least 30 non-missing","values in each treatment group"),"STTT MMRM")
    check(pro_table(b["pro_supp"]) == d["pro_visits"]["rows"],"all 108 DOCX S1 entries")

    gd=pdf(b["caca"],30)
    normcontains(gd,("最严重疼痛强度进展时间显著长于比卡鲁胺组",
                     "25% 分位：9.2 个月 vs 6.4 个月，HR=0.75",
                     "CI：0.57~0.97，P=0.026",
                     "23.5 个月，HR=0.46","78.8 个月 vs 44.8 个月","HR=0.38"),
                 "China Oncology 2026 p940")

    ht=htmltext(b["follow_bmc"])
    normcontains(ht,("Efficacy analyses were based on the intention-to-treat population",
                      "only patients treated with rezvilutamide plus ADT",
                      "For each patient, only the highest grade of each adverse event was recorded",
                      "OS was defined as the time from randomization to death from any cause",
                      "323 patients were included in the safety analysis set"),
                 "BMC Medicine methods/results")
    print("PASS document numbers, pain definition/dated revision, domestic guideline, and 108 source cells")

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
    if a.evidence=="-":
        d=json.load(sys.stdin)
    else:
        with open(a.evidence,encoding="utf-8") as f:
            d=json.load(f)
    reperform(d)
    if a.sources:
        verify_primary(d)
    if a.catalogs:
        catalogs(d)


if __name__=="__main__":
    main()
