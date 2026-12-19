#!/usr/bin/env python3
"""Reproduce the public aggregate audit. Standard library; --sources uses pdftotext."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from fractions import Fraction
import hashlib
import io
import json
from math import comb, exp, log, sqrt
from pathlib import Path
import re
import subprocess
import sys
import time
import unicodedata
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET


def require(ok, name):
    if not ok:
        raise ValueError(name)


def calculations(cells):
    a, n, c, m = cells
    pa, pc = Fraction(a, n), Fraction(c, m)
    k = a + c
    den = comb(n + m, k)
    weight = lambda x: comb(n, x) * comb(m, k - x)
    obs = weight(a)
    fisher = Fraction(sum(
        w for x in range(max(0, k - m), min(n, k) + 1)
        if (w := weight(x)) <= obs), den)
    rr = (pa / pc) if pc else None
    ci = None
    if a and c:
        se = sqrt((1 / a - 1 / n) + (1 / c - 1 / m))
        ci = tuple(exp(log(float(rr)) + z * se) for z in (-1.96, 1.96))
    return [float(pa), float(pc), 100 * float(pa - pc),
            float(rr) if rr is not None else None, float(fisher), ci]


def synthetic_rules(row):
    h, age, nihss, pc = (row[k] for k in ("hour", "age", "nihss", "pc"))
    # Declare common additional qualifications as fixed for this logic-only check.
    # The five examples avoid interval boundaries and do not model care eligibility.
    fig = 0 <= h <= 12 and nihss >= 6 and pc >= 6
    att = 0 <= h <= 12 and age >= 18 and nihss >= 10 and pc >= (8 if age >= 80 else 6)
    bao = 6 <= h <= 24 and 18 <= age <= 80 and nihss >= 6 and pc >= 6
    return (fig, att, bao, att or bao, att and bao)


def reproduce(d):
    f, rows = d["flows"], d["outcomes"]
    a, b = f["attention"], f["baoche"]
    require(a["screened"] - a["ineligible"] - a["declined"] == sum(a["randomised"]), "ATTENTION screening")
    for key, obj in f.items():
        require([x-y for x,y in zip(obj["randomised"],obj["withdrawn_consent"])] == obj["analyzed"], key+" analysis")
        print(key, obj["randomised"], "->", obj["analyzed"])
    require(Fraction(a["pc_ge8"],sum(a["analyzed"])) == Fraction(4,5),"ATTENTION >=8 lower bound")
    print("ATTENTION literal Fig. 1 counterexample rate, at least:", float(Fraction(4,5)))
    print("Screened versus analysed: n difference", a["screened"]-sum(a["analyzed"]))
    count = lambda name: rows[name]["cells"]
    for key in rows:
        pg, pc, rd, rr, p, ci = calculations(count(key))
        ci_string = " — " if ci is None else f" ({ci[0]:.9f}–{ci[1]:.9f})"
        rr_string = " — " if rr is None else f"{rr:.9f}"
        print(f"{key:29s}  percents={pg*100:8.4f}/{pc*100:8.4f} RDpp={rd:10.6f}  RR={rr_string}{ci_string}  fisher={p:.10f}")
    ba3 = count("ba_mrs3")
    require([x+y for x,y in zip(count("ba_window_6_to_12"),count("ba_window_gt12_to_24"))] == ba3,
            "BAOCHE Fig. 3 window rows partition Table 2 primary denominator")
    mrs4 = [count("ba_mrs4")[i] - ba3[i] for i in (0,2)]
    require(mrs4 == [10,20], "BAOCHE exact grade 4 counts")
    at_missing3 = [count("at_mrs3")[i] - count("at_mrs2")[i] for i in (0,2)]
    ba_missing3 = [ba3[i] - count("ba_mrs2")[i] for i in (0,2)]
    print("Exact mRS 3:", at_missing3, ba_missing3, "; BAOCHE exact mRS 4:", mrs4)
    require(round(calculations(count("at_mrs3"))[2],2) == 23.21, "ATTENTION raw risk diff")
    require(round(calculations(ba3)[2],2) == 22.06, "BAOCHE updated raw risk diff")
    require(round(calculations(count("ba_mrs4"))[2],2) == 12.46, "BAOCHE original raw risk diff")
    require(round(calculations(count("control_basics_vs_att"))[2],2) == 14.86, "overall medical-arm difference")
    require(round(calculations(count("control_basics_severe_vs_att"))[2],2) == 3.92, "NIHSS>=10 sensitivity")
    require([sum(z) for z in zip(*rows["control_basics_severe_vs_att"]["basics_printed_subgroups"])] == [31,116],
            "BASICS pp. 1914–1915 reconstruct the same-severity subset independently of pooled figure")
    plan, interim = (d["histories"]["baoche"][k] for k in ("revision","interim"))
    require(plan["with_90d_followup"] + 1 == interim["n"] and
            interim["end_enrolment"] < interim["official_registry_primary_completion"] < interim["date"],
            "BAOCHE time ordering")
    for row in d["logic_examples"]:
        out = synthetic_rules(row)
        require(out[:3] == tuple(row[k] for k in ("figure_IA","attention_essentials","baoche_essentials")),row["id"])
        print(row["id"],dict(zip(("figure_IA","AT","BA","union","intersection"),out)))


def get(url):
    for attempt in range(3):
        try:
            with urlopen(Request(url, headers={"User-Agent":"Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/131.0.0.0 Safari/537.36"}),timeout=14) as response:
                return response.read()
        except Exception:
            if attempt == 2:
                raise
            time.sleep(.3 + .4 * attempt)


def digest(b):
    return hashlib.sha256(b).hexdigest()


def doc_normalize(s):
    s = unicodedata.normalize("NFKC",s).casefold()
    s = s.replace("\u00ad","")
    s = re.sub(r"[-‐‑–—]\s*\n\s*(?=[a-z])","",s)
    s = re.sub(r"\s+","",s)
    return s


def source(item):
    k, spec = item
    url = spec["url"]
    b = get(url)
    h = digest(b)
    if "sha256" in spec:
        require(h == spec["sha256"],f"{k} fingerprint differs, read source version: {h}")
    if "pages" in spec:
        for page, anchors in spec["pages"].items():
            v = subprocess.check_output(
                ["pdftotext","-f",page,"-l",page,"-","-"],input=b).decode("utf-8")
            nv = doc_normalize(v)
            for needle in anchors:
                require(doc_normalize(needle) in nv, f"{k} PDF p{page}: missing anchor {needle!r}")
    if "xml" in spec:
        s = doc_normalize(" ".join(ET.fromstring(b).itertext()))
        for anchor in spec["xml"]:
            require(doc_normalize(anchor) in s, f"{k} XML: missing {anchor!r}")
    if "registry" in spec:
        s = json.loads(b)["protocolSection"]
        reg = spec["registry"]
        require(s["identificationModule"]["nctId"] == reg["id"], k+" registry ID")
        require(s["designModule"]["enrollmentInfo"]["count"] == reg["label"], k+" registry reported enrollment")
        require(s["outcomesModule"]["primaryOutcomes"][0]["measure"] == reg["primary"],k+" registry primary")
    return k,h


def canonical(x):
    return re.sub(r"^https?://(?:dx\.)?doi\.org/","",x.strip().lower())


def list_check(item, dois):
    k,cat = item
    b = get(cat["url"])
    rows = list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
    require(digest(b) == cat["sha256"] and len(rows) == cat["n"],k+" version changed")
    match = sorted(dois & {canonical(row[cat["field"]]) for row in rows})
    require(not match, f"{k} intersections: {match}")
    return k,len(rows),match


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true")
    p.add_argument("--catalogs",action="store_true")
    p.add_argument("--evidence",type=Path,default=Path(globals().get("__file__", "verify.py")).with_name("evidence.json"))
    opt = p.parse_args()
    d = json.load(sys.stdin) if str(opt.evidence) == "-" else json.loads(opt.evidence.read_text(encoding="utf8"))
    reproduce(d)
    if opt.sources:
        use = [(k,v) for k,v in d["sources"].items() if "url" in v]
        with ThreadPoolExecutor(max_workers=6) as pool:
            for k,h in pool.map(source,use):
                print("Verified source",k,h)
    if opt.catalogs:
        dois = {canonical(v["doi"]) for v in d["sources"].values() if "doi" in v}
        with ThreadPoolExecutor(max_workers=3) as pool:
            for result in pool.map(lambda x:list_check(x,dois), d["catalogs"].items()):
                print("Catalog",*result)
    print("OK")


if __name__ == "__main__":
    main()
