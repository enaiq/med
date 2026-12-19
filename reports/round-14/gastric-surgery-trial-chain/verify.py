#!/usr/bin/env python3
"""Aggregate checks for SWEET, CLASS-01 and CLASS02; optional public-source hashes."""
import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
import hashlib
import io
import itertools
import json
from pathlib import Path
import subprocess
import urllib.request
import xml.etree.ElementTree as ET

D = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
B = D["data"]
S = D["sources"]


def round_half_up(x, places):
    return Decimal(str(x)).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)


def same_percent(x, y, expected, digits):
    return round_half_up(100 * x / y, digits) == Decimal(str(expected))


def doi(value):
    return value.strip().lower().split("doi.org/")[-1]


def get(url):
    h = {"User-Agent": "Mozilla/5.0"}
    with urllib.request.urlopen(urllib.request.Request(url,headers=h),timeout=30) as f:
        return f.read()


def digest(data, checksum, label):
    observed = hashlib.sha256(data).hexdigest()
    assert observed == checksum, (label, observed, checksum)
    print("Original verified",label,observed)


def verify_numbers():
    s = B["sweet"]
    x = [n - m for n,m in zip(s["n_short_2019"],s["late_additional_exclusions_in_prose"])]
    assert x == s["late_figure2_table4"] == [214,216]
    assert x == s["late_abstract_table1_table2"][::-1]
    assert s["late_fig1_early_box"][::-1] == s["n_short_2019"]
    print("SWEET follow-up: 2019, later exclusions, recovered denominators, reversed 2024 tabulation:",
          s["n_short_2019"],s["late_additional_exclusions_in_prose"],x,s["late_abstract_table1_table2"])
    assert [sum(s["late_table1_male_by_stated_arm"]),sum(s["late_table1_female_by_stated_arm"])] == s["late_table4_male_female"][::-1]
    # Move the unordered pairs to arms by the surviving arm sizes, then use
    # the 2019 table's male and female totals as nested-set constraints.
    pairs = list(zip(s["late_table1_male_by_stated_arm"],s["late_table1_female_by_stated_arm"]))[::-1]
    possible = []
    for candidate in itertools.product(*[(p,p[::-1]) for p in pairs]):
        if all(m+f==n and m<=m0 and f<=f0 for (m,f),n,m0,f0 in zip(candidate,x,s["early_male"],s["early_female"])):
            if list(map(sum,zip(*candidate))) == s["late_table4_male_female"]:
                possible.append(candidate)
    assert possible == [((138,76),(131,85))]
    print("SWEET unique compatible printed count-pair assignment, given subset assumptions:",possible)
    zs = list(s["late_fig3_risk"].values())
    f3 = list(map(sum,zip(*zs)))
    assert f3 == [205,225]
    assert list(map(sum,zip(zs[0][::-1],*zs[1:]))) == x
    assert all(same_percent(a,b,p,2) for a,b,p in zip(s["integer_matches_only"],x,s["dfs_pct_late"]))
    print("SWEET Fig 3 totals vs Fig 2, numerical percentage matches (not KM event estimates):",f3,x,s["integer_matches_only"])

    f = B["class01"]
    assert sum(f["adjuvant_by_arm"])==409
    assert same_percent(s["late_adjuvant"],s["late_total"],47.67,2)
    assert same_percent(sum(f["adjuvant_by_arm"]),f["n"],39.36,2)
    print("Adjuvant treatment overall: SWEET 47.67% vs CLASS-01 39.36%")
    assert [n-m for n,m in zip(f["randomized"],f["excluded_before_or_intraoperatively"])] == f["main_text_n"]["main"]
    for a,b in [("main","main_figure2a"),("pp","pp_efigure2b"),("as_treated","as_treated_efigure2a")]:
        assert f["main_text_n"][a] == f["diagram_n"][b][::-1]
        print("CLASS-01",a,"text",f["main_text_n"][a],"figure",f["diagram_n"][b])
    assert f["main_figure2bcd_n"]==f["early_table1_clinical_tnm"]
    assert f["main_figure2bcd_n"] != {k:v for k,v in f["later_table1_pathology_tnm"].items() if k in f["main_figure2bcd_n"]}
    assert list(map(sum,zip(*f["main_figure2bcd_n"].values()))) == f["main_text_n"]["main"]
    a = f["rmst_horizon_month"]
    lost = [float(round_half_up(a-b,1)) for b in f["rmst_month"]]
    lost_ci = [[float(round_half_up(a-u,1)),float(round_half_up(a-l,1))] for l,u in f["rmst_ci_month"]]
    assert lost == [8.5,7.5] and lost_ci == [[7.2,9.8],[6.2,8.7]]
    assert 12*f["reported_errant_lost_time_years"] > a
    print("CLASS-01 restricted mean time lost, months",lost,lost_ci,"restricted mean survival ratio",f["rmst_month"][0]/f["rmst_month"][1])
    y = f["three_year_dfs"]
    assert y["ci_lower_pp"]>y["margin_pp"] and y["posthoc_exclude_pathologic_stage_I_lower_pp"]<y["margin_pp"]
    z = B["class02"]
    print("CLASS02 absolute primary composite rate difference (pp)",100*(z["primary_safety_e"][0]/z["primary_safety_n"][0]-z["primary_safety_e"][1]/z["primary_safety_n"][1]))


def open_sources():
    q = S["sweet"]
    for k in ["early","later","registry"]+list(q["figures"]):
        info = q[k] if k in q else q["figures"][k]
        data = get(info["raw"])
        digest(data,info["sha256"],"SWEET "+k)
        if k=="later":
            graphic = ET.fromstring(data).findall(".//graphic")
            hrefs = {v.attrib.get("{http://www.w3.org/1999/xlink}href") for v in graphic}
            assert {v["raw"].rsplit("/",1)[-1] for v in q["figures"].values()}.issubset(hrefs)
        if k=="registry":
            r = json.loads(data)["protocolSection"]["outcomesModule"]
            assert r["secondaryOutcomes"][0]["measure"]=="3-year disease free survival rate"
    for k in ("class01","class02"):
        info = S[k]["registry"]
        digest(get(info["raw"]),info["sha256"],k+" registry")


def check_jama(file_args):
    for s,p in file_args:
        if not p:continue
        doc=S["class01"][s]
        raw=Path(p).read_bytes()
        digest(raw,doc["sha256"],"CLASS-01 "+s)
        if s=="protocol":
            proc=subprocess.run(["pdftotext","-layout","-","-"],input=raw,capture_output=True,check=True)
            pages=proc.stdout.decode("utf-8").split("\f")
            assert "3-year overall survival rate" in pages[16] and "3-year disease-free survival rate" in pages[16]
            assert "the date of death of any" in pages[65]
        if s=="appendix":
            proc=subprocess.run(["pdftotext","-layout","-","-"],input=raw,capture_output=True,check=True)
            assert "Cause of Death" in proc.stdout.decode("utf-8")


def catalogs():
    for x in D["novelty"]["snapshots"]:
        raw=get(x["url"])
        rs=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
        ds=[doi(r[x["column"]]) for r in rs]
        sh=hashlib.sha256(raw).hexdigest()
        hits=sorted(set(D["novelty"]["targets"]).intersection(ds))
        if sh==x["sha256"]:
            assert len(rs)==x["rows"] and ds[0]==x["first_doi"] and hits==x["hits"]
        print(x["name"],len(rs),sh,"positive control",x["first_doi"] in ds,"matches",hits)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--open-sources",action="store_true",help="download original open registry/XML/figures and verify byte hashes")
    p.add_argument("--jama-protocol",help="local JAMA original Supplement 1 PDF from the public article")
    p.add_argument("--jama-fig2",help="local publisher original Figure 2 PNG")
    p.add_argument("--jama-supp2",help="local JAMA original Supplement 2 PDF")
    p.add_argument("--catalogues",action="store_true",help="refresh exact DOI matches in three public catalogues")
    a=p.parse_args()
    verify_numbers()
    if a.open_sources:open_sources()
    check_jama([("protocol",a.jama_protocol),("figure2",a.jama_fig2),("appendix",a.jama_supp2)])
    if a.catalogues:catalogs()
