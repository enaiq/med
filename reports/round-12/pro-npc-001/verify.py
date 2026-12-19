#!/usr/bin/env python3
"""Reproduce the aggregate checks with Python 3; optional public-source checks."""
import argparse
import csv
import hashlib
import io
import json
import re
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
from decimal import Decimal, ROUND_HALF_UP
from math import comb
from pathlib import Path

E = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
D = E["data"]
U = E["published_units"]


def halfup(n, digits=0):
    return Decimal(str(n)).quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP)


def ceil_div(n, d):
    return -(-n // d)


def rounded_count_range(total, lo, hi, base):
    """Inclusive integer count range, lo/base <= count/total < hi/base."""
    return (ceil_div(lo * total, base), ceil_div(hi * total, base) - 1)


def positive_bounds(tp, ppv):
    """Integer positive-set size given tp and PPV rounded to 0.1 pp."""
    mid = int(Decimal(str(ppv)) * 100)
    lo, hi = 2 * mid - 10, 2 * mid + 10
    scale = 20000
    # mid is percentage multiplied by 100, so limits use +/- 0.05 pp.
    return (tp * scale // hi + 1, tp * scale // lo)


def feasible_binary_case_totals(table, fixed_d=None, fixed_tp=None):
    """One complete participant universe, integer counts and half-up rounding."""
    n = table["screened"]
    p_sens = table["sensitivity_percent"]
    p_spec = table["specificity_percent"]
    ppv_tenths = int(Decimal(str(table["ppv_percent"])) * 10)
    out = {}
    for d in [fixed_d] if fixed_d is not None else range(1, n):
        present = n - d
        tp0, tp1 = rounded_count_range(d, 10*p_sens-5, 10*p_sens+5, 1000)
        tn0, tn1 = rounded_count_range(present, 10*p_spec-5, 10*p_spec+5, 1000)
        fp0, fp1 = present - tn1, present - tn0
        # Necessary bounds on TP given any admissible FP:
        # PPV lower limit is inclusive, upper limit exclusive.
        pp_lo, pp_hi = 2*ppv_tenths - 1, 2*ppv_tenths + 1
        pp_scale = 2000
        tp0 = max(tp0, ceil_div(fp0 * pp_lo, pp_scale - pp_lo))
        tp1 = min(tp1, ceil_div(fp1 * pp_hi, pp_scale - pp_hi) - 1)
        if fixed_tp is not None:
            tp0, tp1 = max(tp0, fixed_tp), min(tp1, fixed_tp)
        found = []
        for tp in range(tp0, tp1 + 1):
            pp0, pp1 = positive_bounds(tp, table["ppv_percent"])
            p0, p1 = max(pp0, tp+fp0), min(pp1, tp+fp1)
            if p0 <= p1:
                found.append((tp, p0, p1))
        if found:
            out[d] = found
    return out


def aggregate_checks():
    x = D["main"]
    assert sum(x["excluded_in_screening_flow"]) == 1471
    assert x["proposed_screening_visits"] - sum(x["excluded_in_screening_flow"]) == x["built_screened"]
    assert x["eligible_by_arm"][0] - sum(x["excluded_in_screening_flow"]) == x["analyzed_by_arm"][0]
    assert x["nonparticipants"] + x["built_screened"] == x["analyzed_by_arm"][0]
    for variable, key in [
        ("case_mortality_flow","npc_death"),("clinically_confirmed_case_flow","npc_incidence"),
        ("all_cause_flow","all_cause")
    ]:
        assert [sum(arm) for arm in x[variable]] == x["outcomes"][key]["event"]
    ratios = []
    for k, z in x["outcomes"].items():
        crude = [e/p for e,p in zip(z["event"], z["person_years"])]
        rr = [pr / (r*U["current_main"]) for pr,r in zip(z["printed_rate"],crude)]
        ratios.extend(rr)
        print(k, "per 1000:", [round(r*1000,8) for r in crude],
              "per 100000:", [round(r*100000,8) for r in crude], "printed/crude:", [round(r,5) for r in rr])
    assert 94.98 < min(ratios) < 95.0 and 113.0 < max(ratios) < 113.02
    for item, event_key in [("interim","npc_deaths"),("preprint","npc_deaths")]:
        z = D[item]
        c = [100000*e/p for e,p in zip(z[event_key],z["person_years"])]
        print(item, "crude death per 100000:", [round(r,8) for r in c])
        if item == "interim":
            assert [float(halfup(r,1)) for r in c] == z["printed_case_death_rate"]
    assert x["figure_2c"]["screening"] == D["domestic"]["table_1_screening"]
    assert x["figure_2c"]["control"] == D["domestic"]["table_1_control"]
    assert x["figure_2c"]["axis_inset"] == D["domestic"]["figure_1_axis_inset"]
    assert x["figure_2c"]["years"] == D["domestic"]["table_1_years"]
    sens = D["lou"]["antibody_sensitivity"]
    model_rates = D["lou"]["scenario_numerators"][:2]
    nns_lou = [round(1/(sens*s/U["lou_scenarios"])) for s in model_rates]
    nns_misunit = [round(1/(sens*s/U["chinese_background"])) for s in model_rates]
    assert nns_lou == D["lou"]["nns_reported"]
    assert nns_misunit == [56561, 22624]
    print("Lou NNS, per-100000 model vs same numerators per-1000000:", nns_lou, nns_misunit)
    print("Chinese 20-50 per million converted per 100000:", [k*100000/U["chinese_background"] for k in D["domestic"]["background_rate_numerators"]])


def design_checks():
    t = D["initial"]["by_city_town_arms"]
    city_limits = comb(sum(t["sihui"]), t["sihui"][0]) * comb(sum(t["zhongshan"]), t["zhongshan"][0])
    global_limits = comb(sum(map(sum,t.values())),sum(k[0] for k in t.values()))
    assert city_limits == D["initial"]["permutation_case_counts"]["fixed_arms_within_each_city"]
    assert global_limits == D["initial"]["permutation_case_counts"]["fixed_global_arms_only"]
    print("Permutations: preserve allocation by city vs only global totals",city_limits,global_limits)


def diagnostic_checks():
    z = D["diagnostics"]
    for key in z["table"]:
        assert z["table"][key] == z["hk_official"][key]
    n, d, tp = (z["prose"][k] for k in ["screened","diseased","detected"])
    assert int(halfup(100*tp/d)) == z["prose"]["sensitivity_percent"]
    p0,p1 = positive_bounds(tp,z["prose"]["ppv_percent"])
    assert (p0,p1) == (1660,1684)
    sp_range = [100*(1-(p-tp)/(n-d)) for p in (p1,p0)]
    assert all(int(halfup(s)) == z["prose"]["specificity_percent"] for s in sp_range)
    print("JNCI prose sensitivity, possible positive count, specificity:",100*tp/d,(p0,p1),sp_range)
    tab = z["table"]
    t0,t1 = rounded_count_range(d, 745, 755,1000)
    assert (t0,t1) == (123,124)
    combos = feasible_binary_case_totals(tab)
    assert list(combos) == list(range(167,210))
    assert feasible_binary_case_totals(tab,fixed_d=165) == {}
    assert feasible_binary_case_totals(tab,fixed_tp=112) == {}
    print("JNCI table possible totals, lower/upper configurations:", min(combos),max(combos),combos[167],combos[209])
    print("If only the sensitivity used D=165: TP", t0, t1)
    m = D["initial"]
    assert (int(halfup(100*m["detected"]/m["diseased"])), float(halfup(100*m["detected"]/m["screen_positive"],1))) == (93,4.4)
    m = D["interim"]
    d, tp, positive, n = (m[k] for k in ["diseased_among_screened","detected_among_screened","ever_screen_positive","screened"])
    sn,sp,ppv = 100*tp/d,100*(1-(positive-tp)/(n-d)),100*tp/positive
    assert [float(halfup(k,2)) for k in (sn,sp,ppv)] == [90.32,96.23,4.81]
    print("Zhongshan interim complete 2x2: SN, SP, PPV, in per cent:",sn,sp,ppv)


def download(url):
    r = urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(r,timeout=35) as f:
        return f.read()


def pdf_pages(raw):
    return subprocess.run(["pdftotext","-layout","-","-"], input=raw, stdout=subprocess.PIPE, check=True).stdout.decode("utf-8").split("\f")


def common_space(t):
    return " ".join(t.split())


def originals():
    s = E["sources"]
    files = [("main","pdf_author_post"),("pre","url"),("domestic","url"),("consensus","xml"),("hk","url")]
    data = {}
    for k,field in files:
        info = s[k]
        raw = download(info[field])
        digest = hashlib.sha256(raw).hexdigest()
        assert digest == info["sha256"], (k,digest,info["sha256"])
        data[k] = raw
        print("Source digest OK", k, digest)
    m = pdf_pages(data["main"])
    assert all(v in common_space(m[5]) for v in ["10,954 11,339","706 776","168 232","1,952,863 2,097,398","1,949,483 2,094,114","552.3 532.0","34.4 37.1","8.2 12.5","0.70 (0.49 to 0.997)","Cumulative NPC mortality (per 1,000)"])
    assert "NPC deaths per 1,000 person-years versus 12.5" in common_space(m[0])
    f2 = m[6]
    for seq in (D["main"]["figure_2c"]["control"],D["main"]["figure_2c"]["screening"]):
        assert " ".join(map(str,seq)) in common_space(f2.replace(",",""))
    q = pdf_pages(data["pre"])
    assert "201 1,731,895" in common_space(q[23]) and "152 1,624,304" in common_space(q[23])
    assert re.search(r"8\.0 per 1000 person-years",common_space(q[11]))
    h = pdf_pages(data["hk"])
    assert "52 508 persons" in common_space(h[3])
    assert "75%, 95% and 5.1%" in common_space(h[4])
    assert "June 2025" in common_space(h[9])
    c = pdf_pages(data["domestic"])
    assert "20~50/1 000 000人年" in common_space(c[3])
    for seq in (D["domestic"]["table_1_control"],D["domestic"]["table_1_screening"]):
        # PDF prints a thin/ordinary thousands separator instead of commas.
        label = " ".join(f"{x:,}".replace(","," ") for x in seq)
        assert label in common_space(c[3]), label
    root = ET.fromstring(data["consensus"])
    table = root.find(".//table-wrap[@id='djad012-T1']")
    in_xml = [common_space(" ".join(el.itertext())) for el in table.findall(".//tr")]
    assert all(any(v in row for row in in_xml) for v in ("52 508","= 75%","= 95%","= 5.1%"))
    assert any(all(v in common_space(" ".join(el.itertext())) for v in ("52 541","112 screen-detected NPC of 165","97% and 6.7%")) for el in root.findall(".//p"))
    print("Primary anchors: main/preprint/domestic/JNCI/Hong Kong OK")


def doi(s):
    return s.lower().strip().split("doi.org/")[-1]


def catalogues():
    n = E["novelty"]
    for m in n["public_catalogues"]:
        raw = download(m["url"])
        dig = hashlib.sha256(raw).hexdigest()
        rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
        assert rows and m["doi_column"] in rows[0]
        d = [doi(x[m["doi_column"]]) for x in rows if x[m["doi_column"]]]
        found = sorted(set(n["exact_doi_targets"]).intersection(d))
        print(m["name"], "rows",len(rows),"digest",dig,"positive control",m["first_doi"] in d,"matches",found)
        if dig == m["sha256"]:
            assert len(rows) == m["rows"] and d[0] == m["first_doi"] and not found


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--originals",action="store_true")
    p.add_argument("--catalogues",action="store_true")
    a = p.parse_args()
    aggregate_checks()
    design_checks()
    diagnostic_checks()
    if a.originals:
        originals()
    if a.catalogues:
        catalogues()
