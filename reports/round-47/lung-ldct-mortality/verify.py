#!/usr/bin/env python3
"""Reproduce screening denominators and source checks. Python 3; raw mode needs pdftotext."""
import argparse
import hashlib
import json
import math
import re
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
from html.parser import HTMLParser
from pathlib import Path

HERE = Path(__file__).resolve().parent


def compact(s):
    return " ".join(s.split())


def flatten(node):
    return compact("".join(node.itertext()))


class VisibleHTML(HTMLParser):
    def __init__(self):
        super().__init__()
        self.values = []

    def handle_data(self, data):
        self.values.append(data)


def fetch_sources(root, sources):
    root.mkdir(parents=True, exist_ok=True)
    for name, desc in sources["verification_inputs"].items():
        p = root / name
        if not p.exists():
            req = urllib.request.Request(desc["url"], headers={"User-Agent": "Mozilla/5.0 (public research audit)"})
            with urllib.request.urlopen(req, timeout=80) as r:
                p.write_bytes(r.read())


def raw_verify(root, s, sources):
    hashes = {}
    for name, desc in sources["verification_inputs"].items():
        b = (root / name).read_bytes()
        digest = hashlib.sha256(b).hexdigest()
        if desc.get("sha256"):
            assert digest == desc["sha256"], (name, digest, desc["sha256"])
        hashes[name] = digest
    def pdf(name, first, last):
        return subprocess.check_output(["pdftotext", "-f", str(first), "-l", str(last), "-layout",
                                        str(root / name), "-"], stderr=subprocess.DEVNULL).decode()
    a = pdf("clus2022-iaslc-alt.pdf", 29, 29)
    b = pdf("clus2022-iaslc-alt.pdf", 30, 30)
    assert "OA05.05" in a and "February 28, 2022" in a
    assert "6657 eligible participants" in a
    assert "in 3.5%" in a and "22.6%" in a and "19.1% decrease" in a
    assert "68.6% and 30.0%" in a
    assert re.search(r"\(N = 3512\).*?\(N = 3145\)", b)
    assert re.search(r"Lung cancers \(No\.\)\s+79\s+7\s+86\s+31", b)
    assert re.search(r"Mortality of lung cancer\s+2\s+1\s+3\s+7", b)
    assert re.search(r"\bIA\s+64\s+5\s+69\s+13", b)
    assert re.search(r"\bIB\s+10\s+0\s+10\s+0", b)
    assert [86, 31] == s["clus2022"]["diagnosed"]
    assert [3, 7] == s["clus2022"]["lung_cancer_deaths"]

    assert (root / "clus18-fig1.jpg").read_bytes().startswith(b"\xff\xd8")
    assert s["clus2018"]["flowchart_excluded_ldct_declined_prior_lc_wrong"] == [32, 4, 2]
    assert s["clus2018"]["flowchart_excluded_control_declined_prior_lc"] == [18, 4]
    base = " ".join(flatten(v) for v in ET.parse(root / "clus18-pubmed.xml").findall(".//Article/Abstract/AbstractText"))
    for fragment in ["6717", "3550 to LDCT", "3167 to standard care", "3512 participants",
                     "3145 participants", "51 participants", "versus 10", "stage I: 48 vs 2", "74.1% increase"]:
        assert fragment in base, fragment
    assert s["clus2018"]["stage_i"] == [48, 2]
    v2 = " ".join(flatten(v) for v in ET.parse(root / "clus23-v2-pubmed.xml").findall(".//Article/Abstract/AbstractText"))
    for term in ["4395 participants", "70 lung cancers", "91.4%"]:
        assert term in v2, term

    for year, page, key in [("2025", 2, "20%-31%"), ("2023", 2, "显著降低31%")]:
        f = "ldct" + year
        original = ET.parse(root / (f + ".xml")).getroot()
        assert original.findtext("./front/article-meta/article-id[@pub-id-type='doi']") == s["guidelines"][year]["id"]
        paragraph = next(flatten(v) for v in original.findall("./body//p") if key in flatten(v))
        assert key in pdf(f + ".pdf", page, page)
        refs = {v.findtext("label"): flatten(v) for v in original.findall(".//ref-list/ref")}
        if year == "2025":
            assert "NELSON" in paragraph
            assert s["guidelines"][year]["ref5"] in refs["5"]
            assert s["guidelines"][year]["ref6"] in refs["6"]
        else:
            assert "并非随机对照研究" in paragraph
            assert s["guidelines"][year]["ref17"] in refs["17"]
            assert s["guidelines"][year]["ref18"] in refs["18"]

    n = flatten(ET.parse(root / "nlst-pubmed.xml").find(".//Article/Abstract"))
    assert "20.0%" in n and "6.8 to 26.7" in n and "P=0.004" in n
    original_nlst = flatten(ET.parse(root / "nlst.xml").getroot())
    assert re.search(r"\b356\b", original_nlst) and re.search(r"\b443\b", original_nlst)
    assert re.search(r"144,?103", original_nlst) and re.search(r"143,?368", original_nlst)
    n = flatten(ET.parse(root / "nelson-pubmed.xml").find(".//Article/Abstract"))
    for term in ["13,195 men", "2594 women", "0.76", "0.61 to 0.94", "0.67", "0.38 to 1.14", "2.50", "3.30"]:
        assert term in n, term

    r = json.loads((root / "clus-reg.json").read_text())["protocolSection"]
    g = s["registry"]
    assert r["identificationModule"]["nctId"] == g["id"]
    assert r["statusModule"]["startDateStruct"]["date"] == g["study_start"]
    assert r["statusModule"]["studyFirstPostDateStruct"]["date"] == g["first_post"]
    assert r["designModule"]["enrollmentInfo"] == {"count": g["enrollment_estimated"], "type": "ESTIMATED"}
    r = r["outcomesModule"]
    pick = lambda o: [o["measure"],o["timeFrame"]]
    assert [pick(o) for o in r["primaryOutcomes"]] == [g["primary"]]
    assert [pick(o) for o in r["secondaryOutcomes"]] == g["secondary"]
    p = VisibleHTML()
    p.feed((root / "clus26-preprint.html").read_text())
    t = compact(" ".join(p.values))
    for term in ["11.7 years", "0.44", "0.21 to 0.90", "0.026", "0.760", "22 Jul 2026"]:
        assert term in t, term
    m = flatten(ET.parse(root / "li22-pubmed.xml").find(".//Article/Abstract"))
    m = compact(m.replace("·", "."))
    for term in ["1 016 740", "223 302", "79 581", "143 721", "0.69", "0.53-0.92", "0.010", "inverse probability weighting"]:
        assert term in m.lower(), term
    return hashes


def fisher(a, n, b, m):
    """Two-sided, fixed margins, all tables whose probability is at most observed."""
    positives = a + b
    w = lambda k: math.comb(n, k) * math.comb(m, positives - k)
    v = w(a)
    total = sum(w(k) for k in range(max(0, positives - m), min(n, positives) + 1) if w(k) <= v)
    return total / math.comb(n + m, positives)


def contrast(x, n, p=True):
    a, b = x
    u, v = n
    fa, fb = a/u, b/v
    out = {
        "event_counts": x, "denominators": n, "percent": [100*fa, 100*fb],
        "difference_ldct_minus_control_pp": 100*(fa-fb), "crude_ratio": fa/fb,
        "crude_relative_reduction_pct": 100*(1-fa/fb)
    }
    if p:
        out["fisher_two_sided_raw_counts"] = fisher(a,u,b,v)
    return out


def compute(s):
    early, cut = s["clus2018"], s["clus2022"]
    n = cut["table_analytic_arm_totals_ldct_control"]
    nbase = early["randomized_ldct_control"]
    d = cut["lung_cancer_deaths"]
    fatal = contrast(d, cut["diagnosed"])
    analytic = contrast(d, n)
    stage_case = contrast(early["stage_i"], early["diagnosed"], False)
    assert sum(n) == cut["methods_label_randomized_total"] == sum(early["underwent_ldct_or_questionnaire"])
    flow_losses = [u-v for u,v in zip(nbase,n)]
    assert flow_losses == [sum(early["flowchart_excluded_ldct_declined_prior_lc_wrong"]),sum(early["flowchart_excluded_control_declined_prior_lc"])]
    assert sum(flow_losses)==sum(early["flowchart_total_exclusions_declined_prior_lc_wrong"])==60
    assert [round(v,1) for v in fatal["percent"]] == cut["lung_cancer_death_percent_in_abstract"]
    assert round(-fatal["difference_ldct_minus_control_pp"], 1) == cut["labeled_decrease_pct"]
    assert round(stage_case["difference_ldct_minus_control_pp"], 1) == early["quoted_increase_pct"]
    assert sum(s["li2022"]["took_one_off_scan_vs_did_not"]) == s["li2022"]["high_risk"]

    nlst = s["nlst"]
    projected = contrast(nlst["lung_cancer_deaths"], nlst["person_years"], False)
    nelson = s["nelson"]
    reductions = {
        "NLST_original_published": nlst["published_reduction_pct"],
        "NLST_from_exact_person_years_crude": projected["crude_relative_reduction_pct"],
        "NELSON_T10_male_primary": 100*(1-nelson["male_10_year_mortality_rr"]),
        "NELSON_T10_female_subgroup": 100*(1-nelson["female_10_year_mortality_rr"]),
        "Li_high_risk_IPW_Cox": 100*(1-s["li2022"]["published_weighted_mortality_hr"])
    }
    a, b = nlst["lung_cancer_deaths"]
    u, v = nlst["person_years"]
    return {
        "clus2022_case_fatality": fatal,
        "clus2022_analytic_arms_crude": analytic,
        "clus2022_randomized_denominators_fixed_known_deaths_scenario": contrast(d,nbase),
        "clus2022_case_only_over_analytic_abs_percentage_point_ratio": fatal["difference_ldct_minus_control_pp"]/analytic["difference_ldct_minus_control_pp"],
        "clus2022_analytic_difference_per_1000": 10*analytic["difference_ldct_minus_control_pp"],
        "clus_flow_randomized_less_analyzed": flow_losses,
        "clus_flow_total_exclusions_declined_prior_lung_cancer_incorrect_screening": early["flowchart_total_exclusions_declined_prior_lc_wrong"],
        "clus2018_stage_distribution_among_cases": stage_case,
        "clus2018_early_detections_per_analytic_arm": contrast(early["stage_i"],n,False),
        "clus2018_early_detections_per_randomized_arm_fixed_numerators_scenario": contrast(early["stage_i"],nbase,False),
        "clus2022_stage_i_distribution_among_cases": contrast(cut["stage_i_ia_ib"],cut["diagnosed"],False),
        "nlst_rates_per_100000_person_years": [1e5*a/u,1e5*b/v],
        "published_reductions_pct_and_reference_calc": reductions,
        "published_NELSON_female_interval_contains_1": nelson["female_ci"][0] < 1 < nelson["female_ci"][1],
        "clus2026_adjusted_subdistribution_hr": s["clus2026"]["adjusted_subdistribution_hr"]
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", type=Path)
    ap.add_argument("--fetch", action="store_true", help="download missing anchors from their public endpoints")
    args = ap.parse_args()
    s = json.loads((HERE / "source-values.json").read_text())
    sources = json.loads((HERE / "sources.json").read_text())
    if args.fetch:
        assert args.raw_dir, "--fetch requires --raw-dir"
        fetch_sources(args.raw_dir, sources)
    if args.raw_dir:
        result = raw_verify(args.raw_dir, s, sources)
        print(f"Parsed {len(result)} downloaded primary-source anchors.", file=__import__("sys").stderr)
    print(json.dumps(compute(s), ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
