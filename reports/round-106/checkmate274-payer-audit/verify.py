#!/usr/bin/env python3
"""Aggregate cross-source verification for CheckMate 274 and one payer submission."""
import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
import hashlib
import json
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent


def pct(k, n):
    return (Decimal(100) * k / n).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)


def solve_n(k, published, maximum=709):
    return [n for n in range(k, maximum + 1) if pct(k, n) == Decimal(str(published))]


def verify_registry(d, f):
    reg = json.loads(f.read_text())
    o = reg["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
    src = d["cm274"]
    dfs = src["dfs_original"]
    for item, expected_arms, expected_result in (
        (o[0], src["randomized_arms"], dfs["itt_adjusted_hr_ci"]),
        (o[1], src["pdl1_pos_irt_arms"], dfs["pdl1_reg_hr_ci"]),
    ):
        ids = {entry["id"]: entry["title"] for entry in item["groups"]}
        ns = {ids[entry["groupId"]]: int(entry["value"]) for entry in item["denoms"][0]["counts"]}
        assert [ns["Nivolumab"], ns["Placebo"]] == expected_arms
        ar = item["analyses"][0]
        assert [float(ar[k]) for k in ["paramValue", "ciLowerLimit", "ciUpperLimit"]] == expected_result
    assert [v["type"] for v in o[:2]] == d["sources"]["trial_registry"]["outcome_types"]
    ids = {entry["id"]: entry["title"] for entry in o[0]["groups"]}
    median = {ids[m["groupId"]]: float(m["value"])
              for m in o[0]["classes"][0]["categories"][0]["measurements"]}
    assert [median["Nivolumab"], median["Placebo"]] == dfs["itt_registry_median_months"]
    assert float(o[0]["analyses"][0]["pValue"]) == dfs["p_value_itt"]
    assert float(o[1]["analyses"][0]["ciPctValue"]) == dfs["pdl1_pctci"]
    assert float(o[1]["analyses"][0]["pValue"]) == dfs["p_value_pdl1"]
    v = next(m for m in o[1]["classes"][0]["categories"][0]["measurements"] if m["value"] == "NA")
    assert float(v["lowerLimit"]) == dfs["pdl1_reg_nivolumab_median_lower_95"]
    print("ClinicalTrials.gov aggregate number and adjusted hazard-ratio fields verified")


def verify_pdf(d, f):
    txt = subprocess.check_output(["pdftotext", "-layout", str(f), "-"], text=True)
    blocks = list(re.finditer(r"试验类型\s*(10|[1-9])(?![0-9])", txt))
    types = [int(x.group(1)) for x in blocks]
    s = d["payer_scope"]
    assert types == s["fixed_numbered_rows"] * s["printed_copies"]
    byrow = {x["row"]: x for x in s["rct_rows"]}
    for i, match in enumerate(blocks):
        row = int(match.group(1))
        k = blocks[i + 1].start() if i + 1 < len(blocks) else len(txt)
        block = txt[match.end():k]
        if row == s["excluded_row"]["row"]:
            assert "匹配调整间接比较" in re.sub(r"\s+", "", block)
            continue
        target = byrow[row]
        control = re.search(r"试验对照药品\s*([^\n]+)", block).group(1).strip()
        efficacy = block.split("对主要临床结局指标改善情况")[1].split("试验数据结果证明文件")[0]
        compact = re.sub(r"\s+", "", efficacy)
        assert re.search(fr"CheckMate-?{target['trial']}", compact, re.I)
        n = int(re.search(r"入(\d+)例", compact).group(1))
        mask = "open" if "开放标签" in compact else "double" if "双盲" in compact else ""
        assert (control, n, mask) == (target["payer_control"], target["payer_n"], target["payer_mask"])
        if row == 4:
            assert "降低疾病进展风险52%" in compact
        if row == 5:
            assert "22.0vs10.9个月（HR0.71）" in compact
        if row == 8:
            assert "14.3vs10.3个月" in compact
        if row == 10:
            assert "化疗/PBO" in compact
    print("NHSA PDF:", len(types), "printed rows, both copies recovered; 9 distinct RCTs plus one MAIC")


def check_sources(d, folder):
    for doc in d["sources"].values():
        if "file" not in doc:
            continue
        p = folder / doc["file"]
        assert hashlib.sha256(p.read_bytes()).hexdigest() == doc["sha256"], p
        print("sha256 verified:", p.name)
    k = d["sources"]["nhsa_main"]
    if (folder / k["official_copy"]).exists():
        assert (folder / k["file"]).read_bytes() == (folder / k["official_copy"]).read_bytes()
        print("Both NHSA site paths yielded byte-identical PDFs")
    verify_registry(d, folder / d["sources"]["trial_registry"]["file"])
    verify_pdf(d, folder / k["file"])


def check_index(d, folder):
    for doc in d["novelty"]["lists"]:
        p = folder / doc["file"]
        assert hashlib.sha256(p.read_bytes()).hexdigest() == doc["sha256"]
        with p.open(encoding="utf-8-sig", newline="") as stream:
            rows = list(csv.DictReader(stream))
        hits = sum(any(k in str(row).casefold() for k in d["novelty"]["terms_casefolded"]) for row in rows)
        assert (len(rows), hits) == (doc["rows"], doc["hits"])
        print("public index exact identifiers:", p.name, len(rows), hits)


def audit(d):
    case = d["cm274"]
    sc = d["payer_scope"]
    rows = sc["rct_rows"]
    assert [r["row"] for r in rows] == [i for i in sc["fixed_numbered_rows"] if i != sc["excluded_row"]["row"]]
    assert [r["row"] for r in rows if sum(r["arms"]) != r["payer_n"]] == [5]
    assert [r["row"] for r in rows if r["payer_mask"] != r["source_mask"]] == [9]
    assert [r["row"] for r in rows if r["payer_control"] == "安慰剂" and r["source_control_class"] == "active"] == [8]
    assert sum(case["randomized_arms"]) == 709 and sum(case["treated_arms"]) == 699
    assert [a + b for a, b in zip(case["mibc_arms"], case["upper_tract_arms"])] == case["randomized_arms"]
    assert [a + b for a, b in zip(case["upper_tract_renal_pelvis_arms"], case["upper_tract_ureter_arms"])] == case["upper_tract_arms"]
    print("NHSA unique trial rows mismatching sample/mask/control: 5/9/8; CM274 randomized 353+356=709; treated 351+348=699")
    cn = sc["cm649_china"]
    g = sc["cm649_global"]
    diff = lambda a: Decimal(str(a[0])) - Decimal(str(a[1]))
    assert (sum(cn["arms"]), diff(cn["median_os_months"])) == (208, Decimal("4.0"))
    assert (sum(g["arms"]), diff(g["median_os_months"])) == (1581, Decimal("2.1"))
    print("CM649 same-conference 5y OS medians: China N=208 difference 4.0m; global N=1581 difference 2.1m")
    os743 = sc["cm743_4_year_non_epithelioid"]["os_hr_ci"][0]
    assert (1 - Decimal(str(os743))) * 100 == 52
    print("CM743 non-epithelioid: 1 - OS HR 0.48 = 0.52; endpoint OS")
    c = case["cadth_table2"]
    assert c["pdl1_header_n"] == case["randomized_arms"]
    for outcome, pair in c["pdl1_signal"].items():
        out = [solve_n(k, published) for k, published in pair]
        assert out == [[n] for n in c["table14_pdl1_header_n"]]
        bad = [str(pct(k, n)) for (k, _), n in zip(pair, c["pdl1_header_n"])]
        print("CADTH Table 2", outcome, "implied n", out, "percents with displayed n", bad)
    dfs = case["dfs_original"]
    assert [sum(arm) for arm in dfs["fda_itt_event_components_local_distant_death_baseline"]] == dfs["fda_itt_events"]
    assert dfs["p_value_itt"] < dfs["fda_dfs_boundary_itt"]
    assert dfs["p_value_pdl1"] < dfs["fda_dfs_boundary_pdl1"]
    print("Primary DFS positive-control: both FDA log-rank thresholds met; event components reconcile")
    itt = dfs["itt_tga_definitions"]
    pos = dfs["pdl1_tga_definitions"]
    assert (dfs["itt_registry_median_months"], dfs["p_value_itt"]) == (
        itt["primary"]["median_months"], itt["primary"]["p"])
    assert (dfs["itt_registry_median_months"], dfs["p_value_itt"]) != (
        itt["secondary"]["median_months"], itt["secondary"]["p"])
    match = (dfs["pdl1_reg_hr_ci"], dfs["pdl1_reg_nivolumab_median_lower_95"], dfs["p_value_pdl1"])
    assert match == (pos["secondary"]["hr_ci_98_72"], pos["secondary"]["nivolumab_median_lower_95"], pos["secondary"]["p"])
    assert match != (pos["primary"]["hr_ci_98_72"], pos["primary"]["nivolumab_median_lower_95"], pos["primary"]["p"])
    assert pos["primary"]["hr_ci_98_72"] == dfs["pdl1_nejm_hr_ci"]
    assert pos["primary"]["nivolumab_median_lower_95"] == case["cadth_table2"]["corrected_pdl1_dfs_median_ci_lower"]
    assert pos["primary"]["events"] == pos["secondary"]["events"] == dfs["fda_pdl1_events"]
    print("TGA Table 3 / ClinicalTrials.gov PRIMARY rows: ITT matches primary definition; PD-L1 matches secondary definition (HR, adjusted CI, median lower limit and p)")
    a = case["os_interim_2024_report"]
    assert (sum(a["itt"]["event_arms"]), sum(a["pdl1"]["event_arms"])) == (304, 84)
    assert sum(a["pdl1"]["event_arms"]) == a["tga_early_observed_pdl1_os_events"]
    print("OS events printed: ITT 304, PD-L1+ 84; minimum follow-up 31.6 and 11.4 months")
    print("2019-planned interim cut boundaries at assumed information levels:",
          a["sap_v2_planned_interim_boundary_itt_no2"], a["sap_v2_planned_interim_boundary_pdl1_no1"])
    f = case["five_year_report"]
    assert f["os_itt_hr_ci"][1] < 1 < f["os_itt_hr_ci"][2]
    assert pct(f["ctdna_assessable"], sum(case["randomized_arms"])) == Decimal("18.8")
    assert pct(f["ctdna_detectable"], f["ctdna_assessable"]) == Decimal("40.6")
    print("5y: OS still interim, ITT nominal CI includes 1; ctDNA 133/709 (18.8%), detectable 54/133 (40.6%)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--index-dir", type=Path)
    args = parser.parse_args()
    d = json.loads((HERE / "evidence.json").read_text())
    audit(d)
    if args.source_dir:
        check_sources(d, args.source_dir)
    if args.index_dir:
        check_index(d, args.index_dir)
