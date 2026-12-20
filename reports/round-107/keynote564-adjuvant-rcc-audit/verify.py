#!/usr/bin/env python3
"""KEYNOTE-564 public aggregate audit; optional original-file verification."""
import argparse
import csv
from decimal import Decimal as D
import hashlib
import html
import json
import math
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent


def read(p):
    return json.loads(p.read_text())


def rates_delta(pair):
    return D(str(pair[0])) - D(str(pair[1]))


def wald_p(z):
    return math.erfc(abs(z) / math.sqrt(2))


def q1_p(q):
    return wald_p(math.sqrt(q))


def ci(theta, se):
    return tuple(math.exp(x) for x in (theta, theta - 1.96 * se, theta + 1.96 * se))


def iv_dl(rows):
    """DerSimonian–Laird inverse-variance calculation on published log-HR and SE."""
    weights = [1 / se**2 for _, _, se in rows]
    fw = sum(weights)
    fixed = sum(w * x[1] for w, x in zip(weights, rows)) / fw
    q = sum(w * (x[1] - fixed)**2 for w, x in zip(weights, rows))
    c = fw - sum(w*w for w in weights) / fw
    tau2 = max(0.0, (q - (len(rows) - 1)) / c)
    random_w = [1 / (se**2 + tau2) for _, _, se in rows]
    rw = sum(random_w)
    theta = sum(w * x[1] for w, x in zip(random_w, rows)) / rw
    se = 1 / math.sqrt(rw)
    return theta, se, ci(theta, se), q


def aggregate_diagnostic(d):
    k = d["kn564"]
    x = k["dfs_definition"]["regulator_2021_06_14"]
    rec = [sum(a) for a in zip(x["local_only"], x["distant_only"], x["both"])]
    assert rec == x["recurrence_total"] == [108, 166]
    assert [a+b for a,b in zip(rec,x["death_without_recorded_recurrence"])] == x["dfs_events"] == [114,169]
    assert [a+b for a,b in zip(x["dfs_events"],x["censored"])] == k["randomized"]
    print("June 2021 DFS: 13+90+5+6=114; 26+131+9+3=169; published category ledger")
    a = k["dfs_first"]
    assert [sum(v) for v in zip(a["recurrence"], a["deaths"])] == a["events"]
    assert a["p_one_sided"] < a["p_boundary_onesided"]
    q = k["dfs_definition"]["nejm_2023_09_15"]
    assert [sum(v) for v in zip(q["recurrence"], q["death_without_recorded_recurrence"])] == q["dfs_events"]
    m = k["dfs_ia3"]
    assert m["events"] == q["dfs_events"]
    assert m["os_p_one_sided"] < m["p_boundary_onesided"]
    assert m["os_p_two_sided_printed"] < m["p_boundary_twosided"]
    assert abs(2 * m["os_p_one_sided"] - m["os_p_two_sided_printed"]) < .0005
    print("Formal DFS IA1 (.0010 < .0114 one-sided), OS IA3 (.0024 < .0072 one-sided)")
    g24 = rates_delta(m["os_24m_pct"])
    g48 = rates_delta(m["os_48m_pct"])
    assert (g24,g48) == (D("2.4"),D("5.2"))
    assert d["comparisons"]["cn_feb_labels_os_48_as_month"] == 24
    assert d["comparisons"]["cn_annual_attributes_to_fda2021_hr"] == m["hr_ci"][0] != a["hr_ci"][0]
    print(f"Same-cutoff OS difference: 24m {g24} pp, 48m {g48} pp; mislabel gap {g48-g24} pp")
    for year in (2022,2024):
        x = k[f"metastatic_stage_{year}"]
        assert [sum(z) for z in zip(x["m0"],x["m1_ned"])] == k["randomized"]
    assert k["metastatic_stage_2022"]["m1_ned"] == [29,29]
    assert k["metastatic_stage_2024"]["m1_ned"] == [29,28]
    assert k["metastatic_stage_2022"]["m0_high"] == [40,36]
    assert k["metastatic_stage_2024"]["m0_high"] == [40,37]
    assert [[sum(v) for v in zip(a,b)] for a,b in zip(m["os_m0"], m["os_m1"])] == [[55,496],[86,498]]
    print("M1 NED by source version: 29/29 -> 29/28; M0 high placebo 36 -> 37")
    for field,groups in (("pd_l1_counts_2024",("positive","negative","undetermined")),
                         ("sarcomatoid_counts_2024",("present","absent","unknown"))):
        assert [sum(z) for z in zip(*(k[field][g] for g in groups))] == k["randomized"]
    c = d["comparisons"]
    assert sum(c["cm914b_randomized"][:2]) == c["cm914b_total_quoted_cn"] == 619
    assert sum(c["cm914b_randomized"]) == 825
    assert sum(c["cm914a_itt"]) + sum(c["cm914b_randomized"]) == 1641
    assert sum(c["kn427_cohort_b"]) == 165 and c["tga_kn427_sentence_denominator"] == sum(k["randomized"])
    print("CheckMate 914 B full vs two-arm = 825/619; TGA adjacent study denominators 994 vs 165")
    tu = d["tuoad"]
    assert tu["abstract_methods_window"] != tu["abstract_results_window"]
    assert tu["abstract_treated_itt"] < tu["abstract_enrolled"] < tu["irl_actual_enrollment"]
    print(f"TUOAD-RCC treated/abstract enrolled = {100*tu['abstract_treated_itt']/tu['abstract_enrolled']:.1f}%, later register 100")


def reconstruct_meta(d):
    m = d["meta"]
    assert sum(m["trial_totals"]) == 3407
    overall = iv_dl(m["fig2A"])
    assert tuple(round(x,2) for x in overall[2]) == (.85,.69,1.04)
    print("Fig2A DL from printed inputs:", *(f"{x:.6f}" for x in overall[2]))
    for key,v in m["subgroups"].items():
        a,b = v["positive"],v["negative"]
        assert [i[0] for i in a] == [i[0] for i in b]
        pos = iv_dl(a)
        neg = iv_dl(b)
        assert [round(x,2) for x in pos[2]] == v["printed_pos_ci"]
        assert [round(x,2) for x in neg[2]] == v["printed_neg_ci"]
        q = ((pos[0]-neg[0])/math.hypot(pos[1],neg[1]))**2
        assert round(q,2) == v["printed_between_q"]
        assert round(q1_p(q),2) == v["printed_between_p"]
        intra = iv_dl([(u[0], u[1]-w[1], math.hypot(u[2],w[2])) for u,w in zip(a,b)])
        print(f"{key} positive/negative HR: {pos[2][0]:.6f} / {neg[2][0]:.6f}; between Q {q:.6f}, P {q1_p(q):.6f}")
        print(" Within-trial contrasts pooled:", *(f"{x:.6f}" for x in intra[2]), f"P={wald_p(intra[0]/intra[1]):.6f}")
    x = d["kn564"]["nejm_2024_subgroups"]
    for name in ("dfs_pdl1","dfs_sar","os_pdl1","os_sar"):
        y,n = x[name+"_yes"],x[name+"_no"]
        contrast = math.log(y[0]/n[0])
        se = math.hypot(math.log(y[2]/y[1])/3.92,math.log(n[2]/n[1])/3.92)
        print(name,*(f"{z:.6f}" for z in ci(contrast,se)),f"nominal P={wald_p(contrast/se):.6f}")
    odds = lambda a,b,n,m: a*(m-b)/((n-a)*b)
    for name,r in m["bju_safety"].items():
        n1,n0 = r["n"]
        if "grade34" in r:
            assert [sum(z) for z in zip(r["grade34"],r["fatal"])] == r["fig3A"]
        print(name,"graded input crude OR",
              f"{odds(*r['fig3A'],n1,n0):.6f}",
              "serious AE row crude OR",
              f"{odds(*r['same_cutoff_sae'],n1,n0):.6f}")


def pdf(p, first, last=None, layout=True):
    cmd = ["pdftotext","-f",str(first),"-l",str(last or first)]
    if layout: cmd += ["-layout"]
    return subprocess.check_output(cmd+[str(p),"-"],text=True)


def compact(s):
    return re.sub(r"\s+","",s).casefold()


def web_text(p):
    return compact(html.unescape(re.sub(r"<[^>]+>"," ",p.read_text())))


def check_registries(d,root):
    k = d["kn564"]
    p = root / d["sources"]["kn564_register"]["file"]
    r = read(p)
    pr = r["protocolSection"]
    ds = pr["designModule"]
    st = pr["statusModule"]
    assert st["studyFirstPostDateStruct"]["date"] == k["registry_first_posted"]
    assert st["resultsFirstPostDateStruct"]["date"] == k["registry_results_first_posted"]
    assert st["lastUpdatePostDateStruct"]["date"] == k["registry_snapshot"]
    assert st["completionDateStruct"]["date"] == k["study_complete_actual"]
    assert ds["enrollmentInfo"]["count"] == sum(k["randomized"])
    assert k["versions_fda_pt2"]["registration"] in pr["eligibilityModule"]["eligibilityCriteria"]
    mm = r["resultsSection"]["participantFlowModule"]["periods"][0]["milestones"]
    for label,key in (("STARTED","randomized"),("Treated","treated")):
        assert [int(y["numSubjects"]) for y in next(m for m in mm if m["type"]==label)["achievements"]] == k[key]
    e = r["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"][0]
    assert e["type"] == "PRIMARY" and all(s in e["description"] for s in ("first documented local recurrence","distant kidney cancer metastasis","death due to any cause"))
    a = e["analyses"][0]
    assert [float(a[x]) for x in ("paramValue","ciLowerLimit","ciUpperLimit")] == k["dfs_first"]["hr_ci"]
    assert float(a["pValue"]) == k["dfs_first"]["p_one_sided"]
    assert "14 Dec 2020" in e["timeFrame"]
    assert r["documentSection"]["largeDocumentModule"]["largeDocs"][0]["date"] == k["protocol_amendment"]["version_4"]
    tu = d["tuoad"]
    p = root / d["sources"]["tuoad_register"]["file"]
    pv = read(p)["protocolSection"]
    status = pv["statusModule"]
    assert status["startDateStruct"]["date"] == tu["registry_actual_start"]
    assert status["studyFirstPostDateStruct"]["date"] == tu["registry_first_posted"]
    assert pv["designModule"]["designInfo"]["interventionModel"] == "SINGLE_GROUP"
    assert pv["designModule"]["enrollmentInfo"]["count"] == tu["irl_actual_enrollment"]
    assert [a["measure"] for a in pv["outcomesModule"]["primaryOutcomes"]] == [tu["registry_primary"]]
    assert [a["measure"] for a in pv["outcomesModule"]["secondaryOutcomes"]] == tu["registry_secondary"]
    print("Official registry files match dates, eligibility, sample flow, primary analysis and domestic Phase II outcome hierarchy")


def check_sources(d,folder):
    for s in d["sources"].values():
        if not s.get("file"):
            continue
        p=folder/s["file"]
        b=p.read_bytes()
        assert len(b)==s["bytes"] and hashlib.sha256(b).hexdigest()==s["sha256"], p
    check_registries(d,folder)
    a = folder / d["sources"]["kn564_2022"]["file"]
    assert "secondarysystemicmalignancy" in compact(pdf(a,4,layout=False))
    n=compact(pdf(a,8,9,layout=False))
    assert all(i in n for i in ("108(22%)","166(33%)","13(12%)","90(83%)","five(5%)","26(16%)","131(79%)","nine(5%)"))
    a = folder / d["sources"]["kn564_protocol"]["file"]
    for page in (92,153):
        v=compact(pdf(a,page))
        assert "occurrenceofdistantkidneycancermetastasis" in v and "secondarysystemicmalignancy" not in v
    a = folder / d["sources"]["kn564_2024"]["file"]
    v=compact(pdf(a,4))
    assert all(i in v for i in ("96.3%","93.9%","91.2%","86.0%","at24months","at48months"))
    for key,page in (("fda2021",109),("fda2026",169)):
        v=compact(pdf(folder/d["sources"][key]["file"],page))
        year=key[-4:]
        assert compact(d["kn564"]["versions_fda_pt2"][year if year=="2021" else "2026_corrected"]) in v
        assert "complete" in v and "resectionofprimaryandmetastaticlesions" in v
    c=compact(pdf(folder/d["sources"]["cn_consensus"]["file"],3))
    assert "优先推荐pd-l1阳性和肉瘤样分化患" in c
    port=web_text(folder/d["sources"]["cn_2024_feb"]["file"])
    assert port.count("t2b~t4n0m0") >= 2 and "2年的预估os率分别为91.2%和86.0%" in port
    for k in ("cn_annual_1","cn_annual_2"):
        v=web_text(folder/d["sources"][k]["file"])
        assert "2021年基于带来的dfs改善" in v and "hr=0.72" in v and "或不切除转移灶" in v
    print("Hashes and critical text anchors match downloaded protocol/journal/labels/portals")


def check_index(d,folder):
    n=d["novelty"]
    for x in n["public_indexes"]:
        p=folder/x["file"]
        assert hashlib.sha256(p.read_bytes()).hexdigest()==x["sha256"]
        with p.open(encoding="utf-8-sig",newline="") as f:
            rows=list(csv.DictReader(f))
        h=sum(any(t in str(r).casefold() for t in n["identifiers"]) for r in rows)
        assert (len(rows),h)==(x["rows"],x["hits"])
        print("Public index exact identifiers:",p.name,len(rows),h)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    p.add_argument("--index-dir",type=Path)
    args=p.parse_args()
    d=read(HERE/"evidence.json")
    aggregate_diagnostic(d)
    reconstruct_meta(d)
    if args.source_dir: check_sources(d,args.source_dir)
    if args.index_dir: check_index(d,args.index_dir)
