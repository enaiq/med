#!/usr/bin/env python3
"""Recheck Guo (2024) vs Sutton (2016) from publisher PDF and NIH JATS."""
import argparse
import hashlib
import json
import re
import subprocess
import tempfile
from fractions import Fraction
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree as ET

URLS = {
    "guo": "http://www.diagnoschina.com/upload_file//240910/1725929951727.pdf",
    "sutton": "https://pmc-oa-opendata.s3.amazonaws.com/PMC5532744.1/PMC5532744.1.xml",
}
DOIS = {"guo": "10.3969/j.issn.1672-5131.2024.06.032", "sutton": "10.1002/jmri.25119"}

def normalized(s):
    return " ".join(s.split())

def compact(s):
    return re.sub(r"\s+", "", s)

def node_text(node):
    return normalized("".join(node.itertext()))

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def pct(c, n):
    return Fraction(100*c, n)

def half_up_tenth(x):
    return int(x*10 + Fraction(1, 2))

def parse_number_tenth(s):
    return int(Fraction(s)*10)

def exact_counts(n, tenths):
    return [c for c in range(n+1) if half_up_tenth(pct(c, n)) == tenths]

def integer_check(n, reported):
    tenths = parse_number_tenth(reported)
    c = (n*tenths)//1000
    return {
        "nominal_n": n,
        "printed_pct": reported,
        "matching_integer_counts": exact_counts(n, tenths),
        "adjacent_counts": [c, c+1],
        "adjacent_pct": [round(float(pct(i,n)), 8) for i in (c,c+1)],
    }

def conditional_weighted_check(ns, vals, printed):
    m = sum(n*Fraction(v) for n,v in zip(ns,vals))/sum(ns)
    p = Fraction(printed)
    radius = Fraction(1,20)
    return {
        "class_denominators_from_sutton_table1": ns,
        "class_rates_as_recall": list(vals),
        "class_integer_hits": [exact_counts(n,parse_number_tenth(v)) for n,v in zip(ns,vals)],
        "implied_pooled_pct": round(float(m),8),
        "implied_pooled_rounding_bounds_pct": [round(float(m-radius),8),round(float(m+radius),8)],
        "overlaps_printed_overall_rounding_bounds": abs(p-m) < 2*radius,
    }

def audit(guo,sutton):
    doc = subprocess.check_output(["pdftotext","-raw",str(guo),"-"],text=True)
    pages = doc.split("\f")
    guo_all = compact(doc)
    assert len([x for x in pages if x.strip()]) == 4 and DOIS["guo"] in doc
    assert "178patientswithbreastcancerdiagnosedinourhospitalfromOctober2021toOctober2023" in guo_all
    assert "在2021年10月至2023年10月间" in guo_all
    assert "正确分类的样本的比例" in guo_all
    assert "178名IDC患者" in guo_all and "平均年龄50.8岁(范围：28-76岁)" in guo_all
    assert re.search(r"95例\(53\.4%\).*?\(19\.6%\).*?48例\(27\.0%\)",guo_all)
    g_cohort = re.search(r"多中心性病变：[^。]+",guo_all).group()
    g_multi = re.findall(r"(\d+)例\((\d+\.\d)%\)",g_cohort)
    g_scanner = re.search(r"肿瘤在1\.5T\(n5(\d+)，(\d+\.\d)%\)或3\.0T\(n5(\d+)，(\d+\.\d)%\)",guo_all)
    assert g_scanner
    g_lines = compact(pages[2].split("2.2 MR图像诊断分析",1)[1].split("图2 左图",1)[0])
    g_vec = re.findall(r"总体准确率为(\d+\.\d)%。模型对各亚型的准确率分别为(\d+\.\d)%\([^)]+\)[、，,](\d+\.\d)%\([^)]+\)和(\d+\.\d)%\(TN\)",g_lines)
    g_features = re.findall(r"使用(9|16|19)[个种](?:图像)?特征(?:而不是9个特征)?获得",g_lines)
    assert "2D多层螺旋CT" in guo_all
    assert "翻转角度为108" in guo_all
    g_refs = pages[3].split("参考文献",1)[1]
    g_refnums = [int(x) for x in re.findall(r"^\[(\d+)\]",g_refs,re.M)]
    assert g_refnums == list(range(1,21))
    assert re.search(r"^\[10\].*?Retracted:MRI diagnosis",g_refs,re.M)
    assert "Sutton" not in g_refs and DOIS["sutton"] not in g_refs

    x = ET.parse(sutton)
    sections = {e.findtext("title"):e for e in x.findall(".//body//sec") if e.findtext("title")}
    all_s = normalized(" ".join(node_text(e) for e in x.findall(".//body//p")))
    assert DOIS["sutton"] in [a.text for a in x.findall(".//article-id")]
    assert "Between 2006–2011" in node_text(sections["Patient Cohort"])
    assert "fraction of samples that were correctly classified" in all_s
    assert "mean age of 50.8 years (range: 28–76 years)" in all_s
    assert "flip angle, 10°" in node_text(sections["MR Image Acquisition"])
    s_p = [node_text(p) for p in sections["Results"].findall("p")]
    s_res = " ".join(s_p)
    s_vec = re.findall(r"overall accuracy of (\d+\.\d)%\. The model's accuracy for each subtype was (\d+\.\d)%\s*\([^)]+\), (\d+\.\d)%\s*\([^)]+\), and (\d+\.\d)%\s*\(TN\)",s_res)
    s_features = re.findall(r"best accuracy on LOOCV was obtained using (nine|16|19) (?:image )?features",s_res)
    s_features = [9 if a == "nine" else int(a) for a in s_features]
    assert len(g_vec) == len(s_vec) == 4 and g_vec == s_vec
    assert [int(f) for f in g_features] == s_features == [9,16,9,19]
    tables = x.findall(".//table-wrap")
    table1, table2 = [w.find(".//table") for w in tables[:2]]
    rcells = lambda row:[node_text(c) for c in row]
    full_ns = [int(re.search(r"N\s*=\s*(\d+)",c)[1]) for c in rcells(table1.findall(".//thead/tr")[1])]
    subset_line = next(rcells(row) for row in table1.findall(".//tbody/tr") if rcells(row)[0] == "1.5-T")
    subset_ns = [int(c.split()[0]) for c in subset_line[1:]]
    base = s_p[0]
    s_multi = re.findall(r"(\d+)/\d+;? \((\d+\.\d)%\)",base)
    assert g_multi == s_multi == [("17","17.9"),("23","65.7"),("4","8.3")]
    s_scan = re.search(r"either a 1\.5T \(n = (\d+), (\d+\.\d)%\) or 3\.0T \(n = (\d+), (\d+\.\d)%\)",base)
    assert g_scanner.groups() == s_scan.groups() == ("127","71.3","51","28.7")
    assert full_ns == [95, 35, 48] and subset_ns == [47,32,48]
    assert exact_counts(sum(full_ns),196) == []
    assert (sum(full_ns)-95-48) == 35 and exact_counts(35,657) == [23]
    g_n2_by_multicentric = [n for n in range(23,179) if 23 in exact_counts(n,657)]
    assert g_n2_by_multicentric == [35]
    rows = [rcells(row) for row in table2.findall(".//tbody/tr")[:9]]
    p_vals = [Fraction(r[2].removeprefix("<").strip()) for r in rows]
    disagreement = [{"rank":int(r[0]),"name":r[1],"p":r[2]} for r,p in zip(rows,p_vals) if p >= Fraction(1,20)]
    assert disagreement == [{"rank":8,"name":"Skewness in precontrast","p":"0.0653"}]
    assert "For all nine features there was a statistically significant difference" in s_res
    assert "对于所有9个特征，经Bonferroni校正后，Kruskal-Wallis检验的IDC亚型之间差异有统计学意义" in guo_all

    order = ["joint_all","joint_1_5T","imaging_all","imaging_1_5T"]
    matched = []
    for j, (condition,values,k) in enumerate(zip(order,g_vec,s_features)):
        cn = full_ns if j%2 == 0 else subset_ns
        matched.append({"condition":condition,"chosen_k":k,"published_values_pct":list(values),
                        "one_pass_classification":integer_check(sum(cn),values[0]),
                        "sutton_conditional_class_weighted":conditional_weighted_check(cn,values[1:],values[0])})
    return {
        "sources": {name:{"url":URLS[name],"doi":DOIS[name],"sha256":sha(path)} for name,path in (("guo",guo),("sutton",sutton))},
        "described_origin_guo":{"design":"hospital retrospective","interval":"2021-10 through 2023-10","n":178},
        "described_origin_sutton":{"design":"retrospective","interval":"2006–2011","n":178},
        "shared_cohort_summary":{"age_mean":50.8,"age_min_max":[28,76],"group_pcts":[53.4,19.6,27.0],"sutton_table1_group_counts":full_ns,"sutton_table1_1_5T_group_counts":subset_ns,"guo_group2_inferred_by_remainder":35,"guo_group2_inferred_by_multicentric_share":g_n2_by_multicentric,"exact_rounding_matches_for_printed_19_6_pct_at_n_178":exact_counts(sum(full_ns),196),"rounded_pct_for_35_of_178":half_up_tenth(pct(35,178))/10,"multicentric_counts":[17,23,4],"multicentric_pcts":[17.9,65.7,8.3],"scanner_counts":[127,51],"scanner_pcts":[71.3,28.7]},
        "printed_metrics":matched,
        "number_of_matched_printed_values":len(g_vec)*4,
        "number_of_matched_selected_k":len(g_features),
        "nine_selected_features_text_vs_sutton_table2":{"both_texts_claim_significance":9,"sutton_table2_p_below_0_05":sum(p < Fraction(1,20) for p in p_vals),"counterexamples":disagreement},
        "guo_reference_check":{"bibliography_entries":len(g_refnums),"sutton_doi_or_surname_printed":False,"entry_10_is_retraction_notice":True},
        "published_figure_locations":{"guo_Fig1_ABC":"PDF p.2 / print p.101","sutton_Fig1_ABC":"eScholarship PDF p.12 / manuscript p.11","sutton_figures_url":"https://escholarship.org/content/qt7870681j/qt7870681j.pdf#page=12","guo_Fig2_Fig3":"PDF p.3 / print p.102","sutton_Fig2_through_Fig5":"eScholarship PDF pp.13–16"},
    }

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--guo",type=Path,help="Local publisher PDF")
    ap.add_argument("--sutton",type=Path,help="Local NIH article XML")
    args=ap.parse_args()
    with tempfile.TemporaryDirectory(prefix="med-r69-") as td:
        files={}
        for k in URLS:
            local=getattr(args,k)
            if local is None:
                local=Path(td)/k
                with urlopen(URLS[k],timeout=180) as f:
                    local.write_bytes(f.read())
            files[k]=local
        print(json.dumps(audit(**files),ensure_ascii=False,indent=2))

if __name__ == "__main__":
    main()

