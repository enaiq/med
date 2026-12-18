#!/usr/bin/env python3
"""Recreate CUPI aggregate checks. Python 3 + xlrd 2.x; optional source directory."""
import sys, re, math, json, hashlib, urllib.request
from pathlib import Path
import xml.etree.ElementTree as ET
import xlrd
from concurrent.futures import ThreadPoolExecutor

root = "https://pmc-oa-opendata.s3.amazonaws.com/"
sources = [
    ("PMC4198751.1", "PMC4198751.1.xml", "f945741b0317d06951db064c93cac1050cd2877ec2dde1596d255e476b10547d"),
    ("PMC5884519.1", "PMC5884519.1.xml", "1496c885b14474d81465dbcf6ff7fdebd51e8acddee7343a2fc29f0f61e42c2e"),
    ("PMC5884519.1", "pone.0194922.s001.xls", "4f99eaac7fd2da1aaf1aa0fa377406e481bf9fce1668aee90eace6cff815a332"),
]
def load(s):
    section, file, digest = s
    if len(sys.argv) > 1:
        b = (Path(sys.argv[1]) / file).read_bytes()
    else:
        with urllib.request.urlopen(root + section + "/" + file, timeout=60) as f:
            b = f.read()
    assert hashlib.sha256(b).hexdigest() == digest, "source version changed: " + file
    return b
def st(e):
    return " ".join("".join(e.itertext()).split())
def rows(a, id):
    tab = a.find(".//table-wrap[@id='" + id + "']")
    return [[st(c) for c in tr] for tr in tab.findall(".//tr")]
def valid(v):
    return bool(str(v).strip())

if __name__ == "__main__":
    x, y, w = list(ThreadPoolExecutor(3).map(load, sources))
    a, paper = ET.fromstring(x), ET.fromstring(y)
    t1 = rows(a, "cjc-33-10-481-t01")
    assert t1[1] == ["Total (cases)", "567", "517"]
    assert t1[10][0:2] == ["HCV", "92 (16.2)"] and t1[11][1] == "0"
    assert t1[38][0] == "Albumin (g/L)" and t1[39][2] == "37" and t1[40][2] == "18-34"
    assert t1[61][2] == "n = 33" and t1[62][2] == "4.2 ± 4.1" and t1[64][2] == "1.0-5.0"
    n = 33
    t3 = rows(a,"cjc-33-10-481-t03")
    assert t3[5][1] == "UK curative treatment subgroup"
    assert t3[7][1:] == ["CUPI","0.52","0.60-0.66"] and t3[8][1:] == ["BCLC","0.51","0.56-0.62"]
    t4 = rows(a, "cjc-33-10-481-t04")
    assert t4[31][0] == "Palliative treatment" and t4[32][0] == "UK cohort (n = 39)"
    groups = [[int(z[1].split()[0]) for z in t4[i:j]] for i,j in [(34,37),(38,42),(43,46)]]
    assert [sum(g) for g in groups] == [339]*3
    assert any("567 patients, 92% with HCV" in st(p) for p in paper.findall("./body//p"))
    s=xlrd.open_workbook(file_contents=w).sheet_by_name("data base")
    header=s.row_values(0)
    # Read only the necessary scoring and outcome columns; no individual rows are output.
    col=lambda name: s.col_values(header.index(name),1)
    names=["Okuda","BCLC2","JISAFTTNMCHILD","CLIP","CUPIcat","GETCHcat","TNM"]
    codes=[col(name) for name in names]; event=col("Status")
    assert len(event) == 247 and set(event) == {0.0,1.0}
    assert set(col("DEATH")) == {"",0.0,1.0}
    def count(idx):
        return [len(idx),sum(int(event[i]) for i in idx)]
    counts={name:count([i for i,v in enumerate(vs) if valid(v)]) for name,vs in zip(names,codes)}
    both=count([i for i in range(len(event)) if all(valid(vs[i]) for vs in codes)])
    assert both == [169,61] and counts["CUPIcat"] == [189,66]
    t5 = rows(paper,"pone.0194922.t005")
    neg_ll={r[0]:-float(r[2].replace("−","-")) for r in t5 if len(r)==3 and r[0]!="Variable"}
    bound=both[1]*math.log(both[0]); exceed=[k for k,v in neg_ll.items() if v>bound]
    assert len(neg_ll)==7 and len(exceed)==6 and "CUPI" not in exceed
    print(json.dumps(dict(
        sd_max_range=(5-1)/2*math.sqrt(n/(n-1)), sd_max_rounded_range=(5.05-.95)/2*math.sqrt(n/(n-1)),
        sd_max_with_mean=math.sqrt((5-4.2)*(4.2-1)*n/(n-1)),
        sd_max_rounded_with_mean=math.sqrt((5.05-4.15)*(4.15-.95)*n/(n-1)),
        uk_hcv_percent=92/567*100, uk_palliative_counts=groups,
        hk_albumin=dict(median=37,minimum=18,maximum=34), uk_curative_cindex=t3[7:9],
        available_N_and_deaths=counts, common_N_and_deaths=both, common_negloglik_upper_bound=bound,
        cupi_available_negloglik_upper_bound=66*math.log(189), published_negloglik=neg_ll,
        exceeding_common_upper_bound=exceed),indent=2))
