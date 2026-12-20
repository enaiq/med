#!/usr/bin/env python3
"""Recompute the ESOPEC / NEO-AEGIS publication checks from published aggregate values."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import unicodedata

here = Path(__file__).resolve().parent
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--raw-dir", type=Path, help="Optionally verify cached originals and their text anchors")
a = p.parse_args()
v = json.loads((here / "source-values.json").read_text())

def rounded(n, den, places=1):
    return float((Decimal(100)*n/den).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP))

def den_candidates(n, pct, maxden, places=1):
    return [d for d in range(n,maxden+1) if rounded(n,d,places)==pct]

def num_candidates(den, pct):
    return [n for n in range(den+1) if rounded(n,den)==pct]

def pct_list(nums, dens):
    return [rounded(n,d,2) for n,d in zip(nums,dens)]

e = v["esopec_2025"]
n = v["nci_pdq"]
asc = v["asco_lba1"]
ast = v["astro_lba09"]
neo = v["neo_aegis"]
den_asco = [den_candidates(n,p,d) for n,p,d in zip(asc["local_complete_trg_numerators"],asc["local_complete_trg_percent"],asc["operated"])]
pairs = [[d1,d2] for d1 in den_asco[0] for d2 in den_asco[1] if d1+d2==asc["trg_observed_total"]]
nums_astro = [num_candidates(d,p) for d,p in zip(ast["operated"],ast["local_complete_regression_percent"])]
nums_asco_post_yp = [num_candidates(d,p) for d,p in zip(asc["operated"],asc["asco_post_ypT0_ypN0_percent"])]
assert pairs == [[181,178]]
assert [x[0] for x in nums_astro] == asc["local_complete_trg_numerators"]
assert [x[0] for x in nums_asco_post_yp] == e["ypT0N0_numerators"]
assert n["r0_denominators"] == e["underwent_surgery"]
assert n["underwent_surgery"] == e["underwent_tumor_resection"]
assert [rounded(x,y) for x,y in zip(n["r0_numerators"],n["r0_denominators"])] == n["r0_percent"]
assert den_candidates(193,89,221,0) == [216,217,218]
assert rounded(147,217,0) == 68 and rounded(118,221,0) == 53
assert sum(e["underwent_surgery"])==n["surgery_total"]==374
assert sum(e["underwent_tumor_resection"])==371
assert neo["ci95"][0] < neo["noninferiority_upper_hr"] < neo["ci95"][1]

if a.raw_dir:
    class HTML(HTMLParser):
        def __init__(self):
            super().__init__(convert_charrefs=True)
            self.pieces=[]
        def handle_data(self,d):
            self.pieces.append(d)
    def norm(s):
        s=unicodedata.normalize("NFKC", s).replace("⋅",".").replace("\xad","")
        return re.sub(r"(?<=\w)-\s*\n\s*(?=\w)","",s).replace("\u200b","")
    def collapse(s):
        return re.sub(r"\s+","",norm(s)).casefold()
    def get(filename,page=None):
        f=a.raw_dir/filename
        if f.suffix == ".pdf":
            cmd=["pdftotext"]
            if page: cmd+=["-f",str(page),"-l",str(page)]
            return subprocess.check_output(cmd+["-raw",str(f),"-"],text=True)
        if f.suffix == ".html":
            h=HTML()
            h.feed(f.read_text())
            return " ".join(h.pieces)
        if filename.startswith("pubmed-"):
            j=json.loads(f.read_text())["resultList"]["result"][0]
            return j["doi"]+" "+j["abstractText"]
        return f.read_text()
    s = json.loads((here / "sources.json").read_text())
    for entry in s["frozen_originals"]:
        f=a.raw_dir/entry["file"]
        assert hashlib.sha256(f.read_bytes()).hexdigest()==entry["sha256"], f
        for t in entry["anchors"]:
            x=collapse(get(entry["file"],t.get("pdf_page")))
            for q in t["contains"]:
                assert collapse(q) in x,(entry["file"],t.get("pdf_page"),q)
    ct=json.loads((a.raw_dir/"esopec-ctg.json").read_text())["protocolSection"]
    assert ct["identificationModule"]["nctId"]=="NCT02509286"
    assert ct["designModule"]["enrollmentInfo"]=={"count":438,"type":"ACTUAL"}
    assert ct["outcomesModule"]["primaryOutcomes"][0]["measure"]=="Overall survival"

r={
    "esopec_PDQ_surgery": {
        "NEJM_surgery_total":sum(e["underwent_surgery"]),
        "NCI_sum_labeled_surgery":sum(n["underwent_surgery"]),
        "JCO_NEJM_tumor_resection_total":sum(e["underwent_tumor_resection"]),
        "allocated_minus_surgery":[i-j for i,j in zip(e["randomized"],e["underwent_surgery"])],
        "surgery_minus_resection":[i-j for i,j in zip(e["underwent_surgery"],e["underwent_tumor_resection"])],
        "r0_using_surgery_percent":pct_list(e["r0_numerators"],e["underwent_surgery"]),
        "r0_using_tumor_resection_percent":pct_list(e["r0_numerators"],e["underwent_tumor_resection"]),
        "preop_flot_193_as_pct_randomized":rounded(193,221,2),
        "preop_flot_193_as_pct_started":rounded(193,207,2),
        "denominators_compatible_with_193_and_89pct":den_candidates(193,89,221,0),
        "cross_preop_147_of_217_percent":rounded(147,217,2),
        "flot_postop_118_of_221_percent":rounded(118,221,2)
    },
    "meeting_versions_positive_controls":{
        "ASCO_TRG_available_joint_unique_denominators":pairs,
        "ASCO_percent":pct_list(asc["local_complete_trg_numerators"],pairs[0]),
        "ASTRO_local_TRG_implied_numerators":nums_astro,
        "ASCO_Post_joint_prim_and_nodes_ypT0N0_implied_numerators":nums_asco_post_yp,
        "NEJM_ypT0N0_percent":pct_list(e["ypT0N0_numerators"],e["underwent_tumor_resection"])
    },
    "neo_aegis_noninferiority":{
        "actual_randomized":sum(neo["randomized"]),
        "primary_analyzed":sum(neo["analyzed"]),
        "flot_among_perioperative_percent":rounded(neo["flot"],neo["analyzed"][0],2),
        "upper95_minus_prespecified_margin":round(neo["ci95"][1]-neo["noninferiority_upper_hr"],4),
        "superiority_p":neo["difference_test_log_rank_p"],
        "upper95_meets_prespecified_margin":neo["ci95"][1]<neo["noninferiority_upper_hr"]
    }
}
print(json.dumps(r,ensure_ascii=False,indent=2))
