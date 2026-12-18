#!/usr/bin/env python3
"""ICWIP: recheck the numeric fields in evidence.json; --sources also verifies originals."""
import argparse
import concurrent.futures
import hashlib
import io
import json
import math
from pathlib import Path
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
import zipfile


def bounds(m):
    t=m["source_fields"]["treatment"]
    n=t["n_safety_and_fas"]; c=t["discussion_completed_three_years"]
    assert n==66 and c==58 and t["pps"]==c
    # Under 58 completers at a threshold, the lowest possible durations
    # are 0 for everyone else and precisely the threshold for completers.
    def minimum_quantile(threshold, probability):
        data=[0]*(n-c)+[threshold]*c
        # Two common sample quantiles: empirical inverse and linear (type 7).
        h=(n-1)*probability; a=math.floor(h); f=h-a
        return [data[math.ceil(n*probability)-1],data[a]*(1-f)+data[math.ceil(h)]*f]
    nominal=t["visit_count_protocol_v2"]*t["weeks_per_visit"]*7/t["days_per_month_sap"]
    for v in [t["planned_months_protocol_v2"],nominal]:
        for q,k in [(0.25,"months_q1"),(0.5,"months_median")]:
            vmin=minimum_quantile(v,q)
            assert min(vmin)>t[k]+0.05  # 1-decimal rounding range
    a=m["source_fields"]["age"]
    ds=a["fig3a_DFS"]; os=a["fig3b_OS"]
    ages={}
    for arm in ["icotinib","placebo"]:
        ages[arm]={}
        for key,source in [("DFS",ds),("OS",os)]:
            ages[arm][key]={"under65":source[arm][0][1],"at_least65":source[arm][1][1],
                            "sum":sum(x[1] for x in source[arm])}
    assert ds["icotinib"][0][1]>n/2 and a["age_median_table1"]["icotinib"]>=65
    sub=m["source_fields"]["subgroup_DFS"]
    assert all(0<lo<hr<hi<1 for hr,lo,hi in sub["fig3a_HR_CI"])
    return {"reported_completion_percent":round(100*c/n,1),
            "other_than_reported_completers":n-c,"earliest_possible_completer_rank":n-c+1,
            "q1_linear_interpolation_1_based_rank":1+(n-1)*0.25,
            "median_1_based_rank_pair":[n//2,n//2+1],
            "conditional_q1_min_months_if_58_finish_36":minimum_quantile(36,.25),
            "nominal_12x12_weeks_months":round(nominal,3),
            "conditional_q1_min_nominal_months":round(minimum_quantile(nominal,.25)[0],3),
            "upper_bound_actual_36mo_completers_using_median":n//2,
            "age_by_group":ages,"four_subgroup_HRs_and_upper_CIs_below_1":True}


def source_checks(m, directory=None):
    def fetch(pair):
        key,v=pair
        if directory is not None:
            b=(directory/v["url"].rsplit("/",1)[-1]).read_bytes()
        else:
            for attempt in range(4):
                try:
                    with urllib.request.urlopen(v["url"],timeout=40) as r: b=r.read()
                    break
                except (urllib.error.URLError,TimeoutError):
                    if attempt==3: raise
                    time.sleep(1+attempt)
        assert len(b)==v["bytes"] and hashlib.sha256(b).hexdigest()==v["sha256"],key
        return key,b
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        files=dict(pool.map(fetch,m["primary_artifacts"].items()))
    root=ET.fromstring(files["article_xml"])
    def txt(elem): return " ".join("".join(elem.itertext()).split())
    def par(i): return txt(root.find('.//*[@id="Par%d"]'%i))
    assert "87.9% [58/66]" in par(36) and "completed 3 years" in par(36)
    assert "32.9 months (IQR 20.6–33.1)" in par(8)
    assert "benefit in the placebo group" in par(9) and "T3" in par(9)
    assert all(w in par(47) for w in ["PPS", "discontinued", "endpoint events"])
    assert "Median age (IQR), years66 (57–72)67 (57–72)" in par(7)
    def wtext(blob):
        w="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
        with zipfile.ZipFile(io.BytesIO(blob)) as z: r=ET.fromstring(z.read("word/document.xml"))
        return ["".join(y.text or "" for y in x.iter(w+"t")) for x in r.iter(w+"p")]
    prot=wtext(files["protocol"]); sap=wtext(files["sap"])
    assert any("continuously for 36 months" in x for x in prot)
    assert any("each visit is 12 weeks" in x for x in prot)
    assert any("(Treatment End Date - Treatment Start Date + 1) / 30.4375" in x for x in sap)
    # Figure entries are human transcriptions, verified by reading the linked figure.
    # Checksums identify the exact two originals for independent visual review.
    return sorted(files)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true",help="download and check published artifacts, checking XML and DOCX fields")
    p.add_argument("--evidence",type=Path,default=Path(__file__).with_name("evidence.json"))
    p.add_argument("--directory",type=Path,help="read source downloads from this directory instead of the network")
    opts=p.parse_args(); m=json.loads(opts.evidence.read_text())
    print(json.dumps(bounds(m),ensure_ascii=False,indent=2))
    if opts.sources or opts.directory: print("Originals verified:",", ".join(source_checks(m,opts.directory)))


if __name__=="__main__": main()
