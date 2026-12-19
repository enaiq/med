#!/usr/bin/env python3
"""Bounded prior-flags scan of the exact identifiers against public catalogues."""
import argparse, csv, datetime, hashlib, io, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote
from urllib.request import Request, urlopen
ids=['10.19401/j.cnki.1007-3639.2021.05.010', '10.3760/cma.j.cn112152-20211226-00975', '10.3760/cma.j.cn112330-20260910-00358', '10.3760/cma.j.cn112330-20250610-00244', '10.3760/cma.j.issn.0376-2491.2019.42.004', '10.1177/15579883231161292', '10.1016/s0140-6736(14)60525-0', '10.7326/0003-4819-158-3-201302050-00003', '10.1136/bmj.k3519', '10.1016/j.eururo.2019.08.019']
sources=[
("blacklight_rng","blacklight.csv","https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv"),
("observatory_copy","msosupp.csv","https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv"),
("observatory_rng","msorng.csv","https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv")]
ap=argparse.ArgumentParser(); ap.add_argument("--cache-dir",type=Path);ap.add_argument("--crossref",action="store_true");args=ap.parse_args()
def get(u):
    with urlopen(Request(u,headers={"User-Agent":"Mozilla/5.0 clinical publication audit/1.0"}),timeout=12) as e: return e.read()
def file(e):
    k, name, url=e
    try:
        b=(args.cache_dir/name).read_bytes() if args.cache_dir else get(url)
        raw=b.decode("utf-8-sig")
        z={"url":url,"sha256":hashlib.sha256(b).hexdigest(),"snapshot_utc":"2026-12-19" if args.cache_dir else None,"data_rows":sum(1 for _ in csv.DictReader(io.StringIO(raw))),"exact_doi_text_occurrences":{i:raw.lower().count(i) for i in ids}}
        if "crossref" in url: z["scope"]="metadata only"
        return k,z
    except Exception as e:
        return k,{"url":url,"status":"unavailable","error":str(e)}
def crossref(i):
    u="https://api.crossref.org/works/"+quote(i,safe="")
    try:
        m=json.loads(get(u))["message"]
        return i,{"url":u,"title":m.get("title"),"relation":m.get("relation"),"updated_by":m.get("updated-by"),"update_to":m.get("update-to")}
    except Exception as e:
        return i,{"url":u,"status":"unavailable","error":str(e)}
known={'method_background': 'https://science.caseyhandmer.com/alzheimers/', 'acknowledged_prior': {'Göteborg is nested in ERSPC and the prior publication gives about 60%': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4089887/', 'USPSTF documents Swedish overlap as prior, not a new finding': 'https://www.uspreventiveservicestaskforce.org/uspstf/document/final-evidence-summary43/prostate-cancer-screening-2012', 'ERSPC investigators previously define NNI versus actually attending screening': 'https://www.erspc.org/news/study-results/'}, 'queries': ['"10.19401/j.cnki.1007-3639.2021.05.010" "0.34" "0.43" 勘误', '"前列腺癌筛查中国专家共识" "0.34" "13" "无统计学意义" 2021 勘误', '"10.3760/cma.j.cn112330-20250610-00244" 年龄 70 摘要 logistic 勘误', '"10.1177/15579883231161292" corrigendum figure 795 759 Taizhou', '"10.3760/cma.j.cn112330-20260910-00358" 59% 隔年低PSA', '"10.3760/cma.j.cn112152-20211226-00975" 1.3 1000 erratum', '"10.3760/cma.j.cn112330-20260910-00358" "77%" "40%" IMPACT'], 'pubpeer_is_bounded': 'Search endpoints are recorded for independent review; indexed exact match and no apparent specific earlier disclosure are weaker than an exhaustive query.', 'enaiq_med_exact_code_search': {'date_utc': '2026-12-19', 'main_result_counts': {'10.19401/j.cnki.1007-3639.2021.05.010': 0, '10.3760/cma.j.cn112152-20211226-00975': 0, '10.3760/cma.j.cn112330-20260910-00358': 0, '10.3760/cma.j.cn112330-20250610-00244': 0, '10.3760/cma.j.issn.0376-2491.2019.42.004': 0, '10.1177/15579883231161292': 0, '10.1016/s0140-6736(14)60525-0': 0}}}
known['pubpeer_public_urls']={i:'https://pubpeer.com/search?q='+quote(i,safe='') for i in ids[:7]}
with ThreadPoolExecutor(max_workers=8) as ex:
    result={"date_utc":datetime.datetime.now(datetime.timezone.utc).date().isoformat(),
            "catalogues":dict(ex.map(file,sources)),"manual_index_check":known}
    if args.crossref: result["crossref"]=dict(ex.map(crossref,ids))
print(json.dumps(result,ensure_ascii=False,indent=2))
