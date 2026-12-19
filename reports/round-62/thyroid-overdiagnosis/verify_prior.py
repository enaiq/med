#!/usr/bin/env python3
"""Bounded prior-flags scan of the exact identifiers against public catalogues."""
import argparse, csv, datetime, hashlib, io, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote
from urllib.request import Request, urlopen
ids=['10.3760/cma.j.cn112338-20250430-00293', '10.1016/s2213-8587(21)00083-8', '10.1016/s2213-8587(22)00035-3', '10.3760/cma.j.cn111325-20230725-00032', '10.1016/j.jncc.2024.01.006', '10.21037/pcm-21-25', '10.3760/cma.j.cn112152-20240416-00152', '10.1089/thy.2024.0583', '10.3390/curroncol31090418', '10.3760/cma.j.cn112338-20250430-00296']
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
known={'method_background': 'https://science.caseyhandmer.com/alzheimers/', 'repo_main_tree': {'commit_tree_seen': 'd1569a96109a09026eaa88431abf21232f26f9958352716123061ada2609038d', 'complete_tree_paths_checked': ['reports/round-07/cancer-burden-provenance', 'reports/round-12/national-cancer-estimates', 'reports/round-16/thyroid-active-surveillance', 'reports/round-17/thyroid-cohort-provenance', 'reports/round-19/thyroid-spatial', 'reports/round-24/national-cancer-register-2022', 'reports/round-30/ctirads-diagnostic-validation', 'reports/round-32/direction-thyroid-chain', 'reports/round-35/thyroid-ultrasound-reference-audit', 'reports/round-54/thyroid-nodule-predictive-values-audit', 'reports/round-55/mtc-srfs-tnxb-audit', 'reports/round-57/', 'reports/round-58/', 'reports/round-59/', 'reports/round-60/', 'reports/round-61/'], 'scope': 'The same core data were published and prior reports discuss other endpoints and papers; this audit covers distinct article-specific fields.'}, 'acknowledged_prior': {'Source urban/rural results were originally published in the 2021 Lancet article': 'https://pubmed.ncbi.nlm.nih.gov/33891886/', 'Official IARC note emphasizes geographic variation': 'https://www.iarc.who.int/news-events/mapping-overdiagnosis-of-thyroid-cancer-in-regions-of-china/', 'Earlier Chinese-language correctly disaggregated transfer': 'https://www.medtrib.cn/post/detail/1faa91c3-c46b-4171-bc8d-280ea46f069a'}, 'queries': ['"2025-2034年中国人群甲状腺癌经济负担预测" PubPeer correction 更正', '"10.3760/cma.j.cn112338-20250430-00293" thyroid cancer correction erratum', '"10.3760/cma.j.cn112338-20250430-00293" "Evolving epidemiological patterns" Pizzato', '"77.3%" "83.1%" 甲状腺 全国 过度诊断', '"10.3760/cma.j.cn112338-20250430-00293" "46万" "00035-3"'], 'pubpeer_is_bounded': 'Search exact paper-specific issues, not the already known Li regional disparity; indexed exact DOI coverage does not certify novelty.'}
known['pubpeer_public_urls']={i:'https://pubpeer.com/search?q='+quote(i,safe='') for i in ids[:7]}
with ThreadPoolExecutor(max_workers=8) as ex:
    result={"date_utc":datetime.datetime.now(datetime.timezone.utc).date().isoformat(),
            "catalogues":dict(ex.map(file,sources)),"manual_index_check":known}
    if args.crossref: result["crossref"]=dict(ex.map(crossref,ids))
print(json.dumps(result,ensure_ascii=False,indent=2))
