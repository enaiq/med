#!/usr/bin/env python3
"""Bounded prior-flags scan of the exact identifiers against public catalogues."""
import argparse, csv, datetime, hashlib, io, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote
from urllib.request import Request, urlopen
ids=['10.3877/cma.j.issn.1672-6448.2022.11.014', '10.3760/cma.j.issn.0376-2491.2019.23.005', '10.21147/j.issn.1000-9604.2019.01.02', '10.1016/j.eururo.2015.02.001', '10.1016/j.eururo.2024.08.029', '10.1016/j.eururo.2025.05.024', '10.1111/bju.14490', '10.1136/bmjopen-2022-063018', '10.1016/s0301-5629(99)00070-8']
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
known={'method_background': 'https://science.caseyhandmer.com/alzheimers/', 'enaiq_med_exact_code_search': {'date_utc': '2026-12-19', 'main_result_counts': {'10.3877/cma.j.issn.1672-6448.2022.11.014': 0, '10.3760/cma.j.issn.0376-2491.2019.23.005': 0, '10.21147/j.issn.1000-9604.2019.01.02': 0, '10.1016/j.eururo.2015.02.001': 0, '10.1016/j.eururo.2024.08.029': 0, 'NCT05005195': 0}, 'direct_topic_exclusions': ['R22 upper-tract urothelial cancer', 'R26 RENOTORCH metastatic renal-cell cancer', 'R56 LDCT lung screen selection']}, 'acknowledged_prior': {'Existing YKST Letter, scope undetermined from public metadata': 'https://pubmed.ncbi.nlm.nih.gov/40461323/', 'Public protocol expressly defines a feasibility study': 'https://pubmed.ncbi.nlm.nih.gov/36127097/', 'American public evidence report on the DISSRM study': 'https://www.ncbi.nlm.nih.gov/books/NBK350338/'}, 'queries': ['"10.3877/cma.j.issn.1672-6448.2022.11.014" PubPeer correction 勘误', '"10.3760/cma.j.issn.0376-2491.2019.23.005" PubPeer correction 勘误', '"10.21147/j.issn.1000-9604.2019.01.02" "active surveillance" correction PubPeer', '"10.1016/j.eururo.2024.08.029" PubPeer 289 290 correction "93"'], 'pubpeer_is_bounded': 'Indexed exact DOI searches provide a bounded check, not an exhaustive novelty guarantee.'}
known['pubpeer_public_urls']={i:'https://pubpeer.com/search?q='+quote(i,safe='') for i in ids[:7]}
with ThreadPoolExecutor(max_workers=8) as ex:
    result={"date_utc":datetime.datetime.now(datetime.timezone.utc).date().isoformat(),
            "catalogues":dict(ex.map(file,sources)),"manual_index_check":known}
    if args.crossref: result["crossref"]=dict(ex.map(crossref,ids))
print(json.dumps(result,ensure_ascii=False,indent=2))
