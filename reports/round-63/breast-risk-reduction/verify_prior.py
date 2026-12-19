#!/usr/bin/env python3
"""Bounded prior-flags scan of the exact identifiers against public catalogues."""
import argparse, csv, datetime, hashlib, io, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote
from urllib.request import Request, urlopen
ids=["10.19401/j.cnki.1007-3639.2019.08.009","10.19401/j.cnki.1007-3639.2021.10.013","10.19401/j.cnki.1007-3639.2023.12.004","10.19401/j.cnki.1007-3639.2025.12.009","10.19732/j.cnki.2096-6210.2026.01.015","10.19450/j.cnki.jcrh.2022.04.003","10.1056/nejmoa1103507","10.1007/s10654-019-00585-4","10.3877/cma.j.issn.1674-0807.2026.02.001","10.1200/jco.18.01779","10.1200/jco.22.02900","10.1089/jwh.2016.6040","10.1016/s0140-6736(19)32955-1"]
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
known={
"method_background":"https://science.caseyhandmer.com/alzheimers/",
"repo_tree_inspection":{"sha":"b61fb60fe170d0cfa27f4c62b28ee21aaee778218785b540b78ab43437148ed5","truncated":False,"nearby_distinct_topics":["round-22/breast-screening-comparison","round-47/breast-cdk46-table-timepoint-eligibility","round-50/her2-adjuvant-endpoints","round-53/breast-axillary-deescalation","round-56/breast-nac-benchmark","round-61/metabric-yau-endpoints","round-62/breast-pcd-endpoint-validation"],"scope":"Eight actual Markdown files were read from the subsequent complete tree 1dda421d1f20914f5de7c1ad2f6bb272a199beb9e866e2f78585bcebf9c9e472. Round 47 cites the same 2026 CACA DOI once for adjuvant CDK4/6 treatment; it covers a different guideline section. Across the eight reports none of the four specific strings MAP.3, 1103507, s10654-019-00585-4, or TAM-01 occurs. This is a bounded article/claim dedup and not total literature proof."},
"acknowledged_prior":{
"IBIS-II 2020 ER-positive DCIS abstract CI notice / article links":"https://pubmed.ncbi.nlm.nih.gov/31839281/",
"Independent public record of IBIS-II 2020 abstract":"https://academicaudit.site/audits/clin-pmc6961114/",
"MAP.3 study caveats in 2012 commentary":"https://pmc.ncbi.nlm.nih.gov/articles/PMC3354700/",
"Taiwan cohort correspondence on design, outside claim of originality":"https://pubmed.ncbi.nlm.nih.gov/29741979/",
"Author response":"https://pubmed.ncbi.nlm.nih.gov/29847742/"},
"queries":[
"DOIs for the 2019–2026 CACA editions plus MAP.3 65% ER+ PubPeer correction 勘误",
"10.19450/j.cnki.jcrh.2022.04.003 plus CKB 大豆 3.0 PubPeer 勘误",
"10.3877/cma.j.issn.1674-0807.2026.02.001 plus TAM-01 therapy correction PubPeer",
"10.1007/s10654-019-00585-4 site:academicaudit.site OR site:pubpeer.com",
"10.1016/S0140-6736(19)32955-1 0.78 CI correction and prior commentary"
],
"pubpeer_is_bounded":"Index-based title/DOI checks are not exhaustive. Known findings are explicitly separated. Public comments found for the aspirin trial and IBIS-II belong to the earlier record."
}
known['pubpeer_public_urls']={i:'https://pubpeer.com/search?q='+quote(i,safe='') for i in ids[:7]}
with ThreadPoolExecutor(max_workers=8) as ex:
    result={"date_utc":datetime.datetime.now(datetime.timezone.utc).date().isoformat(),
            "catalogues":dict(ex.map(file,sources)),"manual_index_check":known}
    if args.crossref: result["crossref"]=dict(ex.map(crossref,ids))
print(json.dumps(result,ensure_ascii=False,indent=2))
