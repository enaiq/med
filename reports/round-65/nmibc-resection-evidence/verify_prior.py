#!/usr/bin/env python3
"""Bounded prior-flags scan of the exact identifiers against public catalogues."""
import argparse, csv, datetime, hashlib, io, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote
from urllib.request import Request, urlopen
ids=['10.1002/uro2.35', '10.3760/cma.j.issn.1000-6702.2017.08.001', '10.13201/j.issn.1001-1420.2022.05.004', '10.13201/j.issn.1001-1420.2023.12.002', '10.19401/j.cnki.1007-3639.2024.06.009', '10.1016/s0022-5347(05)01002-5', '10.1016/j.eururo.2010.03.007', '10.1111/bju.13354', '10.4103/0974-7796.163798', '7224e506d4a24b90a9df0424888ba38a', 'pmc4719498', 'pmc5502757']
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
known={'method_background': 'https://science.caseyhandmer.com/alzheimers/', 'checked_utc': '2026-12-19', 'repository': {'tree_sha': '93dcf50253434d648d98963e2517470a2d53e0cda1229f9122d88f17c896e662', 'truncated': False, 'read_and_excluded': ['reports/round-10/bladder-cohort-reuse/report-zh.md', 'reports/round-15/mp1000-urologic-pivotal-chain/report-zh.md', 'reports/round-22/pout-utuc-chain/report-zh.md', 'reports/round-53/bladder-geo/README.md', 'reports/round-53/bladder-label-addendum/README.md', 'reports/round-53/bladder-srs-rounding/README.md'], 'result': 'These six files were read via the GitHub connector after recursive listing; zero mentions of Divrik, Gontero, Hashine, 二次电切, uro2.35, 2022.05.004, 2023.12.002, or 2017.08.001. The POUT report mentioned the term for non-muscle invasion in another context.'}, 'known_before': {'2010 formal critique and reply (design and limitations), not counted as this audit discovery': 'https://pubmed.ncbi.nlm.nih.gov/20471156/', 'UK guideline evidence review already distinguished the long report and design limits': 'https://www.ncbi.nlm.nih.gov/books/NBK356304/', 'Long extension authors explicitly state 210 randomized; not an independent new trial': 'https://pubmed.ncbi.nlm.nih.gov/31760524/', 'Same author-cohort RFS and prior work already given by authors; re-use itself not a new finding': 'https://doi.org/10.1016/j.eururo.2010.03.007', 'Existing guideline PDF mirrors with the same wording identify dissemination, not independent confirmations': 'https://caivd-org.cn/webfile/file/20220418/20220418134033363336.pdf#page=29'}, 'queries': ['"10.1002/uro2.35" correction erratum PubPeer 69.7 49.6', '"10.13201/j.issn.1001-1420.2022.05.004" 勘误 更正 PubPeer 14.3%', '"10.1111/bju.13354" correction erratum PubPeer "60 (60.0)" "78 (60.0)"', '"10.1016/S0022-5347(05)01002-5" "0.4%" Greenwood correction or PubPeer', '"63.24%" "25.68%" "49.6%" 膀胱 共识 更正误引 Hashine 69.7', '2017 consensus exact DOI with 1/2/5 and 1/3/5 source version'], 'observed': 'Searches surfaced original figures, guideline mirrors and already published general Divrik trial criticism, but did not surface prior documentation of the specific cross-source NHC/UroPrecision timepoint inversion, the Wang table discrepancies or the recalculated Gontero and SE cells. Searches are bounded, including indexing differences for Chinese journals.'}
known["pubpeer_search_urls"]={i:"https://pubpeer.com/search?q="+quote(i,safe="") for i in ids[:9]}
with ThreadPoolExecutor(max_workers=8) as ex:
    result={"date_utc":datetime.datetime.now(datetime.timezone.utc).date().isoformat(),
            "catalogues":dict(ex.map(file,sources)),"manual_index_check":known}
    if args.crossref: result["crossref"]=dict(ex.map(crossref,(i for i in ids if i.startswith("10."))))
print(json.dumps(result,ensure_ascii=False,indent=2))
