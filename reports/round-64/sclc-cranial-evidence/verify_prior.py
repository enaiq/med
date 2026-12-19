#!/usr/bin/env python3
"""Bounded prior-flags scan of the exact identifiers against public catalogues."""
import argparse, csv, datetime, hashlib, io, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote
from urllib.request import Request, urlopen
ids=['10.1186/s13014-024-02557-9', '10.3760/cma.j.cn113030-20240321-00110', '10.3389/fonc.2023.1118371', '10.21037/cco-23-12', '10.1056/nejm199908123410703', '10.1056/nejmoa071780', '10.1016/s1470-2045(17)30230-9', '10.1002/cncr.32586', '10.1002/cncr.26119', '10.2147/cmar.s347449', '10.3760/cma.j.cn112137-20260511-01255', 'nct01731548', 'nct00016211', 'umin000001755', '1671-5144(2012)02-0065-05']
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
known={'independent_workflow': 'https://science.caseyhandmer.com/alzheimers/', 'snapshot_scope': 'Exact DOI or trial/bibliographic identifier text. Results are catalogue hits, not findings about unseen literature.', 'repository': {'sha': 'cf133a1c35a76a3376450063724f8a86396f837af03308fc4a18b5884b3396e3', 'tree_truncated': False, 'known_related_reports': ['R27 ASTRUM', 'R43 PORT-C', 'R45 ALK CNS', 'R49 SCLC proteomic classification'], 'method': 'Read the nearby published report text, in addition to the recursive tree; specific historical PCI papers and NCT00016211 absent under subject/registry searches. Related thoracic trials/immune therapy are distinct.'}, 'preexisting_discussion': {'Historical trial differences in required MRI and survival are discussed in Takahashi 2017': 'https://pubmed.ncbi.nlm.nih.gov/28343976/', 'Pezzi 2020 MRI-era retrospective analysis (known clinical background)': 'https://doi.org/10.1001/jamanetworkopen.2020.1929', 'Original 2012/2020 articles share the same thoracic trial; this is disclosed, not a new discovery': 'https://clinicaltrials.gov/study/NCT01731548', 'The original 2023 selected 19 of 63 is already published (the discrepancy here is later transmission)': 'https://doi.org/10.3389/fonc.2023.1118371'}, 'exact_public_search_utc': '2026-12-19', 'queries': ['"s13014-024-02557-9" ("correction" OR "erratum" OR "PubPeer" OR "academicaudit") Chen KPS', '"10.3760/cma.j.cn113030-20240321-00110" 勘误 OR 更正 OR PubPeer KPS "0.93"', '"小细胞肺癌处理共识" "0.73" "0.91" 勘误 OR 更正 吴一龙 2012', '"10.21037/cco-23-12" correction OR erratum OR PubPeer OR "6.7" "1-year OS"', 'Chen Hu 620 KPS 1.2 0.86 and 133/140 KPS confidence intervals title/DOI exact with Sci integrity indexes', 'Aupérin/Slotman DOI and 2012 consensus title exact publication searches'], 'observed_prior': 'Original articles, the publisher PDF displaying the CCO wording, and historical MRI trial interpretation surfaced; the checked search results did not surface independent prior reporting of the named table/citation discrepancies. Indexed pages can miss discussions, multilingual variants or records without DOI.'}
known["pubpeer_search_urls"]={i:"https://pubpeer.com/search?q="+quote(i,safe="") for i in ids[:11]}
with ThreadPoolExecutor(max_workers=8) as ex:
    result={"date_utc":datetime.datetime.now(datetime.timezone.utc).date().isoformat(),
            "catalogues":dict(ex.map(file,sources)),"manual_index_check":known}
    if args.crossref: result["crossref"]=dict(ex.map(crossref,(i for i in ids if i.startswith("10."))))
print(json.dumps(result,ensure_ascii=False,indent=2))
