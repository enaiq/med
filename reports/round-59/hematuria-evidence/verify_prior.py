#!/usr/bin/env python3
"""Bounded prior-flags scan of the exact identifiers against public catalogues."""
import argparse, csv, datetime, hashlib, io, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote
from urllib.request import Request, urlopen
ids=[
"10.19401/j.cnki.1007-3639.2024.06.009",
"10.1259/bjr/43400531",
"10.1111/bju.14459",
"10.1016/j.juro.2018.04.065",
"10.1097/ju.0000000000004490",
"10.3760/cma.j.cn112330-20250821-00352",
"10.1002/cncr.22224"]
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
 "aua_discussion_21_same_public_document":"https://www.auanet.org/documents/Guidelines/PDF/2025%20Guidelines/MH%20Unabridged%20FINAL.pdf#page=25",
 "scope_of_prior_publication":"The underlying cohort and the raw group labels were published by source authors; newly audited objects are the transcription crossings, integer denominator mismatch and test comparators.",
 "search_terms":[
  '"10.1111/bju.14459" PubPeer correction "52.3"',
  '"10.1111/bju.14459" "57.7" corrigendum high risk DETECT',
  'AUA microhematuria "30.3%" "57.7%" DETECT 2020 2021 2024 published correction',
  '"10.19401/j.cnki.1007-3639.2024.06.009" 勘误 bladder ultrasound',
  'PubPeer "10.1259/bjr/43400531" China Oncology bladder guideline',
  '"10.3760/cma.j.cn112330-20250821-00352" 勘误'],
 "public_index_observation":"Exact DOI and discrepancy keyword searches yielded original publications and reproductions; none seen that identified the specific combinations described. Coverage is limited to visible indexed results; direct PubPeer coverage was not treated as exhaustive.",
 "public_pubpeer_search_endpoints":{i:"https://pubpeer.com/search?q="+quote(i,safe="") for i in ids[:4]},
 "enaiq_med_exact_code_search":{"date_utc":"2026-12-19","main_result_counts":{"10.1111/bju.14459":0,"10.1016/j.juro.2018.04.065":0,"10.19401/j.cnki.1007-3639.2024.06.009":0,"10.3760/cma.j.cn112330-20250821-00352":0,"10.1259/bjr/43400531":0,"NCT02676180":0}}
}
with ThreadPoolExecutor(max_workers=8) as ex:
    result={"date_utc":datetime.datetime.now(datetime.timezone.utc).date().isoformat(),
            "catalogues":dict(ex.map(file,sources)),"manual_index_check":known}
    if args.crossref: result["crossref"]=dict(ex.map(crossref,ids))
print(json.dumps(result,ensure_ascii=False,indent=2))
