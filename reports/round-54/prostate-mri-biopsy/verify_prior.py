#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures,argparse
from pathlib import Path
ap=argparse.ArgumentParser(); ap.add_argument("--cache-dir",type=Path); args=ap.parse_args()
cache_names={"blacklight_rng":"blacklight.csv","observatory_copy":"msosupp.csv","observatory_rng":"msorng.csv"}
dois=('10.7507/1001-5515.201911076', '10.3877/cma.j.issn.1674-0785.2023.09.010', '10.3760/cma.j.cn112152-20250212-00053', '10.1056/nejmoa2209454', '10.1056/nejmoa1801993', '10.1016/s1470-2045(18)30569-2', '10.1056/nejmoa1910038', '10.1016/s0140-6736(16)32401-1', '10.19723/j.issn.1671-167x.2024.04.005', '10.13201/j.issn.1001-1420.2022.06.013')
positive="10.3389/fpls.2023.932923"
known={'GOTEBORG-2 randomized strategy versus procedural comparison, originally disclosed by investigators': 'https://www.nejm.org/doi/abs/10.1056/NEJMoa2209454#t02', 'No separate novelty assertion for the existence of the paired design in MRI-FIRST': 'https://pubmed.ncbi.nlm.nih.gov/30470502/', 'Trio distinct G3 analysis and common surgical comparison, already disclosed by original authors': 'https://www.nejm.org/doi/full/10.1056/NEJMoa1910038'}
catalogues={
 "blacklight_rng":"https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv",
 "observatory_copy":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv",
 "observatory_rng":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv",
 "handmer":"https://science.caseyhandmer.com/alzheimers/",
 "evidence_guide":"https://api.evidence.guide/checks/v1/public/identifier-counts?"+
   urlencode([("id","doi:"+k) for k in (positive,)+dois]),
 **{k:"https://api.crossref.org/works/"+quote(k,safe="") for k in dois},
 **{"pubpeer:"+k:"https://pubpeer.com/search?q="+quote(k,safe="") for k in dois[:6]},
}
def read(k,u):
    try:
        cached = args.cache_dir is not None and k in cache_names
        if cached:
            b=(args.cache_dir/cache_names[k]).read_bytes()
        else:
            with urlopen(Request(u,headers={"User-Agent":"Mozilla/5.0 open-clinical-evidence-audit/1.0"}),timeout=12) as f:
                b=f.read()
        x={"url":u,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b)}
        if cached: x["snapshot_date_utc"]="2026-12-19"
        s=b.decode("utf-8-sig")
        if k in dois:
            m=json.loads(s)["message"]
            x.update(title=m.get("title"),relation=m.get("relation"),updated_by=m.get("updated-by"),update_to=m.get("update-to"))
        elif k.startswith("pubpeer:"):
            x["scope"]="public HTML transport only; dynamically loaded entries or verification walls are not zero results"
            x["challenge_or_script_dynamic"] = any(a in s.lower() for a in ("verify","javascript","cloudflare","challenge"))
        elif k=="evidence_guide":
            x.update(doi_order=(positive,)+dois,reply=json.loads(s))
        else:
            x["doi_counts"]={d:s.lower().count(d.lower()) for d in dois}
            if u.endswith("csv"):
                x["csv_data_rows"]=sum(1 for _ in csv.DictReader(io.StringIO(s)))
        return k,x
    except Exception as e:
        return k,{"url":u,"status":"unavailable","error":str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as pool:
    data=dict(pool.map(lambda k:read(k,catalogues[k]),catalogues))
print(json.dumps({
 "check_date_utc":datetime.now(timezone.utc).date().isoformat(),
 "catalogues_and_doi_metadata":data,
 "prior_and_context_links":known,
 "manual_queries":['"201911076" "452" pdf 李德润 历年 前列腺 生物医学工程学杂志 全文', '"10.3877/cma.j.issn.1674-0785.2023.09.010" PubPeer 勘误 Zhao', '"10.3760/cma.j.cn112152-20250212-00053" "0.6%" 靶向 前列腺 癌 共识 勘误 PubPeer', '"MRI-TRUS认知融合靶向穿刺技术" 李德润 勘误 PubPeer 201911076 124 165'],
 "repository_exact_search_observation":{"repository":"enaiq/med","branch":"main (default)","date_utc":"2026-12-19","result_counts":{'10.7507/1001-5515.201911076': 0, '10.3760/cma.j.cn112152-20250212-00053': 0, '10.3877/cma.j.issn.1674-0785.2023.09.010': 0, '10.1056/NEJMoa2209454': 0, '10.1056/NEJMoa1910038': 0, 'PMC9927606': 0}},
 "scope":"Bounded public archive and correction check. Dynamically served or non-indexed discussion is outside these zero-count claims."
}, ensure_ascii=False,indent=2))
