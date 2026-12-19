#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures,argparse
from pathlib import Path
ap=argparse.ArgumentParser(); ap.add_argument("--cache-dir",type=Path); args=ap.parse_args()
cache_names={"blacklight_rng":"blacklight.csv","observatory_copy":"msosupp.csv","observatory_rng":"msorng.csv"}
dois=('10.19538/j.fk2023090116','10.19538/j.fk2024010115','10.1200/jco.2023.41.16_suppl.5510','10.1016/s1470-2045(24)00531-x','10.1200/jco.24.00686','10.1200/jco.21.00605','10.1001/jamasurg.2023.3944','10.1001/jamasurg.2022.0143','10.1016/s1470-2045(23)00396-0','10.3877/cma.j.issn.1673-5250.2026.02.004','10.1001/jamanetworkopen.2020.13940','10.1016/s0090-8258(21)00754-x','10.3389/fonc.2025.1639810','10.3389/fonc.2025.1714997','10.1111/aogs.15094','10.1136/ijgc-2022-igcs.2')
positive="10.3389/fpls.2023.932923"
known={
 "Prior literature already compares primary endpoint and case sequence of CHIPOR and HORSE; those general cautions are context":"https://www.ejgo.org/search.php?code=1114JGO&id=10.3802%2Fjgo.2025.36.e73&vmode=FULL&where=aview",
 "Prior brief report about discrepancies in the distinct 2015 Spiliotis trial, excluded as old":"https://www.international-journal-of-gynecological-cancer.com/article/S1048-891X%2824%2904344-5/fulltext",
 "NICE and ASCO contemporary assessments separate the randomized recurrent HIPEC trials":"https://www.nice.org.uk/guidance/ng83/resources/2025-exceptional-surveillance-of-ovarian-cancer-recognition-and-initial-management-colorectal-cancer-and-oesophagogastric-cancer-assessment-and-management-in-adults-pdf-17652020044741",
}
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
 "manual_queries":[
   '"10.19538/j.fk2023090116" "非随机" "5.8" 更正 PubPeer 卵巢癌 数据',
   '"5.8个月" "CHIPOR" 腹腔 2023 卵巢癌',
   '"10.19538/j.fk2023090116" "KGOG" "Ⅰ级" 纠错 勘误',
   '"NCT01539785" "01539785" 2023 腹腔热灌注 指南 勘误',
   '"10.19538/j.fk2024010115" "KH" "双药" 纠错 CHIPOR KGOG-3042',
   '"39549720" "5510" "0.69" "0.73" adverse renal corrections',
   '"HR" "43699" "6/79" "HIPEC" 更正 刘子阳',
   '"83个月" "64~10" 卵巢癌 HORSE 20018 改正',
 ],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
