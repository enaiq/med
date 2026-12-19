#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=('10.19538/j.cjps.issn1005-2208.2025.11.01', '10.3877/cma.j.issn.2095-3224.2024.01.006', '10.11735/j.issn.1671-170x.2025.01.b001', '10.1016/s0140-6736(20)30366-4', '10.1016/s0140-6736(11)61049-0', '10.1158/1940-6207.capr-22-0044', '10.1016/s2468-1253(26)00114-7')
positive="10.3389/fpls.2023.932923"
known={'Formal NEJM correction to the 2008 CAPP2 neoplasia publication; pre-existing source record': 'https://doi.org/10.1056/NEJMx090010', '2012 response acknowledges different short and long outcomes; no novelty claim on that difference': 'https://doi.org/10.1016/S0140-6736(12)60673-4', 'Newcastle 2025 early CaPP3 release; subsequent journal report supplies the full 4-cell criterion': 'https://www.ncl.ac.uk/press/articles/archive/2025/06/capp3trial/', '2019 Chinese journal report searched by Chinese exact title; native PDF is the report anchor': 'https://www.gjfckx.ac.cn/EN/abstract/abstract1709.shtml'}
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
        with urlopen(Request(u,headers={"User-Agent":"open-clinical-evidence-audit/1.0"}),timeout=11) as f:
            b=f.read()
        x={"url":u,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b)}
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
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
    data=dict(pool.map(lambda k:read(k,catalogues[k]),catalogues))
print(json.dumps({
 "check_date_utc":datetime.now(timezone.utc).date().isoformat(),
 "catalogues_and_doi_metadata":data,
 "prior_and_context_links":known,
 "manual_queries":['"10.19538/j.cjps.issn1005-2208.2025.11.01" CAPP2 勘误 OR PubPeer OR 更正', '"10.3877/cma.j.issn.2095-3224.2024.01.006" CAPP2 18/427 更正 OR PubPeer', '"林奇综合征相关子宫内膜癌研究进展" 张群 阿司匹林 50% 勘误 更正', '"10.11735/j.issn.1671-170X.2025.01.B001" CAPP2 其他肿瘤 PubPeer OR 更正', '"10.1016/S0140-6736(20)30366-4" CAPP2 "all primary cancer" "0.58" correction PubPeer', '"CAPP2" "older than 25" "older than 45" "21.5" appendix correction PubPeer'],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
