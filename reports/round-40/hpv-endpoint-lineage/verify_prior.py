#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.1016/j.imj.2025.100164","10.1016/j.lanwpc.2025.101668","10.1016/S1473-3099(22)00435-2","10.3389/fimmu.2023.1112750","10.3390/vaccines14020140","10.1016/S1473-3099(26)00221-5","10.12290/xhyxzz.2021-0082")
positive="10.3389/fpls.2023.932923"
known={
 "NCT01735006 identity is already explicit in both extension publications":"https://clinicaltrials.gov/study/NCT01735006",
 "China CDC correctly transmits 8827 screened; 1455 excluded; 7372 assigned":"https://literature.chinacdc.cn/xuekefuwu/gonggongweishengxueshuredianzhuiz/202210/t20221017_261665.html",
 "Primary nine-valent report notes continuing follow-up":"https://pubmed.ncbi.nlm.nih.gov/42379209/",
 "First site nine-year paper publisher copy":"https://www.sciopen.com/article/10.1016/j.imj.2025.100164",
 "R13 and R30 covered treatment, not prophylactic vaccine, and R17 covered screening":"https://github.com/enaiq/med/tree/main/reports"
}
catalogues={
 "blacklight_rng":"https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv",
 "observatory_copy":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv",
 "observatory_rng":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv",
 "handmer":"https://science.caseyhandmer.com/alzheimers/",
 "evidence_guide":"https://api.evidence.guide/checks/v1/public/identifier-counts?"+
   urlencode([("id","doi:"+k) for k in (positive,)+dois]),
 **{k:"https://api.crossref.org/works/"+quote(k,safe="") for k in dois},
 **{"pubpeer:"+k:"https://pubpeer.com/search?q="+quote(k,safe="") for k in dois[:4]},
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
 "manual_queries":[
   '"10.1016/j.imj.2025.100164" (correction OR erratum OR PubPeer) "2.45" or "HPV39"',
   '"1455 women" "NCT01735006" (corrigendum OR "enrolled" OR PubPeer)',
   '"10.1016/j.lanwpc.2025.101668" "Fisher" (correction OR PubPeer)',
   '"10.1016/S1473-3099(26)00221-5" (correction OR PubPeer) "CIN2" ',
   '"10.12290/xhyxzz.2021-0082" "均为100%" 勘误 '
 ],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
