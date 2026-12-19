#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.21037/hbsn-2024-743","10.14218/CSP.2026.00004","10.3760/cma.j.cn321463-20211223-00768","10.1200/JCO.22.00298","10.1001/jamaoncol.2024.1930","10.1200/JCO.22.01287","10.1001/jamaoncol.2020.2948","10.1016/j.pan.2021.05.304","10.1038/s43856-026-01822-0")
positive="10.3389/fpls.2023.932923"
known={
 "JAMA primary correction scope: author byline only":"https://doi.org/10.1001/jamaoncol.2024.4287",
 "Published JAMA discussion addresses nonrandomized matching and lead-time, which this audit does not claim as new":"https://jamanetwork.com/journals/jamaoncology/fullarticle/2820691",
 "JCO companion editorial already printed a different stage-I count for CAPS5; the present audit traces figures and downstream units":"https://doi.org/10.1200/JCO.22.01287",
 "R41 concerned clinical colonoscopy; R5/R16/R23 concern other pancreatic use cases":"https://github.com/enaiq/med/tree/main/reports"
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
   '"10.21037/hbsn-2024-743" "number needed to screen" "erratum" PubPeer',
   '"10.21037/hbsn-2024-743" "Table 1" imputation stacked correction',
   '"10.1001/jamaoncol.2024.1930" "26" "2016" "eTable 1" correction erratum PubPeer',
   '"JCO.22.00298" "160 person-years" correction "9.8 years"',
   '"10.14218/CSP.2026.00004" "6.75" OR "end-pac" corrigendum published',
   '"10.3760/cma.j.cn321463-20211223-00768" "胰腺" 勘误 "累积" Ru'
 ],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
