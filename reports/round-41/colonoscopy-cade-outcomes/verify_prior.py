#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.1136/gutjnl-2018-317500","10.1053/j.gastro.2020.06.023","10.3760/cma.j.cn321463-20230925-00398","10.1016/S2468-1253(19)30411-X","10.1016/S2468-1253(19)30413-3","10.1056/NEJMoa1309086")
positive="10.3389/fpls.2023.932923"
known={
 "2019 randomized source with open tables and original figure":"https://pmc.ncbi.nlm.nih.gov/articles/PMC6839720/",
 "Chinese publication reproducing denominator description":"https://www.bjcancer.org/Html/News/Articles/9685.html",
 "Society 2026 review carries the published tandem lesion estimates":"https://csg.cma.org.cn/csg/a/l09cjo",
 "Prior U.S. ACG lecture reproduced table 3; that public copy is context":"https://webfiles.gi.org/links/virtgrandround/Week35_ACGVGR_Berzin_Artificial_Intelligence.pdf#page=16",
 "R37 benchmark audit covered public segmentation images rather than patient trial tables":"https://github.com/enaiq/med/tree/main/reports/round-37"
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
   '"10.1136/gutjnl-2018-317500" "0.3097" "0.5326" correction PubPeer',
   '"10.1136/gutjnl-2018-317500" error adenomas "422" Wang Blacklight',
   '"Wang" colonoscopy "317500" "correction" PubPeer Retraction Watch data integrity 2019 CADe',
   '"10.1053/j.gastro.2020.06.023" "13.89" "144" Wang adenoma correction published table',
   '"increased ADR" "0.3097" "0.5326" "317500" adenomas discrepancy 166 278'
 ],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
