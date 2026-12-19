#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.1016/j.lungcan.2018.01.003","10.1093/annonc/mdx383.001","10.2139/ssrn.7146329","10.1056/NEJMoa1102873")
positive="10.3389/fpls.2023.932923"
known={
 "Earlier repository R14 LDCT guideline age, thresholds and 31%": "https://github.com/enaiq/med/tree/main/reports/round-14/ldct-screening-provenance",
 "Earlier R31 risk score and Guangzhou/Ningbo cohort": "https://github.com/enaiq/med/tree/main/reports/round-31/ncc-lung-screening",
 "The FEAM evidence review already groups Qian 2017 and Yang 2018 as one Shanghai study; the report does not claim identity as novel": "https://www.feam.eu/wp-content/uploads/cancer-screening-rapid-review-01.pdf#page=18",
 "Published primary distinction between positive tests and at least one positive participant": "https://www.cancer.gov/types/lung/research/nlst-qa",
 "ClinicalTrials.gov registration source itself": "https://clinicaltrials.gov/study/NCT02898441"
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
    '"NCT02898441" "380" "1516" correction CLUS Shanghai screening',
    '"10.1016/j.lungcan.2018.01.003" ("correction" OR "corrigendum" OR "PubPeer") "3512"',
    '"10.2139/ssrn.7146329" "27.81" (correction OR corrigendum OR PubPeer)',
    '"循证医学" "每320" "24.2%" 韩宝惠 (勘误 OR 更正 OR PubPeer)',
    '"10.1093/annonc/mdx383.001" Shanghai Qian (erratum OR correction OR PubPeer)'
 ],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
