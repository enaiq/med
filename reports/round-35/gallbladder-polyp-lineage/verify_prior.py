#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.3760/cma.j.cn115610-20200605-00420","10.3877/cma.j.issn.2095-3232.2025013","10.19538/j.cjps.issn1005-2208.2025.11.10","10.21037/hbsn.2018.12.15","10.3748/wjg.v11.i14.2171","10.1016/j.surg.2021.04.035","10.1007/s00464-023-10056-3")
positive="10.3389/fpls.2023.932923"
known={
 "The 2021 Surgery abstract explicitly states the same study size and source design":"https://pubmed.ncbi.nlm.nih.gov/34090677/",
 "The 2025 model directly cites both earlier reports, in references 17 and 21":"https://zhgzwkssxdzzz.cma-cmc.com.cn/CN/10.3877/cma.j.issn.2095-3232.2025013",
 "BJR review has already separated and discussed heterogeneity in gallbladder polyp malignant-risk designs":"https://pmc.ncbi.nlm.nih.gov/articles/PMC10996949/",
 "Official SRU thresholds already publicly expressed by risk and clinical referral":"https://pubs.rsna.org/doi/full/10.1148/radiol.213079",
 "Chinese consensus literal clinical boundary is already published":"https://doi.org/10.3760/cma.j.cn112139-20210811-00373"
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
   '"10.3760/cma.j.cn115610-20200605-00420" "更正" OR "勘误" OR "PubPeer" OR "erratum"',
   '"10.3877/cma.j.issn.2095-3232.2025013" "更正" OR "勘误" OR "PubPeer" OR "erratum"',
   '"10.21037/hbsn.2018.12.15" "correction" OR "erratum" OR "PubPeer"',
   '"gallbladder polyp" "Zhang" "nomogram" site:blacklight.science OR site:metascienceobservatory.org OR site:pubpeer.com'
 ],
 "scope":"This is a bounded catalogue and documentation check, not evidence that unpublished concerns do not exist. The sample provenance, threshold disagreements, and supplied computations are separate from already published limitations of surgical cohorts and guideline differences."
}, ensure_ascii=False,indent=2))
