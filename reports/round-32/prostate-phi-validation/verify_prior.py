#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.4103/aja.aja_125_18","10.1186/s12885-026-15577-3","10.3390/jcm12010339","10.1111/bju.16457","10.3760/cma.j.cn112152-20211226-00975")
positive="10.3389/fpls.2023.932923"
known={
 "Wu 2019 original (including the biopsy versus screening scope)": "https://pmc.ncbi.nlm.nih.gov/articles/PMC6859657/",
 "Wuhan 2026 original review and Tongji clinical cohort": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12911344/",
 "Zhou 2023 exact original cited by Wuhan, different from the separate 128-man and PI-RADS3 papers": "https://pmc.ncbi.nlm.nih.gov/articles/PMC9821430/",
 "Hong Kong original reporting and supplementary methods": "https://pmc.ncbi.nlm.nih.gov/articles/PMC11628905/",
 "2022 national clinical guideline": "https://pubmed.ncbi.nlm.nih.gov/35073647/"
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
        with urlopen(Request(u,headers={"User-Agent":"open-clinical-evidence-audit/1.0"}),timeout=22) as f:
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
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
    data=dict(pool.map(lambda k:read(k,catalogues[k]),catalogues))
print(json.dumps({
 "check_date_utc":datetime.now(timezone.utc).date().isoformat(),
 "catalogues_and_doi_metadata":data,
 "prior_and_context_links":known,
 "manual_queries":[
   '"10.4103/aja.aja_125_18" "1045" correction OR corrigendum OR PubPeer',
   '"10.1186/s12885-026-15577-3" "68.77" correction OR corrigendum OR PubPeer',
   '"10.3390/jcm12010339" "0.970" correction OR corrigendum OR PubPeer',
   '"10.1111/bju.16457" "399" OR "339" OR "TURP" correction OR corrigendum OR PubPeer'
 ],
 "scope":"Open DOI/catalogue and journal searches only; unknown availability and dynamic bibliographies are kept separate from observed zero matches."
}, ensure_ascii=False,indent=2))
