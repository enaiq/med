#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.3389/fonc.2022.883401","10.1016/j.lanwpc.2024.101172","10.1016/j.jncc.2022.11.002","10.3760/cma.j.cn112338-20240918-00581")
positive="10.3389/fpls.2023.932923"
known={
 "UK trial primary positive comparison, verified deaths and simultaneous alternate ONS endpoint": "https://data.parliament.uk/DepositedPapers/Files/DEP2010-1560/DEP2010-1560.pdf",
 "2024 native JATS version and linked supplemental material": "https://pmc.ncbi.nlm.nih.gov/articles/PMC11380381/",
 "2022 primary model article with DOI and supplement": "https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2022.883401/full",
 "Chinese six-cancer model methods and Figure 3, explicitly separate positive comparator": "https://doi.org/10.1016/j.jncc.2022.11.002",
}
catalogues={
 "blacklight_rng":"https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv",
 "observatory_copy":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv",
 "observatory_rng":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv",
 "handmer":"https://science.caseyhandmer.com/alzheimers/",
 "evidence_guide":"https://api.evidence.guide/checks/v1/public/identifier-counts?"+
   urlencode([("id","doi:"+k) for k in (positive,)+dois]),
 **{k:"https://api.crossref.org/works/"+quote(k,safe="") for k in dois},
}
def read(k,u):
    try:
        with urlopen(Request(u,headers={"User-Agent":"open-clinical-evidence-audit/1.0"}),timeout=15) as f:
            b=f.read()
        x={"url":u,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b)}
        s=b.decode("utf-8-sig")
        if k in dois:
            m=json.loads(s)["message"]
            x.update(title=m.get("title"),relation=m.get("relation"),updated_by=m.get("updated-by"),update_to=m.get("update-to"))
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
  '"10.1016/j.lanwpc.2024.101172" "4810" "4817" correction OR erratum OR PubPeer OR "NNS"',
  '"MIMIC-CRC" "883401" "515" "200" "637" "127" correction OR Blacklight OR "Metascience Observatory"',
  '"10.1016/j.lanwpc.2024.101172" OR "10.3389/fonc.2022.883401" site:pubpeer.com OR site:blacklight.science OR site:metascienceobservatory.org',
  '"101172" "genetic algorithm" "simulated annealing" Lu colorectal screening correction OR commentary erratum'
 ],
 "scope":"Public DOI and fingerprint searches. The UKFSS alternate cause-of-death adjudication is published context. Unindexed, restricted and unresolved records remain outside the searched scope."
},ensure_ascii=False,indent=2))
