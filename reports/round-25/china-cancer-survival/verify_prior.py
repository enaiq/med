#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.1016/j.jncc.2024.06.005","10.1016/s2214-109x(18)30127-x","10.1038/s41598-023-37252-4")
positive="10.3389/fpls.2023.932923"
known={
 "Contemporaneous caveats and supplement of 2024 national analysis":"https://pmc.ncbi.nlm.nih.gov/articles/PMC11401485/",
 "2018 national first release":"https://www.sciencedirect.com/science/article/pii/S2214109X1830127X",
 "Shandong published reuse":"https://pmc.ncbi.nlm.nih.gov/articles/PMC10293178/",
 "Verified secondary uptake, reports both dating usages":"https://www-search.liangyihui.net/doc/139733",
 "Healthy China Action primary document, indicators":"https://www.nhc.gov.cn/guihuaxxs/c100133/201907/2a6ed52f1c264203b5351bdbbadd2da8/files/1734002262800_66115.pdf#page=18",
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
  '"10.1016/j.jncc.2024.06.005" erratum OR correction OR PubPeer "34,845" OR "986" "34,854"',
  '"10.1038/s41598-023-37252-4" "659,732" correction OR PubPeer "2012–2015"',
  '"10.1016/S2214-109X(18)30127-X" "inverse variance" erratum correction "variance of each survival estimate"',
  '"Cancer survival statistics in China 2019–2021" "Blacklight" OR "Metascience Observatory" OR "PubPeer"',
  'Primary fixed registry series, date-binned 2018 and 2024 public national survival, explicit official supplemental explanations kept distinct from external notices'
 ],
 "scope":"Public dated screen for the specified source-to-table and chronology findings. Previously disclosed hybrid estimation and newer age weights are controls, not claimed as original discoveries. A miss is limited to accessible public catalogues and search indexes."
},ensure_ascii=False,indent=2))
