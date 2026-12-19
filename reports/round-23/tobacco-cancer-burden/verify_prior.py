#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.20043/j.cnki.mpm.202401015","10.1002/cncr.34850","10.1186/s13690-026-01848-9")
positive="10.3389/fpls.2023.932923"
known={
 "Publisher original":"https://castjournals.cast.org.cn/joweb/xdyfyx/CN/1240375275251356120",
 "Earlier same-GBD comparison, not prior reporting of this internal conflict":"https://acsjournals.onlinelibrary.wiley.com/doi/10.1002/cncr.34850",
 "Downstream has national standardized rates correctly labelled":"https://link.springer.com/article/10.1186/s13690-026-01848-9",
 "SinoMed record":"https://www.sinomed.ac.cn/article.do?ui=2024319340",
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
  '"10.20043/j.cnki.MPM.202401015" 勘误 更正 公开核查 PubPeer 烟草',
  '"1990—2019年中国归因于烟草的肺癌疾病负担变化趋势分析" "勘误" OR "更正" OR "质疑"',
  '"10.20043/j.cnki.MPM.202401015" "Blacklight" OR "Metascience" OR "PubPeer"',
  'DOI-specific publisher page, Crossref updates and general public searches for the stated national magnitude, interval, and forecast percentage conflicts',
 ],
 "scope":"This is a dated public-catalogue screen, not a global guarantee. Catalogues generally cover selected titles, repositories, source supplements and anomaly types."
},ensure_ascii=False,indent=2))
