#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.3969/j.issn.1001-5256.2022.08.007",
      "10.3760/cma.j.cn115610-20220805-00448",
      "10.3760/cma.j.cn112152-20220720-00502",
      "10.1258/096914103771773320","10.1007/s00432-004-0552-0",
      "10.1038/s41598-018-31119-9","10.1002/hep.26703","10.1002/ijc.10122")
positive="10.3389/fpls.2023.932923"
known={
 "Shanghai trial multiversion concerns":"https://www.cochranelibrary.com/cdsr/doi/10.1002/14651858.CD002799.pub2/pdf/full#page=10",
 "Qidong contemporary commentary":"https://doi.org/10.1016/j.ehbc.2004.05.003",
 "Yeh editorial":"https://pubmed.ncbi.nlm.nih.gov/24254319/",
 "Yeh published letter":"https://pubmed.ncbi.nlm.nih.gov/25044031/",
 "Yeh authors reply":"https://pubmed.ncbi.nlm.nih.gov/25042409/",
 "US NCI correctly gives Qidong age 30–69":"https://www.cancer.gov/types/liver/hp/liver-screening-pdq",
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
  '"10.3969/j.issn.1001-5256.2022.08.007" 勘误 表10 彰化',
  '"10.3760/cma.j.cn115610-20220805-00448" 8962 2152 0.69',
  '"Yeh" "8962" "2152" "0.69" 肝癌 指南 错',
  '"s41598-018-31119-9" "50–64" 30 40 erratum correction',
  '"096914103771773320" Qidong corrigendum erratum 0.83',
  'DOI-limited PubPeer and Metascience Observatory searches',
 ],
 "scope":"Publication links, specific table-cell queries and the available public integrity catalogues. Existing concerns about the Shanghai program, and the published comment/response about the Yeh original, are explicitly separate from the later domestic table crosswalk. Sparse, paywalled or absent index coverage is recorded as such."
},ensure_ascii=False,indent=2))
