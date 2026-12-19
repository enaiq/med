#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.1038/bjc.2015.33","10.19450/j.cnki.jcrh.2022.02.003",
      "10.20892/j.issn.2095-3941.2021.0676","10.1007/s10549-014-2863-4",
      "10.12290/xhyxzz.2021-0462","10.1093/jnci/djv367",
      "10.1007/s12013-012-9400-z","10.1016/j.clbc.2017.07.014")
positive="10.3389/fpls.2023.932923"
known={
 "ACRIN article companion editorial":"https://doi.org/10.1093/jnci/djv408",
 "J-START initial randomised report":"https://pubmed.ncbi.nlm.nih.gov/26547101/",
 "2016 CSCO website reproduced reporting on ACRIN clinical composition":"https://www.csco.org.cn/cn/ncontent.aspx?oid=7282",
 "Prior med MIST risk-model round (separate result from Dong paired-test counts)":"https://github.com/enaiq/med/tree/main/reports/round-01",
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
  '"bjc.2015.33" "5 of 2795" "1.19" correction',
  '"25668012" letter critique "ultrasound" "Shen" randomized',
  '"10.20892/j.issn.2095-3941.2021.0676" "3,002" "2,294" erratum correction PubPeer Ding',
  '"10.12290/xhyxzz.2021-0462" 53 58 91.4 69.5 勘误',
  '"10.19450/j.cnki.jcrh.2022.02.003" Shen "0.16" 勘误',
  'DOI-limited PubPeer, Blacklight and Metascience Observatory searches',
 ],
 "scope":"Distinct prior study design discussions and editorials are credited without asserting no other commentary. DOI, exact value and journal publication update links were checked for the specific 2022 source-field reversals, the original Shen second-round discrepancy, and the downstream ACRIN case-composition wording. Sparse/paywalled/absent directory coverage is recorded."
},ensure_ascii=False,indent=2))
