#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.3760/cma.j.cn112152-20240208-00068","10.1016/s0140-6736(22)01438-6","10.1093/annonc/mdx342","10.1016/s2214-109x(18)30488-1","10.3322/caac.21440")
positive="10.3389/fpls.2023.932923"
known={
 "Chinese journal official article, first-party publication": "https://cs.medjournals.cn/article/doi/full/10.3760/cma.j.cn112152-20240208-00068",
 "Same Chinese original issue manuscript shared by its senior author": "https://www.researchgate.net/publication/380727018_Comparison_of_the_latest_cancer_statistics_cancer_epidemic_trends_and_determinants_between_China_and_the_United_States",
 "Early publication reprint (transmission, not independent validation)": "https://www-search.liangyihui.net/doc/130020",
 "Official GBD appendix, explicitly different historical and 2019 tables": "https://pmc-oa-opendata.s3.amazonaws.com/PMC9395583.1/mmc1.pdf",
 "2013 China version split into mortality (S3) and incidence (S4)": "https://doi.org/10.1093/annonc/mdx342",
 "Repository R24 already cites same Chinese DOI for unrelated country-label sections": "https://github.com/enaiq/med/tree/main/reports/round-24/national-cancer-register-2022"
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
  '"20240208-00068" "48.3" "50.9" 更正 OR 勘误 OR PubPeer OR 2005 癌症',
  '"48.3%" "49.8%" "50.9%" "49.5%" "归因" 中国 美国 GBD 2005 2014 correction',
  '"20240208-00068" OR "10.1093/annonc/mdx342" site:pubpeer.com OR site:blacklight.science OR site:metascienceobservatory.org',
  '"20240208-00068" "48.3" 49.8 引用 中国 肿瘤 "感染" 公布 循证',
  '"mdx342" "18.8" "16.7" erratum OR correction OR "cancer deaths" supplementary'
 ],
 "scope":"Public DOI and fingerprint searches. Earlier R24 used other fields of the same journal article. The primary studies and early republication are cited as data sources; none is presumed independent if it shares authors or definitions."
},ensure_ascii=False,indent=2))
