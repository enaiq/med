#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.1136/gutjnl-2018-317556","10.3760/cma.j.cn115610-20231207-00239","10.3760/cma.j.issn.1674-0815.2018.01.003","10.21147/j.issn.1000-9604.2021.02.05","10.1186/s12876-022-02315-9","10.1097/cm9.0000000000003101")
positive="10.3389/fpls.2023.932923"
known={
 "Original seven-variable research and its original Table 5":"https://gut.bmj.com/content/68/9/1576",
 "Original 2017 five-variable Shanghai consensus publication":"https://cmab.yiigle.com/uploads/guide_html/中国早期胃癌筛查流程专家共识意见(草案2017年，上海).html",
 "Original Chinese consensus published in 2024":"https://cs.medjournals.cn/article/doi/full/10.3760/cma.j.cn115610-20231207-00239",
 "Chinese journal review attached to earlier five-variable model":"https://pmc.ncbi.nlm.nih.gov/articles/PMC8181866/",
 "Wenzhou independent five-variable implementation with original ranked count control":"https://link.springer.com/article/10.1186/s12876-022-02315-9",
 "Nanjing newspaper reuse of the range, direct published issue":"https://doss.xhby.net/zpaper/njcb/pc/att/202412/05/a727578b-c985-4ad9-b192-c173e517af3e.pdf"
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
  'Cai Q "0.757" "0.727" "317556" gastric PubPeer correction erratum 70.8 69.6',
  '"115610-20231207-00239" 胃癌 17 32 勘误 0 23 "中华消化外科杂志"',
  '"70.8%" "70.3%" "66.7%" 胃癌 "评分" 0 23 25 早期 中国 国内',
  '"gutjnl-2018-317556" "calibration" "0.629" "0.605" correction OR error OR PubPeer',
  '"gutjnl-2018-317556" OR "115610-20231207-00239" site:pubpeer.com OR site:blacklight.science OR site:metascienceobservatory.org'
 ],
 "scope":"Bounded DOI and row-fingerprint checks. The distinct five and seven variable rules, table maximum and cohort labels already appear in the cited original documents. Finding refers to the audited relationships between published numbers, not ownership of existing rules."
},ensure_ascii=False,indent=2))
