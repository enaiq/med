#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.1016/s2468-2667(21)00157-2","10.1002/cam4.5792","10.3760/cma.j.cn112152-20221007-00680","10.1016/j.jncc.2023.12.001")
positive="10.3389/fpls.2023.932923"
known={
 "2023 Wiley affiliation-only correction": "https://onlinelibrary.wiley.com/doi/full/10.1002/cam4.5792",
 "2021 complete-case caveat": "https://pubmed.ncbi.nlm.nih.gov/34838194/",
 "2022 CMA original putative clinical frequencies": "https://pubmed.ncbi.nlm.nih.gov/36575780/",
 "Approved JNCC English translation": "https://pmc.ncbi.nlm.nih.gov/articles/PMC11390704/",
 "Company first application industry overview": "https://www1.hkexnews.hk/listedco/listconews/sehk/2023/0925/10907543/sehk23061100095.pdf#page=36",
 "Company formal CN filing, industry overview": "https://www1.hkexnews.hk/listedco/listconews/sehk/2023/0913/2023091300014_c.pdf#page=235",
 "Company formal EN filing, industry overview": "https://www1.hkexnews.hk/listedco/listconews/sehk/2023/0913/2023091300013.pdf#page=235",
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
  '"cam4.5792" correction OR erratum OR PubPeer OR Blacklight OR Metascience Observatory OR "76.6%" "73.2%"',
  '"00157-2" OR "34838194" "stage" site:pubpeer.com OR site:blacklight.science OR site:metascienceobservatory.org',
  '"20221007-00680" "3%~10%" "10.1002/cncr.11083" 复发 首次 转移 勘误',
  '"M802" "49.9" "49.6" "52.8%" "Wuhan YZY" correction 勘误',
  '"52.8%" OR "52·8%" "late-stage breast cancer" China alternate population estimates',
  '"基本医疗保险基金和公共卫生服务资金协同视角下的疾病早期筛查机制优化研究" "52.8%" 纠正',
  'Repository enaiq/med rounds 1–25: prior national projects focus on incidence, relative survival, and screening rather than the source-to-denominator relationships in this package'
 ],
 "scope":"Bounded public same-case screen. The original stage exclusions, company version history and Wiley affiliation correction are disclosed context. A miss is limited to queried public catalogues and searchable pages, not a claim about inaccessible records."
},ensure_ascii=False,indent=2))
