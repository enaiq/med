#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.3760/cma.j.cn112152-20240119-00035","10.1016/j.jncc.2024.01.006",
      "10.3760/cma.j.cn112152-20240208-00068","10.7539/j.issn.1672-2981.2024.09.036")
positive="10.3389/fpls.2023.932923"
known={
 "Domestic national original and public abstract":"https://rs.yiigle.com/cmaid/1495403",
 "JNCC first 2022 release":"https://pmc.ncbi.nlm.nih.gov/articles/PMC11256708/",
 "IARC 2022 China data and source box":"https://gco.iarc.who.int/media/globocan/factsheets/populations/160-china-fact-sheet.pdf",
 "Separate prediction for year 2024 with C50 men isolated":"https://pmc.ncbi.nlm.nih.gov/articles/PMC13731668/",
 "Chinese journal in same period correctly labels stomach cancer fifth":"https://cs.medjournals.cn/article/en/doi/full/10.3760/cma.j.cn112152-20240416-00152",
 "Earlier downstream Chinese breast-fifth wording, not an audit of the discrepancy":"https://www.beckmancoulter.cn/news/detail/250424054836366/",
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
  '"10.3760/cma.j.cn112152-20240119-00035" 勘误 OR 更正 OR 质疑 排名 其他恶性肿瘤',
  '"2022年中国恶性肿瘤流行情况分析" 胃癌 乳腺癌 第五 错误 OR 误植 OR 勘误',
  '"10.1016/j.jncc.2024.01.006" erratum OR correction OR PubPeer "other sites"',
  '"PMC11256708" Blacklight OR Metascience OR PubPeer 482.47',
  '"10.3760/cma.j.cn112152-20240208-00068" PubMed "The top three malignant tumors in China"',
  'Exact 2022 China counts and registered data method comparisons, publication pages and DOI metadata',
 ],
 "scope":"Public-dated first-pass catalogue screen. Correct uses of gastric-cancer rank and verbatim reuse are credited; they were not treated as published audits of the specific cross-table, rounding, or country-label discrepancies. A public miss is not a global novelty guarantee."
},ensure_ascii=False,indent=2))
