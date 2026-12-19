#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.3760/cma.j.cn421158-20211227-00638","10.12354/j.issn.1000-8179.2026.20251701","10.12354/j.issn.1000-8179.2023.20221693","10.1200/JCO.2008.16.6785","10.1200/JCO.19.03117","10.1200/JCO.21.00278")
positive="10.3389/fpls.2023.932923"
known={
 "CCCG 2022 itself distinguishes COG and INRG in recommendation 4":"https://cs.medjournals.cn/article/doi/full/10.3760/cma.j.cn421158-20211227-00638",
 "Published INRG criteria and reprinted source chart are not new findings":"https://pmc.ncbi.nlm.nih.gov/articles/PMC2650388/",
 "The named later COG classification is an explicitly different classifier":"https://pubmed.ncbi.nlm.nih.gov/34319759/",
 "Original 2023 same-team 500-case conference abstract explicitly states that some Stage 3 cases change from high to intermediate under the other system":"https://onlinelibrary.wiley.com/doi/full/10.1002/pbc.30748",
 "2025 national guideline includes the original MS staging caveats":"https://www.gov.cn/lianbo/bumen/202507/P020250710595668350272.pdf#page=309"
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
        with urlopen(Request(u,headers={"User-Agent":"open-clinical-evidence-audit/1.0"}),timeout=11) as f:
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
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
    data=dict(pool.map(lambda k:read(k,catalogues[k]),catalogues))
print(json.dumps({
 "check_date_utc":datetime.now(timezone.utc).date().isoformat(),
 "catalogues_and_doi_metadata":data,
 "prior_and_context_links":known,
 "manual_queries":[
   '"10.3760/cma.j.cn421158-20211227-00638" ("更正" OR "勘误" OR "PubPeer" OR "erratum")',
   '"10.3760/cma.j.cn421158-20211227-00638" "Holmes" "总生存" (更正 OR PubPeer OR erratum)',
   '"CCCG-NB-2021" "L1" "中危" "MYCN" 2019 2025 "勘误"',
   '"10.12354/j.issn.1000-8179.2026.20251701" "92.59" OR "93.3" OR "勘误" OR PubPeer',
   '"儿童纵隔神经母细胞瘤" "5年OS" "勘误" 赵雅文 93.3 64.3'
 ],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
