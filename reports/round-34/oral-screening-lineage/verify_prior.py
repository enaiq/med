#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.12114/j.issn.1007-9572.2022.0303","10.1016/j.joms.2019.08.002","10.1371/journal.pone.0034773","10.1186/1471-2407-10-685","10.11735/j.issn.1004-0242.2026.06.A001","10.1016/s0140-6736(05)66658-5","10.1200/jco.20.02855","10.1002/hed.26992")
positive="10.3389/fpls.2023.932923"
known={
 "IARC review of the different outcome estimates from the single Kerala trial":"https://www.ncbi.nlm.nih.gov/books/NBK611816/",
 "Cochrane review details the same trial and existing methodological concerns":"https://pmc.ncbi.nlm.nih.gov/articles/PMC8078625/",
 "Cheung 2021 explicitly attributes cohort changes to three duplicates and outcome updates":"https://pmc.ncbi.nlm.nih.gov/articles/PMC8189638/",
 "Chinese Stomatological Association PDF, first hosted edition":"https://www.cndent.com/wp-content/uploads/2026/10/T_CHSA-119-2026-%E5%8F%A3%E8%85%94%E6%BD%9C%E5%9C%A8%E6%81%B6%E6%80%A7%E7%96%BE%E6%82%A3%E7%99%8C%E5%8F%98%E6%97%A9%E7%AD%9B%E6%97%A9%E8%AF%8A%E4%B8%93%E5%AE%B6%E5%85%B1%E8%AF%86.pdf",
 "Chinese General Practice article, journal diagnostics of heterogeneity and sensitivity":"https://www.chinagp.net/CN/10.12114/j.issn.1007-9572.2022.0303"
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
        with urlopen(Request(u,headers={"User-Agent":"open-clinical-evidence-audit/1.0"}),timeout=22) as f:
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
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
    data=dict(pool.map(lambda k:read(k,catalogues[k]),catalogues))
print(json.dumps({
 "check_date_utc":datetime.now(timezone.utc).date().isoformat(),
 "catalogues_and_doi_metadata":data,
 "prior_and_context_links":known,
 "manual_queries":[
   '"10.12114/j.issn.1007-9572.2022.0303" "109 047" 勘误 重复 Wu 癌变',
   '"10.12114/j.issn.1007-9572.2022.0303" "20841" OR "88,206" OR "2628" correction PubPeer',
   '"10.1016/j.joms.2019.08.002" 2628 41 correction',
   '"T/CHSA 119—2026" "0.97" OR "0.73" Kerala 口腔癌 患病率 勘误',
   '"T/CHSA 119—2026" "71%" Essat 诊断 共识 更正'
 ],
 "scope":"Public DOI and publication correction metadata, bounded public issue datasets, and textual search. Histologic sample identifiers and the full Wu dissertation were not shared."
}, ensure_ascii=False,indent=2))
