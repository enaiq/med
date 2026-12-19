#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.3877/cma.j.issn.1674-3253.2024.04.002","10.3969/j.issn.1673-4254.2017.08.09","10.11855/j.issn.0577-7402.2022.07.0674","10.7326/M22-1619","10.1007/s12020-026-04576-w","10.3760/cma.j.cn112138-20221122-00883")
positive="10.3389/fpls.2023.932923"
known={
 "The 2023 ESE Table 1 explicitly documents the actual 2016/2023 change": "https://academic.oup.com/ejendo/article/189/1/G1/7198474",
 "The Canadian classification itself is published and is a proper comparison, not a new discrepancy": "https://www.cua.org/system/files/Guideline-Files/8248.pdf",
 "A comment on the population-screening article already exists": "https://doi.org/10.7326/M22-2600",
 "Two open Chinese conference occurrences of 25456 are the audited records themselves": "https://files.sciconf.cn/upload/file/20231201/20231201142132_73849.pdf#page=1889"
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
   '"10.3877/cma.j.issn.1674-3253.2024.04.002" ("更正" OR "勘误" OR "PubPeer" OR "erratum")',
   '"肾上腺大占位病因构成研究" ("69.35" OR "勘误") "10.11855/j.issn.0577-7402.2022.07.0674"',
   '"10.3969/j.issn.1673-4254.2017.08.09" ("209" OR "140" OR "勘误")',
   '"10.7326/M22-1619" ("correction" OR "erratum" OR "PubPeer" OR "25456")',
   '"10.1007/s12020-026-04576-w" ("correction" OR "erratum" OR "0.464")',
   '"肾上腺偶发瘤" "25 456" "25 356"'
 ],
 "scope":"Bounded searches as of the run date, with a known positive where possible. Verification walls and dynamic PubPeer content are unknown. Literature sources and conference publication text are distinct from an external prior identification of their differences."
}, ensure_ascii=False,indent=2))
