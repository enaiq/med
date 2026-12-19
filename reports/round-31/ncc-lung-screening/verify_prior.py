#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.1164/rccm.202204-0727OC","10.3779/j.issn.1009-3419.2023.102.10","10.1186/s12916-025-04065-3","10.1016/j.lanwpc.2025.101575","10.1016/j.annonc.2022.08.048")
positive="10.3389/fpls.2023.932923"
known={
 "Original NCC-LCm2021 publication and baseline data":"https://academic.oup.com/ajrccm/article/207/1/77/8428331",
 "Prior discussion of limited discrimination and population scope, editorial":"https://pmc.ncbi.nlm.nih.gov/articles/PMC9952870/",
 "Prior discussion of environmental risk factors not built into the model":"https://academic.oup.com/ajrccm/article/207/3/364/8428377",
 "Yinzhou acknowledged inaccessibility of NCC-LCm2021 to its team":"https://pmc.ncbi.nlm.nih.gov/articles/PMC12143837/",
 "Guangzhou accrual disclosed in primary abstract":"https://www.annalsofoncology.org/article/S0923753422039266/fulltext",
 "China national lung screening guideline (2023)":"https://pmc.ncbi.nlm.nih.gov/articles/PMC9987116/",
 "Guangzhou economic evaluation and native supplementary DOCX":"https://pmc.ncbi.nlm.nih.gov/articles/PMC12121091/"
}
catalogues={
 "blacklight_rng":"https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv",
 "observatory_copy":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv",
 "observatory_rng":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv",
 "handmer":"https://science.caseyhandmer.com/alzheimers/",
 "evidence_guide":"https://api.evidence.guide/checks/v1/public/identifier-counts?"+
   urlencode([("id","doi:"+k) for k in (positive,)+dois]),
 **{k:"https://api.crossref.org/works/"+quote(k,safe="") for k in dois},
 **{"pubpeer:"+k:"https://pubpeer.com/search?q="+quote(k,safe="") for k in (dois[0],dois[2],dois[3])},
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
  '"10.1164/rccm.202204-0727OC" corrigendum OR correction OR pubpeer NCC-LC',
  '"10.1186/s12916-025-04065-3" correction OR pubpeer "5966" OR "0.66"',
  '"10.1016/j.lanwpc.2025.101575" "3259" "3217" correction corrigendum',
  '"10.1186/s12916-025-04065-3" correction 5966 7568 Guangzhou beta'
 ],
 "scope":"Bounded open DOI/catalogue and journal-version searches as of audit date. Existing critiques of model external validity, non-tobacco predictors and clinical use are credited; exact reported link, denominators, unit grid and Yinzhou case reconstruction are the audit objects. Dynamic HTML is not a confirmation of zero PubPeer records."
},ensure_ascii=False,indent=2))
