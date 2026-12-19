#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.19401/j.cnki.1007-3639.2021.05.010","10.11735/j.issn.1004-0242.2022.01.A001","10.3760/cma.j.cn112152-20211226-00975","10.1002/uro2.76","10.19723/j.issn.1671-167x.2026.04.002","10.19401/j.cnki.1007-3639.2026.09.010","10.2196/47161","10.1056/nejmoa2503223")
positive="10.3389/fpls.2023.932923"
known={
 "The ERSPC 23-year publication has a recorded erratum; the revised PubMed abstract retains the 16- and 23-year NNI/NND pairs":"https://pubmed.ncbi.nlm.nih.gov/41812212/",
 "The Rotterdam pilot authors reported 54% less metastasis and 52% less disease-specific death; this report traces the new China consensus reversal":"https://doi.org/10.1016/j.eururo.2018.10.053",
 "The 2021 EAU position reproduced the original order correctly; not a prior disclosure of the downstream reversal":"https://doi.org/10.1016/j.eururo.2021.07.024",
 "R42 China treatment of metastatic prostate disease is separate from population PSA screening":"https://github.com/enaiq/med/tree/main/reports/round-42"
}
catalogues={
 "blacklight_rng":"https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv",
 "observatory_copy":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv",
 "observatory_rng":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv",
 "handmer":"https://science.caseyhandmer.com/alzheimers/",
 "evidence_guide":"https://api.evidence.guide/checks/v1/public/identifier-counts?"+
   urlencode([("id","doi:"+k) for k in (positive,)+dois]),
 **{k:"https://api.crossref.org/works/"+quote(k,safe="") for k in dois},
 **{"pubpeer:"+k:"https://pubpeer.com/search?q="+quote(k,safe="") for k in dois[:6]},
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
  '"10.19401/j.cnki.1007-3639.2021.05.010" 勘误 OR PubPeer OR 更正',
  '"前列腺癌筛查" "11、13和16年" "0.34" ERSPC correction PubPeer',
  '"10.11735/j.issn.1004-0242.2022.01.A001" 哥德堡 鹿特丹 勘误 更正',
  '"10.1002/uro2.76" "54%" "52%" Hot Issues Erratum PubPeer',
  '"10.19723/j.issn.1671-167X.2026.04.002" 570 勘误 更正 PubPeer',
  '"The Impact of Prostate-Specific Antigen Screening" 47161 correction 6.78 3,177,289 Yinzhou',
  '"10.2196/47161" "0.02" "2.76" "supplementary" correction PubPeer'
 ],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
