#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.1016/S0140-6736(22)01541-0","10.1016/S0140-6736(25)01911-7","10.3971/j.issn.1000-8578.2026.26.0365","10.3760/cma.j.cn112152-20251230-00644")
positive="10.3389/fpls.2023.932923"
known={
 "2022 original incidence model, not a new estimate here":"https://pubmed.ncbi.nlm.nih.gov/36154677/",
 "2026 cohort and supplementary methodology already publicly available":"https://pubmed.ncbi.nlm.nih.gov/41453383/",
 "2026 Chinese journal co-author comparison of China and US childhood data":"https://coaa.istic.ac.cn/openjournal/periodicalArticle/0120260802492473",
 "Chinese specialists' primary institutional reproduction of the same comparative paper":"https://bch-ylnew.54doctor.net/Html/News/Articles/22316.html",
 "Beijing health authority 2022 release, including model information":"https://wjw.beijing.gov.cn/xwzx_20031/jcdt/202209/t20220923_2822086.html"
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
   '"10.1016/S0140-6736(25)01911-7" correction corrigendum PubPeer "survival" Ni pediatric survival',
   '"10.1016/S0140-6736(25)01911-7" "21 872" OR "11·7" "13·4" "bootstrap" criticism',
   '"10.1016/S0140-6736(22)01541-0" correction corrigendum "121145" or PubPeer',
   '"10.3971/j.issn.1000-8578.2026.26.0365" 原刊 PDF 肿瘤防治 儿童 李新萍 勘误',
   '"10.3760/cma.j.cn112152-20251230-00644" (勘误 OR PubPeer)'
 ],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
