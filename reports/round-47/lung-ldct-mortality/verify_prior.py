#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=('10.1016/j.jtho.2022.07.033', '10.1016/j.lungcan.2018.01.003', '10.1016/j.lungcan.2023.107262', '10.3779/j.issn.1009-3419.2025.102.43', '10.3779/j.issn.1009-3419.2023.102.10', '10.1016/s2213-2600(21)00560-9', '10.2139/ssrn.7146329', '10.1056/nejmoa1102873', '10.1056/nejmoa1911793')
positive="10.3389/fpls.2023.932923"
known={'Li prospective cohort and Causality questions publicly noted in this contemporary editorial; excluded as novelty': 'https://doi.org/10.1016/S2213-2600(22)00047-9', '2023 original guideline acknowledges source design, no novelty for this qualification': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC9987116/', 'Separate earlier opportunistic screening cohort has formal retraction and replacement, excluded': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC12360712/', 'Authors state ethics amendment and analysis outside original registration; this declaration is not novel': 'https://ssrn.com/abstract=7146329', 'Original congress abstract and the derived domestic publication are the public claims audited': 'https://www.medtrib.cn/post/detail/2ebf1654-5820-491e-8762-497a2e188e49'}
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
 "manual_queries":['"10.1016/j.jtho.2022.07.033" "19.1" "3.5" mortality denominator correction erratum PubPeer', '"China Lung Cancer Screening" "19.1%" "3/86" "7/31" case fatality mortality denominator', '"10.1016/j.lungcan.2018.01.003" "74.1%" "48/51" "2/10" erratum denominators', '"10.3779/j.issn.1009-3419.2025.102.43" "20%-31%" NLST NELSON 更正 OR 勘误', '"2025" "NELSON" "20%-31%" 31% 24% 肺癌 筛查 指南 死亡率 勘误', '"10.1016/S2213-2600(21)00560-9" "31%" screening critical commentary', '"韩宝惠" "19.1%" "97.3%" 低剂量 肺癌死亡率 分母 勘误'],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
