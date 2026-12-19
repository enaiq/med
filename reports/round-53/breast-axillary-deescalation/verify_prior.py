#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures,argparse
from pathlib import Path
ap=argparse.ArgumentParser(); ap.add_argument("--cache-dir",type=Path); args=ap.parse_args()
cache_names={"blacklight_rng":"blacklight.csv","observatory_copy":"msosupp.csv","observatory_rng":"msorng.csv"}
dois=('10.7659/j.issn.1005-6947.250557', '10.13267/j.cnki.syzlzz.2026.002', '10.20892/j.issn.2095-3941.2022.0085', '10.1245/s10434-026-19342-5', '10.1001/jamaoncol.2023.3759', '10.1056/nejmoa2412063', '10.1056/nejmoa2313487', '10.1200/jco.2026.44.17_suppl.lba503', '10.3877/cma.j.issn.1674-0807.2026.05.001', '10.19401/j.cnki.1007-3639.2025.12.009', '10.1200/jco-25-00099', '10.1016/j.lanepe.2022.100552')
positive="10.3389/fpls.2023.932923"
known={'SOUND late registry, original DDFS, and early enrollment closure disclosed by authors (context only)': 'https://cdn.jamanetwork.com/article-minimal/2809872', 'INSEMA planned/enrolled sets explicitly separated in prior author slides and contemporary Chinese report (positive control)': 'https://m.ioncol.com/weixin/detail.aspx?aid=10516', 'Published independent Chinese comparison separates the SOUND/INSEMA endpoints and SENOMAC follow-ups': 'https://zhrxbzz.cma-cmc.com.cn/CN/10.3877/cma.j.issn.1674-0807.2026.05.001', 'SOAPET actual early stop, short follow-up and plan to publish formal 5y analysis already disclosed as study limitations': 'https://www.researchgate.net/publication/401337755_Omission_of_Axillary_Surgery_in_Patients_with_Negative_Axillary_Evaluation_Integrated_with_LymphPET_A_Prospective_Clinical_Study'}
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
        cached = args.cache_dir is not None and k in cache_names
        if cached:
            b=(args.cache_dir/cache_names[k]).read_bytes()
        else:
            with urlopen(Request(u,headers={"User-Agent":"Mozilla/5.0 open-clinical-evidence-audit/1.0"}),timeout=12) as f:
                b=f.read()
        x={"url":u,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b)}
        if cached: x["snapshot_date_utc"]="2026-12-19"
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
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as pool:
    data=dict(pool.map(lambda k:read(k,catalogues[k]),catalogues))
print(json.dumps({
 "check_date_utc":datetime.now(timezone.utc).date().isoformat(),
 "catalogues_and_doi_metadata":data,
 "prior_and_context_links":known,
 "manual_queries":['"10.7659/j.issn.1005-6947.250557" PubPeer corrigendum 勘误 声明', '"SOUND研究" "1 535" "91.9%" 更正', '"10.13267/j.cnki.syzlzz.2026.002" PubPeer erratum 勘误', '"5 230例" "INSEMA" 1046 4184 中文期刊', '"10.20892/j.issn.2095-3941.2022.0085" PubPeer erratum 更正 SOAPET', '"10.1245/s10434-026-19342-5" PubPeer corrigendum "56.2" "0.7%"', '"SOAPET" "3-year" "0.7%" "99.7%" correction', '"10.1200/JCO.2026.44.17_suppl.LBA503" correction erratum 0.238'],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
