#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures,argparse
from pathlib import Path
ap=argparse.ArgumentParser(); ap.add_argument("--cache-dir",type=Path); args=ap.parse_args()
cache_names={"blacklight_rng":"blacklight.csv","observatory_copy":"msosupp.csv","observatory_rng":"msorng.csv"}
dois=('10.1200/jco.22.00298', '10.1001/jamaoncol.2024.1930', '10.3760/cma.j.cn321463-20211223-00768', '10.14218/csp.2026.00004', '10.1200/jco.22.00194', '10.1200/jco.22.01287')
positive="10.3389/fpls.2023.932923"
known={'JAMA Oncology 2024 known correction: byline only.': 'https://jamanetwork.com/journals/jamaoncology/fullarticle/2823550', 'The Chinese consensus currently acknowledges narrowing of eight numbered recommendations; staged earlier PDF and corrected official issue are treated as prior public disclosure, not a new discovery.': 'https://www.xiahepublishing.com/2835-3315/CSP-2026-00004', 'Existing clinical interpretation and survival methodological caveats in source-country review; separate from new findings about numerical and cohort-label correspondence.': 'https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2026.1993861/full'}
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
 "manual_queries":['"10.1200/JCO.22.00298" "160 person-years" 9.8 erratum correction', '"10.1200/JCO.22.00298" "familial-risk" "BRCA1" "3.84" correction', '"10.1001/jamaoncol.2024.4287" error 31 38.5 stage', '"4462" "5.15" 胰腺癌 CAPS-5 期刊 中国', 'Klatte 2189 person-years 31 second primary 5 10.1200/JCO.22.00194 change', '"CSP.2026.00004" correction narrowed recommendations update', '"10.3760/cma.j.cn321463-20211223-00768" 10倍 勘误'],
 "repository_exact_search_observation":{'repository': 'enaiq/med', 'branch': 'main (default)', 'date_utc': '2026-12-19', 'result_counts': {'10.1200/jco.22.00298': 0, '10.1001/jamaoncol.2024.1930': 0, '10.3760/cma.j.cn321463-20211223-00768': 0, '10.14218/csp.2026.00004': 0, '10.1200/jco.22.00194': 0, '10.1200/jco.22.01287': 0, 'NCT02000089': 0}},
 "scope":"Bounded public archive and correction check. Dynamically served and non-indexed discussion are outside these zero-count claims."
}, ensure_ascii=False,indent=2))
