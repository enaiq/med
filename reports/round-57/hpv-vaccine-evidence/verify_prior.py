#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures,argparse
from pathlib import Path
ap=argparse.ArgumentParser(); ap.add_argument("--cache-dir",type=Path); args=ap.parse_args()
cache_names={"blacklight_rng":"blacklight.csv","observatory_copy":"msosupp.csv","observatory_rng":"msorng.csv"}
dois=('10.3760/cma.j.cn432174-20210819-00911', '10.3760/cma.j.cn112338-20210220-00129', '10.12290/xhyxzz.2025-0246', '10.1093/jnci/djz074', '10.1016/s1473-3099(22)00435-2', '10.1016/j.lanwpc.2025.101668')
positive="10.3389/fpls.2023.932923"
known={'Study team and sponsor publicly reported 10-year 87.5 with 6.4–99.7, prior to this audit; this is a positive comparison, not a new finding.': 'https://www.xiameninnovax.com/news/ten-year-efficacy/', 'The two women cohorts and 83% extension retention were explicitly published; they are design facts, not audit discoveries.': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC12396472/'}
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
 "manual_queries":['"10.3760/cma.j.cn432174-20210819-00911" "95.3" 更正 70.7', '"消除子宫颈癌之HPV疫苗应用广东专家共识" "95.3%" 期刊 DOI PubPeer 勘误', '"87.5%" "6.4–9.7" "101668" correction Zhao Cecolin HPV', '"101668" "961" 861 vaccine 136 correction Zhao Lancet 2025', '"NCT01735006" "correction" "10.1093/jnci/djz074" "10.1016/S1473-3099(22)00435-2"', '"预防性人乳头瘤病毒疫苗中国临床应用指南" "66个月" "18~45岁" 2025 PubPeer 勘误'],
 "repository_exact_search_observation":{'repository': 'enaiq/med', 'branch': 'main (default)', 'date_utc': '2026-12-19', 'result_counts': {'10.3760/cma.j.cn432174-20210819-00911': 0, '10.3760/cma.j.cn112338-20210220-00129': 0, '10.12290/xhyxzz.2025-0246': 0, '10.1093/jnci/djz074': 0, '10.1016/s1473-3099(22)00435-2': 0, '10.1016/j.lanwpc.2025.101668': 0, 'NCT01735006': 0}},
 "scope":"Bounded public archive and correction check. Dynamically served and non-indexed discussion are outside these zero-count claims."
}, ensure_ascii=False,indent=2))
