#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=('10.12354/j.issn.1000-8179.2025.20250754', '10.1038/s41467-020-17316-z', '10.1038/s41591-025-03735-2', '10.1200/jco.2022.40.16_suppl.3034', '10.1126/science.aar3247', '10.1126/science.abb9601', '10.1038/s41467-022-35320-3')
positive="10.3389/fpls.2023.932923"
known={'Review file already discussed possible confounding, read depth and classifier scope, explicitly not presented as new': 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-020-17316-z/MediaObjects/41467_2020_17316_MOESM2_ESM.pdf', 'Cancer 2022 already discussed PanSeer as retrospective proof of concept, separate from clinical utility': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC11296691/', '2022 tumor fraction paper explicitly reanalyzed public PanSeer data on different splits': 'https://www.nature.com/articles/s41467-022-35320-3', '2025 review already corrected Jinling stage I sensitivity 62.5→47.6; excluded from new findings': 'https://www.nature.com/articles/s41571-025-01033-x', 'Earlier round-18 CCGA3 and ovary audit constitutes a different submission and is excluded': 'https://github.com/enaiq/med/tree/main/reports/round-18'}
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
 "manual_queries":['"10.19538/j.cjps.issn1005-2208.2025.11.01" CAPP2 勘误 OR PubPeer OR 更正', '"10.3877/cma.j.issn.2095-3224.2024.01.006" CAPP2 18/427 更正 OR PubPeer', '"林奇综合征相关子宫内膜癌研究进展" 张群 阿司匹林 50% 勘误 更正', '"10.11735/j.issn.1671-170X.2025.01.B001" CAPP2 其他肿瘤 PubPeer OR 更正', '"10.1016/S0140-6736(20)30366-4" CAPP2 "all primary cancer" "0.58" correction PubPeer', '"CAPP2" "older than 25" "older than 45" "21.5" appendix correction PubPeer'],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
