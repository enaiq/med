#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=('10.3877/cma.j.issn.2095-3224.2025.04.001', '10.1056/nejmoa2201445', '10.1056/nejmoa2404512', '10.1038/s41591-020-0805-8', '10.1016/s2468-1253(22)00439-3', '10.1016/j.ccell.2025.09.004', '10.1016/s1470-2045(24)00203-1', '10.1016/j.annonc.2026.10.1280')
positive="10.3389/fpls.2023.932923"
known={'FDA press lower limit 27 compared with correct 37 explicitly flagged before this audit; context only': 'https://www.drozdogan.com/en/fda-approval-for-dostarlimab-locally-advanced-rectal-cancer-surgery-radiotherapy-and-chemotherapy-may-not-be-necessary/', 'Prior critique suspects this CI; prints both other percentages without recalculating their denominators': 'https://apexaiinstitute.org/en/research/critiques/dostarlimab-dmmr-rectal-organ-preservation', 'Confirmed official early ASCO abstract 41 and oral 42 distinction given by MSK; correct source control': 'https://www.mskcc.org/news/top-cancer-treatment-advances-at-msk-in-2024'}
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
 "manual_queries":['"结直肠癌免疫治疗专家共识（2025版）" "60%" 结肠 直肠 更正 NICHE PuBPeer', '"10.3877/cma.j.issn.2095-3224.2025.04.001" 勘误 47.7 NICHE 结肠', '"结直肠癌免疫治疗专家共识" "pCR高达60%" "28.9" 直肠', '"NEOCAP" "35–68" incorrect typo confidence correction OR corrigendum OR error 28/52', '"AZUR-1" "27%–56%" error typo "37%–56%" 54 PubPeer', '"AZUR-1" "44 (38%)" "38 (33%)" error denominator "27%" FDA', '"(NCT05723562)" "44" "(38%)" "AZUR-1" denominator 154 116 flagged', '"10.1016/j.annonc.2026.10.1280" 53 48 kappa 110 cCR denominator Published correction'],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
