#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=('10.1056/nejmoa2506267', '10.1200/jco.2025.43.17_suppl.lba5501', '10.1136/ijgc-2020-001857', '10.1016/j.ejca.2021.02.009', '10.3389/fonc.2020.621518', '10.3389/fsurg.2020.00031', '10.1136/gocm-2026-000439', '10.1016/j.ijgc.2025.101895')
positive="10.3389/fpls.2023.932923"
known={'SENTICOL-2 randomized morbidity comparison was publicly published in 2021, rather than itself a new result': 'https://pubmed.ncbi.nlm.nih.gov/33773275/', '2025 ASCO clinical summary previously printed the matching oral DFS and disease-specific numbers': 'https://dailynews.ascopubs.org/do/slnb-alone-noninferior-slnb-pelvic-lymphadenectomy-early-stage-cervical-cancer', '2026 meta-analysis previously distinguished the eligible negative-frozen-section population and addressed exploratory surgical approach; those cautions are context': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC13858750/', 'Chinese-hosted GOCM commentary knew SENTICOL-II and distinguished three-year DFS noninferiority': 'https://gocm.bmj.com/content/6/1/e000439'}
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
        with urlopen(Request(u,headers={"User-Agent":"Mozilla/5.0 open-clinical-evidence-audit/1.0"}),timeout=20) as f:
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
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
    data=dict(pool.map(lambda k:read(k,catalogues[k]),catalogues))
print(json.dumps({
 "check_date_utc":datetime.now(timezone.utc).date().isoformat(),
 "catalogues_and_doi_metadata":data,
 "prior_and_context_links":known,
 "manual_queries":['"NEJMoa2506267" PubPeer erratum correction "100.0%" "99.2%" PHENIX', '"PHENIX" "838" "96.8%" "94.5%" "0.41" FIGO 2018 cervical correction', '"PHENIX" "74.3%" "0.59" "0.47" 2025 ASCO protocol differences', '"全球首个" "PHENIX" "SENTICOL" 宫颈 淋巴结 批评 勘误', '"PHENIX" "0.21" "99.2%" "0.37" 宫颈 96.9 论文 和 摘要', '"JCO.2025.43.17_suppl.LBA5501" correction LBA5501 abstract oral CSS 100 99.2', '"PHENIX" "370" "99.2" "3" cancer-specific surgery risk frozen node recurrences', '"10.1016/j.ijgc.2025.101895" correction 0.41 Cervical cancer PHENIX'],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
