#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=('10.1200/jco-25-03009', '10.1016/j.annonc.2025.05.541', '10.3760/cma.j.cn115610-20250402-00133', '10.1056/nejmoa2200075', '10.1038/s41591-025-04030-w', '10.12019/j.issn.1671-5144.2022.05.005', '10.1038/s41591-024-03254-6')
positive="10.3389/fpls.2023.932923"
known={'Explicit prior report of Table 2 mITT denominator and Figure 2B stage-I point sign; omitted from new-claim list': 'https://www.cancerask.com/professionals/trials/find.html', 'JCO adjacent published commentary; clinical adoption and mature survival context': 'https://ascopubs.org/doi/full/10.1200/JCO-26-00369', 'Official ESMO report distinguishes the DYNAMIC-III noninferiority result': 'https://www.esmo.org/insights-by-esmo/all-news/ctdna-guided-adjuvant-chemotherapy-in-colon-cancer-not-ready-for-prime-time'}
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
 "manual_queries":['"10.1200/JCO-25-03009" correction erratum PubPeer Mo FIND "42.3%"', 'FIND ctDNA "42.3%" "68.75%" "32" "33" Mo discrepancy correction 2026', 'FIND ctDNA trial Figure 3 "36%" "36 patients" denominator Mo JCO-25-03009', '"10.3760/cma.j.cn115610-20250402-00133" "93.5" 勘误 DYNAMIC', '"JCO-25-03009" "249 (0)" "141 (108)" FIND "censored" figure3 error', '"NCT05904665" "244 (0)" "140 (104)" FIND recurrence risk set correction', '"10.1200/JCO-25-03009" "13/36" "20/36" lead time OR "29/36" OR "22/32"', 'FIND colorectal Mo "584" "728" "protocol deviations" 2026 Fudan commentary analysis mITT difference', '"NCT05904665" "36" "52" lead time "4 months" "8 months" denominator FIND'],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
