#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.15932/j.0253-9713.2025.06.002","10.3760/cma.j.cn112050-20231115-00166","10.1093/noajnl/vdac123","10.1093/neuonc/noab243","10.1016/j.lanwpc.2023.100715","10.1200/JCO.2015.61.6490","10.1200/JCO-25-01441","10.1016/S0140-6736(26)01804-0")
positive="10.3389/fpls.2023.932923"
known={
 "A 2026 Lancet Department of Error exists for the separate ROAM trial; do not treat its content as part of a new finding":"https://doi.org/10.1016/S0140-6736(26)01998-7",
 "A second published ROAM erratum is registered in Crossref":"https://doi.org/10.1016/S0140-6736(26)02308-1",
 "2014 historical systematic review already published the 3.4–16.7% range; the current work traces where the Chinese text attributed it":"https://doi.org/10.1093/neuonc/nou025",
 "R17 adult glioma, R33 PitNET, and R43 PORT-C lung cancer are distinct lanes":"https://github.com/enaiq/med/tree/main/reports",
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
  '"10.15932/j.0253-9713.2025.06.002" 勘误 OR PubPeer OR 更正',
  '"高级别脑膜瘤新药临床开发" "80%" "1.42" 更正',
  '"10.3760/cma.j.cn112050-20231115-00166" 勘误 OR PubPeer',
  '"10.1093/noajnl/vdac123" "66%" "73%" erratum correction "51%" PubPeer',
  '"NCT01125046" "45%" "51%" "76%" bevacizumab table replication correction',
  '"10.1093/neuonc/noab243" correction "0.294" 80% OR PubPeer',
  '"10.1200/JCO-25-01441" correction toxicity OR PubPeer',
  '"10.1016/j.lanwpc.2023.100715" erratum 25537 meningioma OR PubPeer',
  'Lancet Department of Error 2026 "01804-0" "this correction" "Jenkinson" ROAM 01998-7'
 ],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
