#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=('10.1016/s2213-2600(23)00382-x', '10.1016/s0140-6736(21)02333-3', '10.1056/nejmoa2212083', '10.1016/j.jtcvs.2023.07.008', '10.12354/j.issn.1000-8179.2023.20230037', '10.3760/cma.j.cn112137-20230510-00767', '10.3760/cma.j.cn112152-20240510-00189', '10.3779/j.issn.1009-3419.2022.102.50', '10.19401/j.cnki.1007-3639.2024.04.001', '10.1093/jjco/hyp156')
positive="10.3389/fpls.2023.932923"
known={'2026 clinical application gap article, discussing trial inclusions rather than the exact new figure counts': 'https://www.thelancet.com/journals/lanres/article/PIIS2213-2600(26)00022-6/fulltext', 'Existing study methods and differences in nodal evaluation': 'https://doi.org/10.3389/fonc.2026.1986814', 'Published decade follow-up is openly available and not itself a new finding': 'https://www.aats.org/resources/long-term-outcomes-of-segmente-10304', 'Same journal editorial points to the pure-solid analysis, recognized pre-existing background': 'https://www.sciencedirect.com/science/article/abs/pii/S221326002300382X', 'CCTG’s earlier WCLC operating estimates are openly reported and used as a version comparison': 'https://ctg.queensu.ca/bulletin/cctg-brc5-abstract-presented-world-conference-lung-cancer', 'JTCVS post-hoc published 2025 corrigendum affects Table 1 Nodes sampled label only': 'https://doi.org/10.1016/j.jtcvs.2024.12.011'}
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
 "manual_queries":['"10.1016/S2213-2600(23)00382-X" correction erratum corrigendum PubPeer Hattori "34" "52"', '"JCOG0802" Hattori RFS "67" "69" "34" "52" figure correction', '"JCOG0802" "4(4.4)" "locoregional" Hattori supplement correction', '"10.12354/j.issn.1000-8179.2023.20230037" "倾向匹配" 更正 OR 勘误', '"10.19401/j.cnki.1007-3639.2024.04.001" "无复发生存率" "63.6" 勘误', '"CALGB140503" "无复发生存率" "63.6%" "64.1%" 国内 指南 勘误', '"JCOG0802" "83.0%" "83.6%" "方文涛" 14049 更正', '"CALGB 140503" "63.9%" "64.3%" "0.999" Altorki IASLC 2022 PL03.06'],
 "scope":"Bounded public archive and correction check. No absence claim for dynamically served or non-indexed discussion."
}, ensure_ascii=False,indent=2))
