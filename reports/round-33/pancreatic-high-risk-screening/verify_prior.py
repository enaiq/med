#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.21037/hbsn-2024-743","10.14218/CSP.2026.00004","10.3760/cma.j.cn321463-20211223-00768","10.3760/cma.j.cn112152-20200508-00426","10.1159/000477481","10.1073/pnas.1704961114")
positive="10.3389/fpls.2023.932923"
known={
 "Published editorial update explicitly changes recommendations 6, 12, 16, 18–21 and 25": "https://xiahepublishing.com/2835-3315/CSP-2026-00004",
 "Earlier publisher PDF is retained separately and is not treated as a novel concern": "https://publinestorage.blob.core.windows.net/journals/CSP.2026.0(0).0.00004.pdf",
 "Primary article discloses its exact NNS formula; this audit separates formula from verbal estimand": "https://hbsn.amegroups.org/article/view/141026/html",
 "Huashan article already states healthy controls have assay signal, audited here for the consensus citation": "https://doi.org/10.1159/000477481"
}
catalogues={
 "blacklight_rng":"https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv",
 "observatory_copy":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv",
 "observatory_rng":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv",
 "handmer":"https://science.caseyhandmer.com/alzheimers/",
 "evidence_guide":"https://api.evidence.guide/checks/v1/public/identifier-counts?"+
   urlencode([("id","doi:"+k) for k in (positive,)+dois]),
 **{k:"https://api.crossref.org/works/"+quote(k,safe="") for k in dois},
 **{"pubpeer:"+k:"https://pubpeer.com/search?q="+quote(k,safe="") for k in dois[:4]},
}
def read(k,u):
    try:
        with urlopen(Request(u,headers={"User-Agent":"open-clinical-evidence-audit/1.0"}),timeout=22) as f:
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
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
    data=dict(pool.map(lambda k:read(k,catalogues[k]),catalogues))
print(json.dumps({
 "check_date_utc":datetime.now(timezone.utc).date().isoformat(),
 "catalogues_and_doi_metadata":data,
 "prior_and_context_links":known,
 "manual_queries":[
   '"10.21037/hbsn-2024-743" "0.12" "27" six number needed to screen correction PubPeer',
   '"10.14218/CSP.2026.00004" "6.75" pancreatic weight 3.6 kg source correction',
   '"10.14218/CSP.2026.00004" editorial update note corrigendum',
   '"10.3760/cma.j.cn112152-20200508-00426" "78.2%" 勘误 循环 肿瘤 胰腺 癌',
   '"10.1159/000477481" correction retraction "Circulating Tumor Cells"'
 ],
 "scope":"Bounded publisher, DOI and public catalogue records; explicitly published editorial changes and already reported source values are controls."
}, ensure_ascii=False,indent=2))
