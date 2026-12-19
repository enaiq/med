#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures,argparse
from pathlib import Path
ap=argparse.ArgumentParser(); ap.add_argument("--cache-dir",type=Path); args=ap.parse_args()
cache_names={"blacklight_rng":"blacklight.csv","observatory_copy":"msosupp.csv","observatory_rng":"msorng.csv"}
dois=('10.1038/s41467-020-17316-z', '10.1016/j.annonc.2023.02.010', '10.12354/j.issn.1000-8179.2025.20250754', '10.3760/cma.j.cn112152-20250605-00257', '10.1158/1538-7445.am2024-1266', '10.1200/jco.2022.40.16_suppl.10544')
positive="10.3389/fpls.2023.932923"
known={'PanSeer prior published peer review already discussed confounding, study design and covariates (p.4, pp.9–12); not claimed independently': 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-020-17316-z/MediaObjects/41467_2020_17316_MOESM2_ESM.pdf', 'A 2024 clinician-oriented commentary previously repeated the literal 143 from Results, without independently rebuilding the denominators': 'https://clinomicseurope.com/singlera-technologies-5-panseer-detecting-pan-cancer-signatures-years-before-conventional-diagnosis/', 'Case-control applicability and THUNDER 473+473 are prior documented context, not the new CI/subgroup reconstruction': 'https://www.ncbi.nlm.nih.gov/books/NBK611736/', 'Partial 856-person early conference cut of THUNDER with two thresholds (not used in final independent counts)': 'https://ascopubs.org/doi/abs/10.1200/JCO.2022.40.16_suppl.10544'}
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
 "manual_queries":['PanSeer "0.581" "0.583" "10.1038/s41467-020-17316-z" correction PubPeer', 'PanSeer "143" "191" 2020 Tan Nature Communications source data correction', '"PanSeer" "片段组学" "基于液体活检" 2025 更正', 'THUNDER "75.1%" "71.9%" "51.2%" "71.3%" 10.1016/j.annonc.2023.02.010 corrigendum PubPeer', '"10.12354/j.issn.1000-8179.2025.20250754" PanSeer 更正', '"10.3760/cma.j.cn112152-20250605-00257" PanSeer 勘误'],
 "repository_exact_search_observation":{"repository":"enaiq/med","branch":"main (default)","date_utc":"2026-12-19","result_counts":{'10.1038/s41467-020-17316-z': 0, '10.1016/j.annonc.2023.02.010': 0, '10.12354/j.issn.1000-8179.2025.20250754': 0, '10.3760/cma.j.cn112152-20250605-00257': 0, 'NCT04820868': 0, 'NCT05159544': 0}},
 "scope":"Bounded public archive and correction check. Dynamically served and non-indexed discussion are outside these zero-count claims."
}, ensure_ascii=False,indent=2))
