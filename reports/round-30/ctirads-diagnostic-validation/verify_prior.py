#!/usr/bin/env python3
"""Snapshot bounded public catalogues and DOI metadata for this audit."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.3389/fendo.2022.938961","10.3969/j.issn.1672-0512.2022.02.012","10.1007/s12020-020-02442-x","10.3760/cma.j.cn131148-20210205-00092","10.11855/j.issn.0577-7402.0662.2025.1013","10.3877/cma.j.issn.1672-6448.2023.07.013","10.13406/j.cnki.cyxb.003135","10.3877/cma.j.issn.1672-6448.2025.05.004")
positive="10.3389/fpls.2023.932923"
known={
 "Derivation paper":"https://pubmed.ncbi.nlm.nih.gov/32852733/",
 "Systematic review Figure 2 and Table 3":"https://pmc.ncbi.nlm.nih.gov/articles/PMC9492922/",
 "Fujian validation and 2022 review cited reference 31":"https://doi.org/10.3969/j.issn.1672-0512.2022.02.012",
 "Independent Qi validation and reference 13":"https://doi.org/10.3389/fendo.2021.763897",
 "Editorial correction index for the PLA issue":"https://zh.jfjyxzz.org.cn/zh/issue/2025/12/"
}
catalogues={
 "blacklight_rng":"https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv",
 "observatory_copy":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv",
 "observatory_rng":"https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv",
 "handmer":"https://science.caseyhandmer.com/alzheimers/",
 "evidence_guide":"https://api.evidence.guide/checks/v1/public/identifier-counts?"+
   urlencode([("id","doi:"+k) for k in (positive,)+dois]),
 **{k:"https://api.crossref.org/works/"+quote(k,safe="") for k in dois},
 **{"pubpeer:"+k:"https://pubpeer.com/search?q="+quote(k,safe="") for k in dois[:2]},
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
  '"10.3389/fendo.2022.938961" corrigendum error wrong labels Figure 2 Hu Li Zhou forest plot PubPeer',
  '"10.3969/j.issn.1672-0512.2022.02.012" 勘误 李荣斌 PubPeer',
  '"10.13406/j.cnki.cyxb.003135" 勘误 C-TIRADS 重庆医科大学 编辑',
  '"10.11855/j.issn.0577-7402.0662.2025.1013" 勘误 PubPeer Z 2.397',
  '"10.3877/cma.j.issn.1672-6448.2023.07.013" OR "938961" 勘误 96.43 30.64 甲状腺',
  'enaiq/med initial contents search: C-TIRADS, 02441-y, 中国甲状腺超声恶性危险分层; exclude R16 thyroid active surveillance and prior thyroid image expression cases'
 ],
 "scope":"Public bounded catalogue and journal-version search. PubPeer dynamic HTML or transport errors are listed as unconfirmed coverage. This check concerns exact prior figure/denominator results, not the novelty of known TI-RADS methods."
},ensure_ascii=False,indent=2))
