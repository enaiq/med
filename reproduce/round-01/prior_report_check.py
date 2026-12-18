#!/usr/bin/env python3
"""Repeat a bounded, public prior-report search; results are not proof of world priority."""
import csv, hashlib, html, io, json, re
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import unquote
from urllib.request import Request, urlopen

# IDs and titles from Europe PMC; DOI, PMCID and normalized title checked separately.
papers = [
 ("MIST","10.20892/j.issn.2095-3941.2020.0758","PMC9500221","Development and evaluation of the screening performance of a low-cost high-risk screening strategy for breast cancer"),
 ("MoCA","10.3969/j.issn.1002-0829.2013.05.005","PMC4054575","Using the Montreal Cognitive Assessment Scale to screen for dementia in Chinese patients with Parkinson's Disease"),
 ("MuMo","10.1038/s41392-024-01932-y","PMC11345439","Predicting gastric cancer response to anti-HER2 therapy or anti-HER2 combined immunotherapy based on multi-modal data"),
 ("NPC","10.5732/cjc.012.10252","PMC3845539","Clinical findings and imaging features of 67 nasopharyngeal carcinoma patients with postradiation nasopharyngeal necrosis"),
 ("CLL","10.1038/s41392-026-02818-x","PMC13334029","Orelabrutinib versus chemoimmunotherapy in treatment-naïve chronic lymphocytic leukemia/small lymphocytic lymphoma: a randomized, phase 3 trial"),
]
pages={
 "Blacklight-CSV":"https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv",
 "Handmer":"https://science.caseyhandmer.com/alzheimers/",
}
pre="https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/"
for n in ["europepmc-rng","europepmc-supplementary-files-scan","authors-with-retractions-scan","misc-within-paper-image-scans","forensic-metascience-ai-toolkit-issues","misc-ai-audits"]:
 pages["MO-"+n]=pre+n
def norm(s):
 return "".join(ch for ch in s.casefold() if ch.isalnum())
def scan(k):
 url=pages[k]
 with urlopen(Request(url,headers={"User-Agent":"AggregateLiteratureCheck/1.0"}),timeout=30) as f:
  raw=f.read()
 h=html.unescape(unquote(raw.decode("utf-8"))).casefold()
 ns=norm(re.sub(r"<[^>]+>"," ",h)) 
 hits={}
 for name,doi,pmcid,title in papers:
  flags=[tag for tag,match in (("DOI",doi in h),("PMCID",pmcid.casefold() in h),("title",norm(title) in ns)) if match]
  if flags:hits[name]=flags
 row=dict(source=k,url=url,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),hits=hits)
 if k=="Blacklight-CSV":
  rows=list(csv.DictReader(io.StringIO(raw.decode())))
  row["rows"]=len(rows);row["control_found"]="10.1371/journal.pone.0344573" in h
  if "paper_link" not in rows[0] or not row["control_found"]:raise ValueError("Blacklight schema or control changed")
 elif k=="Handmer":
  if "alzheimer" not in h or len(h)<50000:raise ValueError("Handmer content missing")
 elif "scaling forensic metascience" not in h and "metascience observatory" not in h:raise ValueError("project content missing")
 return row
if __name__=="__main__":
 for row in ThreadPoolExecutor(3).map(scan,pages):
  print(json.dumps(row,ensure_ascii=False))
