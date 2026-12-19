#!/usr/bin/env python3
"""Reproduce StateNet TCGA cohort-unit and Cox-table checks; print aggregate data only."""
import argparse, concurrent.futures
from collections import Counter, defaultdict
from hashlib import sha256
import io, json, math, re
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from openpyxl import load_workbook

COHORTS=("UCEC","LUSC","KIRC","THCA","STAD","PRAD")
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC13833375.1/"
GDC="https://api.gdc.cancer.gov/projects/TCGA-{}?expand=summary"
XENA="https://tcga.xenahubs.net/data/"
CDR="https://pancanatlas.xenahubs.net/data/"
QUERY="https://raw.githubusercontent.com/ucscXena/xenaPython/master/xenaPython/queries/"
SOURCES={
"paper":("PMC13833375.1.xml","cell-mp.xml","b7c3992f1aaa891585385d7890f65c2b1ff5e43ec9cb28c34b198f47dcf0f24c"),
"supp":("qzaf123_supplementary_data.zip","state-supp.zip","84f628a75c4b95ec262b58533bb62130471f0b7f63adf07da85da45970245f9f"),
"sample_query":("datasetSamples.xq","samples.xq","3c06b24e8e760dcf814630162fd7b277ca4e6ddad3764737790f61e31d416766"),
"field_query":("datasetProbeValues.xq","datasetProbeValues.xq","22ae9267a98f1a957d968fd2de1dc750a9058d310bb1983f999b976023144a9f")}
LEGACY="TCGA.{}.sampleMap/HiSeqV2"
CDR_DATASET="Survival_SupplementalTable_S1_20171025_xena_sp"

def pull(url, body=None):
    headers={"User-Agent":"Academic reproducibility audit/1.0"}
    if body is not None: headers["Content-Type"]="text/plain"
    with urlopen(Request(url,data=body,headers=headers),timeout=60) as r:
        return r.read(30*1024*1024)
def source(key,local):
    rem,file,want=SOURCES[key]
    base=PMC if key in ("paper","supp") else QUERY
    b=(local/file).read_bytes() if local else pull(base+rem)
    if want!=sha256(b).hexdigest():raise ValueError(key+" hash mismatch")
    return b
def xena(url,q,*args):
    args=[json.dumps(a,separators=(" ", " ")) if a is not None else "nil" for a in args]
    return pull(url,("("+q.decode()+"\n "+" ".join(args)+")").encode())
def paper_counts(doc):
    xml=ET.fromstring(doc)
    p=next(p for p in xml.iter("p") if "3210 clinical samples" in "".join(p.itertext()))
    txt=" ".join("".join(p.itertext()).split())
    count={k:int(n) for k,n in re.findall(r"\(([A-Z]{4}); n\s*=\s*(\d+)\)",txt)}
    assert set(count)==set(COHORTS) and sum(count.values())==3210
    return count
def numbers(zip_bytes):
    with ZipFile(io.BytesIO(zip_bytes)) as z: b=z.read("Supplementary Tables.xlsx")
    assert sha256(b).hexdigest()=="412441fe9803cf0ee7d89ababe8b0f3d0c18aa7b9bfed8b3a06428843ea969fb"
    ws=load_workbook(io.BytesIO(b),read_only=True,data_only=True)["Cox Models Results"]
    results=defaultdict(list)
    check=[]
    for i,r in enumerate(ws.values,1):
        if i<4 or r[0] is None:continue
        c,mp,g,p,beta,hr,lo,hi=r
        se=(math.log(hi)-math.log(lo))/(2*1.9599639845400536)
        expected=math.erfc(abs(beta/se)/math.sqrt(2))
        check.append((abs(math.log(hr)-beta),abs((math.log(hi)+math.log(lo))/2-beta),abs(expected-p)))
        results[tuple(r[3:])].append((i,c,mp,g))
    duplicated=[v for v in results.values() if len(v)>1]
    assert all(len({(r[1],r[3]) for r in v})==1 for v in duplicated)
    return {"rows":len(check),"distinct_numeric_five_tuples":len(results),
      "multi_program_same_cancer_gene_duplicate_memberships":len(duplicated),
      "tuple_fields":["p","beta","HR","CI95_lower","CI95_upper"],
      "maximum_error_logHR_beta_interval_center_Wald_p":[max(x) for x in zip(*check)],
      "example_repeat_rows":duplicated[0]}
def ls_summary(ss):
    assert len(ss)==len(set(ss))
    for s in ss: assert re.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-\d{2}",s)
    return {
      "sample_count":len(ss),
      "distinct_case_prefixes":len({s[:12] for s in ss}),
      "sample_code_counts":dict(sorted(Counter(s[13:15] for s in ss).items()))}
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study-dir",type=Path)
    p.add_argument("--cache-dir",type=Path,help="Optional private raw input cache; script emits no specimen IDs.")
    a=p.parse_args()
    sq=source("sample_query",a.cache_dir)
    fq=source("field_query",a.cache_dir)
    counts=paper_counts(source("paper",a.study_dir))
    cx=numbers(source("supp",a.study_dir))
    def one(c):
        if a.cache_dir:
            b=(a.cache_dir/(c+"-gdc.json")).read_bytes()
            sx=(a.cache_dir/(LEGACY.format(c).replace("/","-")+".json")).read_bytes()
            f=(a.cache_dir/(c+"-cdr-os.json")).read_bytes()
        else:
            b=pull(GDC.format(c)); sx=xena(XENA,sq,LEGACY.format(c),None)
            f=xena(CDR,fq,CDR_DATASET,json.loads(sx),["OS","OS.time"])
        n=json.loads(b)["data"]["summary"]["case_count"]
        ss=json.loads(sx)
        before=ls_summary(ss)
        _,(os,days)=json.loads(f)
        assert len(ss)==len(os)==len(days)
        valid=[s for s,v,t in zip(ss,os,days) if v in (0,1) and isinstance(t,(int,float)) and t>0]
        return c,{"paper_clinical_samples":counts[c],"GDC_project_cases":n,
            "paper_samples_minus_project_cases":counts[c]-n,
            "GDC_URL":GDC.format(c),"GDC_response_sha256":sha256(b).hexdigest(),
            "Xena_comparator_matrix":LEGACY.format(c),"Xena_sample_list_response_sha256":sha256(sx).hexdigest(),
            "Xena_all_matrix_columns":before,
            "Xena_comparator_after_joint_CDR_status_and_positive_time_filter":ls_summary(valid),
            "Xena_CDR_response_sha256":sha256(f).hexdigest()}
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        datasets=dict(pool.map(one,COHORTS))
    print(json.dumps({"paper_doi":"10.1093/gpbjnl/qzaf123",
          "paper_reported_total_samples":sum(counts.values()),
          "sum_across_cohorts_of_positive_excess_over_case_count":sum(
               max(0,v["paper_samples_minus_project_cases"]) for v in datasets.values()),
          "case_unit_assumptions":"All reported samples map to cases in their corresponding GDC project at the inspected data snapshot; these are not the observed analyzed risk sets.",
          "Xena_comparator_HiSeqV2_hub":XENA,
          "Xena_comparator_CDR_hub":CDR,"Xena_comparator_CDR_dataset":CDR_DATASET,
          "cohorts":datasets,"Cox_S7_control":cx},indent=2))
if __name__=="__main__":main()
