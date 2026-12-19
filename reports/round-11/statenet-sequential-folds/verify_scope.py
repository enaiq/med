#!/usr/bin/env python3
"""Recompute StateNet sample cutoff implications and fingerprint-label crosswalk."""
import argparse
from collections import defaultdict
from hashlib import sha256
import io
import itertools
import json
import math
from pathlib import Path
import re
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter

PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC13833375.1/"
REV="9a94474516a37055877e08e9f0d243fc50b2d26b"
GITHUB="https://raw.githubusercontent.com/ZebinWen/Pan-cancer-Cell-Line/"+REV+"/CellLine_Atlas_Part2.R"
FILES={
 "paper":("cell-mp.xml",PMC+"PMC13833375.1.xml",
          "b7c3992f1aaa891585385d7890f65c2b1ff5e43ec9cb28c34b198f47dcf0f24c","study"),
 "supplement":("state-supp.zip",PMC+"qzaf123_supplementary_data.zip",
                "84f628a75c4b95ec262b58533bb62130471f0b7f63adf07da85da45970245f9f","study"),
 "author_r_script":("state/CellLine_Atlas_Part2.R",GITHUB,
                    "d5825e565382517edeb289cd7506e341479dc7e3cd3bcc029ae783efa99cf4fa","study"),
 "parent_registry":("cellosaurus-LNCAP.txt","https://www.cellosaurus.org/CVCL_0395.txt",
                    "207c06c6eeb08279e7f792169807b1a92b580f63e39de18f414265ee63c195be","registry"),
 "clone_registry":("cellosaurus-LNCAP-FGC.txt","https://www.cellosaurus.org/CVCL_1379.txt",
                   "07b992c53acbd5d79d091e23481c94090f4e1c2f453e4db058e0715a18c5c461","registry"),
}
TABLE_SHA="412441fe9803cf0ee7d89ababe8b0f3d0c18aa7b9bfed8b3a06428843ea969fb"

def clean(value):
    return re.sub(r"[^A-Z0-9]+","",str(value).upper())

def read(study,registry):
    f,p={},{}
    for label,(local,url,expected,which) in FILES.items():
        root=study if which=="study" else registry
        if root:raw=(root/local).read_bytes()
        else:
            with urlopen(Request(url,headers={"User-Agent":"Reproducibility audit/1.0"}),timeout=60) as stream:
                raw=stream.read(24*1024*1024 if label=="supplement" else 512*1024)
        check=sha256(raw).hexdigest()
        if which=="study" and check!=expected:
            raise ValueError(f"Hash mismatch: {label}")
        f[label]=raw
        p[label]=dict(url=url,sha256=check,matches_inspected_version=(check==expected))
    return f,p

def extract_text(node):
    return " ".join("".join(node.itertext()).split())

def lineno(code,fragment):
    return next(i for i,l in enumerate(code.splitlines(),1) if fragment in l)

def minimum_below(n_cells,n_groups,min_required):
    if n_cells<n_groups:raise ValueError("Cannot partition into nonempty groups.")
    return max(0,math.ceil((n_groups*min_required-n_cells)/(min_required-1)))

def eligibility(f):
    tree=ET.fromstring(f["paper"])
    methods=next(t for t in tree.iter("p") if "20 scRNA-seq datasets with fewer than 100 cells were removed" in extract_text(t))
    disc=next(t for t in tree.iter("p") if "after removing samples with fewer than 800 cells" in extract_text(t))
    assert "270 scRNA-seq datasets" in extract_text(methods)
    assert "159,372 cells from 245 cell lines" in extract_text(disc)
    code=f["author_r_script"].decode("utf-8")
    block=code[code.index("rm_lowCL <- function"):code.index("get_expr_list <- function")]
    assert "min_num=100" in block and re.search(r"table\(obj\[\[obj[.]ident\]\]\) > 100",block)
    return {
        "discussion_total_cells":159372,"discussion_total_cell_line_labels":245,
        "discussion_threshold_phrase_value":800,"methods_nominal_removed_sets":20,
        "methods_threshold_phrase_value":100,"methods_NMF_data_sets":270,
        "R_lines": {
            "helper_signature":lineno(code,'rm_lowCL <- function(obj, min_num=100, obj.ident="CellLine")'),
            "helper_literal_keep_rule":lineno(code,"target.CLs <- table(obj[[obj.ident]])"),
        },
        "scope_condition":"Arithmetic applies if exactly the final reported 159372 cells partition the named nonempty groups and the 800 rule is interpreted as the final-stage per-group minimum.",
        "final_group_arithmetic": [
            {"grouping":"cell line label","groups":245,"minimum_required_for_800_each":196000,
             "shortfall_from_800_each":196000-159372,"minimum_groups_below_800":minimum_below(159372,245,800)},
            {"grouping":"NMF input dataset if the same final cells partition the 270 datasets","groups":270,
             "minimum_required_for_800_each":216000,
             "shortfall_from_800_each":216000-159372,"minimum_groups_below_800":minimum_below(159372,270,800)},
        ],
    }

def alias_and_scope(f):
    with ZipFile(io.BytesIO(f["supplement"])) as z:
        tabs=z.read("Supplementary Tables.xlsx")
    assert sha256(tabs).hexdigest()==TABLE_SHA
    w=load_workbook(io.BytesIO(tabs),data_only=True,read_only=True)
    meta=w["Cell Line Details"]; fps=w["Cell State Fingerprint"]
    meta_rows=[r for r in enumerate(meta.values,1) if r[0]>=4 and r[1][0] not in (None,"")]
    title=list(fps.iter_rows(min_row=3,max_row=3,values_only=True))[0]
    columns={clean(k):(i+1,str(k)) for i,k in enumerate(title) if i and k not in (None,"")}
    assert len(columns)==245
    identities=defaultdict(list)
    official_index=defaultdict(set)
    for row, rec in meta_rows:
        label=clean(rec[0])
        ids=tuple(str(rec[k]).strip() for k in (2,3,4))
        identities[label].append((row,str(rec[0]),str(rec[1]),ids))
        if label in columns and all(k not in ("NA","","None") for k in ids):
            official_index[ids].add(label)
    dupl={k:sorted(v) for k,v in official_index.items() if len(v)>1}
    assert dupl=={("ACH-000977","SIDM00683","CVCL_1379"):["LNCAP","LNCAPCLONEFGC"]}
    p=f["parent_registry"].decode()
    c=f["clone_registry"].decode()
    assert re.search(r"^ID\s+LNCaP\s*$",p,re.M)
    assert re.search(r"^AC\s+CVCL_0395\s*$",p,re.M)
    assert re.search(r"^ID\s+LNCaP clone FGC\s*$",c,re.M)
    assert re.search(r"^HI\s+CVCL_0395\b",c,re.M)
    assert re.search(r"^DR\s+Cell_Model_Passport; SIDM00683\s*$",c,re.M)
    assert re.search(r"^DR\s+DepMap; ACH-000977\s*$",c,re.M)
    keys=["LNCAP","LNCAPCLONEFGC"]
    fingerprints={k:{} for k in keys}
    records=list(fps.iter_rows(min_row=4,values_only=True))
    for excel_row, r in enumerate(records,4):
        for k in keys:
            col,_=columns[k]
            val=r[col-1]
            if isinstance(val,(float,int)):
                fingerprints[k][excel_row]=(str(r[0]),val)
    assert all(len(v)==21 for v in fingerprints.values())
    assert fingerprints[keys[0]].keys()==fingerprints[keys[1]].keys()
    orig_ids=list(dupl)[0]
    outputs=[]
    for k in keys:
        col,tag=columns[k]
        vals=fingerprints[k]
        best=max(vals,key=lambda r:vals[r][1])
        evidence=[dict(cell_line_label=name,organ=organ,IDs=ids,excel_row=row)
                  for row,name,organ,ids in identities[k] if ids==orig_ids]
        assert len(evidence)==1
        outputs.append({"S3_support":evidence[0],
                        "S6_fingerprint_label_cell":f"{get_column_letter(col)}3","S6_label":tag,
                        "dominant_MP_and_weight":vals[best],
                        "dominant_value_cell":f"{get_column_letter(col)}{best}"})
    x=[a[1] for a in fingerprints[keys[0]].values()]
    y=[a[1] for a in fingerprints[keys[1]].values()]
    coverage=set(columns)&set(identities)
    assert len(coverage)==242
    assert outputs[0]["S3_support"]["excel_row"]==241
    assert outputs[1]["S3_support"]["excel_row"]==239
    return {"S3_sheet":"Cell Line Details","S6_sheet":"Cell State Fingerprint",
            "S3_metadata_rows":len(meta_rows),"S3_distinct_normalized_names":len(identities),
            "all_fingerprint_headers":len(columns),"metadata_match_by_normalized_name":len(coverage),
            "fingerprint_headers_with_complete_ID_triplet_join":len({k for v in official_index.values() for k in v}),
            "possible_header_pairs_in_scope_with_complete_ID_triplets":
                math.comb(len({k for v in official_index.values() for k in v}),2),
            "triple_ID_collision_count":len(dupl),"paired_rows":outputs,
            "cosine_similarity":sum(a*b for a,b in zip(x,y))/math.sqrt(sum(v*v for v in x)*sum(v*v for v in y)),
            "corresponding_components_with_nonidentical_weights":sum(a!=b for a,b in zip(x,y)),
            "external_registry_relation":{"named_parent":"LNCaP","parent_ID":"CVCL_0395",
                                          "named_clone":"LNCaP clone FGC","clone_ID":"CVCL_1379"},
            "own_CL3_label_renaming_line":lineno(f["author_r_script"].decode(),"CL3_f$CellLine[CL3_f$CellLine==\"LNCaP\"] <- \"LNCAP\""),
            "supplement_spreadsheet_sha256":TABLE_SHA}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study-dir",type=Path)
    p.add_argument("--registry-dir",type=Path)
    args=p.parse_args()
    f,provenance=read(args.study_dir,args.registry_dir)
    print(json.dumps({"paper_doi":"10.1093/gpbjnl/qzaf123",
            "source_provenance":provenance,"eligibility_threshold":eligibility(f),
            "cell_line_label_traceability":alias_and_scope(f)},indent=2,ensure_ascii=False))

if __name__=="__main__":main()
