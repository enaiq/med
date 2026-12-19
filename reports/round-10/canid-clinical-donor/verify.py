#!/usr/bin/env python3
"""Verify dissociated specimen/case splits, reference-label provenance and accuracy."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import io
import itertools
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from openpyxl import load_workbook

SOURCES = {
    "published_article": (
        "can.xml", "https://pmc-oa-opendata.s3.amazonaws.com/PMC13222492.1/PMC13222492.1.xml",
        "e9fd5baa08e36aac17229c9be7636653754ddce4950690020ce422e618f58696"),
    "published_supplement": (
        "can-supp.zip", "https://pmc-oa-opendata.s3.amazonaws.com/PMC13222492.1/qzaf122_supplementary_data.zip",
        "59120544598b59465e5bf87251d49ac2d320e3ef0da73c36088e003957927834"),
    "upstream_clinical_case_table": (
        "pilot-data1.xlsx",
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC6160438.1/41467_2018_6485_MOESM4_ESM.xlsx",
        "3189256ded33cb21aff07c7b9ad7fb75dca6eec4062ffd86f96f5ea5db8fe7eb"),
    "upstream_naming_convention": (
        "g4k.xml", "https://pmc-oa-opendata.s3.amazonaws.com/PMC8783930.1/PMC8783930.1.xml",
        "aacff06d38361e741b3e3a6796fc52d33d447efddcde55109d2da365ff848b9d"),
}
SUPPLEMENT_XLSX_SHA = "0626e5f834a178a7f063bec286cd7bf4ecdb10710d13a1c6c74a4ee076933d96"
DISEASES = ("ST", "HM")
ROLE_SHEETS = {"Train": 10, "TestData1": 15, "TestData2": 16, "TestData3": 17, "ClinicalRare": 18}
ABSTAIN = "Below Threshold"
STJUDE = re.compile(r"(SJ[A-Z0-9]*?[A-Z])(\d+)(?:[-_]([A-Z0-9_.-]+))?", re.ASCII)
TARGET = re.compile(r"(?:(?:TARGET[-_])?(?:\d{2,3}[-_]))?([A-Z0-9]{6})(?:[-_][A-Z0-9_.-]+)?", re.ASCII)
ZERO = re.compile(r"(ZCC\d+)[-_][A-Z0-9]+", re.ASCII)

def load_sources(local=None):
    inputs, prov = {}, {}
    for key, (path, url, expected) in SOURCES.items():
        if local:
            raw = (local / path).read_bytes()
        else:
            with urlopen(Request(url, headers={"User-Agent": "Reproducibility audit/1.0"}),
                         timeout=60) as stream:
                raw = stream.read(12 * 1024 * 1024)
        observed = sha256(raw).hexdigest()
        if observed != expected:
            raise ValueError(f"{key} SHA-256 mismatch: {observed}")
        inputs[key] = raw
        prov[key] = {"url": url, "sha256": observed, "size_bytes": len(raw)}
    return inputs, prov

def role_rows(workbook, n):
    ws = workbook[f"Table S{n}"]
    it = ws.iter_rows(min_row=5, values_only=True)
    header = next(it)
    fields = {str(v).strip(): i for i, v in enumerate(header) if v is not None}
    keys = {
        "identifier":"Sample" if n in (17,18) else "SampleName",
        "cohort":"Cohort",
        "dataset":"Dataset",
        "truth":"True Label" if n in (17,18) else "Disease",
        "prediction":"CanID-Prediction",
        "raw_prediction":"OOB-Prediction" if n==10 else "Raw-Prediction",
        "score":"CanID-Score",
        "cutoff":"CanID-Threshold" if n in (17,18) else "Score-Threshold",
    }
    if n in (15,16,17):
        keys["match_witness"]="Match"
    if n in (17,18):
        keys["otter_below_threshold"]="Otter Below Threshold"
        keys["otter_exact_match"]="Otter Correct"
        keys["otter_notes"]="Otter Notes"
    if not all(v in fields for v in keys.values()):
        raise ValueError(f"Unexpected columns in S{n}")
    result=[]
    for excel_row, raw in enumerate(it,6):
        if raw[fields["Dataset"]] not in DISEASES:
            continue
        vals={k:raw[fields[v]] for k,v in keys.items()}
        assert vals["identifier"] and all(vals[k] is not None for k in ("truth","prediction","score","cutoff"))
        vals={k:v.strip() if isinstance(v,str) else v for k,v in vals.items()}
        vals["specimen_key"]=vals["identifier"].upper()
        vals["excel_row"]=excel_row
        vals["sheet"]=f"Table S{n}"
        result.append(vals)
    assert len({r["specimen_key"] for r in result})==len(result)
    return result

def case_key(row, kind="full_case_prefix"):
    s,c = row["specimen_key"],row["cohort"]
    if c in ("SJCloud","ClinicalPilot"):
        m=STJUDE.fullmatch(s)
        if not m:
            raise ValueError("Unexpected St Jude research specimen grammar")
        if kind=="six_digit_cross_disease_sensitivity" and len(m[2])==6:
            return ("StJudeSixDigit",m[2])
        return ("StJudeCase",m[1]+m[2])
    if c=="TARGET":
        m=TARGET.fullmatch(s)
        if not m:
            raise ValueError("Unexpected TARGET specimen grammar")
        return ("TARGETCase",m[1])
    if c=="ZERO":
        m=ZERO.fullmatch(s)
        if not m:
            raise ValueError("Unexpected ZERO specimen grammar")
        return ("ZEROCase",m[1])
    raise ValueError("Unexpected cohort")

def grouping(dataset, kind):
    groups=defaultdict(list)
    for r in dataset:
        groups[case_key(r,kind)].append(r)
    return groups

def summarized_groups(rows_by_partition):
    data={}
    all_raw={k:{r["specimen_key"] for r in z} for k,z in rows_by_partition.items()}
    for kind in ("full_case_prefix","six_digit_cross_disease_sensitivity"):
        grouped={k:grouping(z,kind) for k,z in rows_by_partition.items()}
        data[kind] = {
            "case_counts":{k:len(d) for k,d in grouped.items()},
            "case_counts_with_multiple_samples":{k:sum(len(v)>1 for v in d.values()) for k,d in grouped.items()},
            "pairwise_counts":[
                {"partitions":pair,"literal_shared_specimens":len(all_raw[pair[0]]&all_raw[pair[1]]),
                 "normalized_shared_case_labels":len(grouped[pair[0]].keys()&grouped[pair[1]].keys())}
                for pair in itertools.combinations(grouped,2)
            ]
        }
    return data

def verify_pilot(rows_by_partition, raw):
    tr=grouping(rows_by_partition["Train"],"full_case_prefix")
    te=grouping(rows_by_partition["TestData3"],"full_case_prefix")
    both=tr.keys()&te.keys()
    assert len(both)==2 and all(key[0]=="StJudeCase" for key in both)
    w=load_workbook(io.BytesIO(raw),data_only=True,read_only=True)
    ws=w["1.CASES"]
    rows=ws.iter_rows(values_only=True)
    first=next(rows)
    assert first[0]=="Case" and first[4]=="Tumor Designation"
    authoritative={r[0]:(line,r[4]) for line,r in enumerate(rows,2) if r[0]}
    out=[]
    exclude=set()
    for key in both:
        assert len(tr[key])==len(te[key])==1
        a,b=tr[key][0],te[key][0]
        line,source_spec=authoritative[key[1]]
        assert a["specimen_key"]!=b["specimen_key"]
        assert source_spec==b["identifier"] and source_spec!=a["identifier"]
        assert a["truth"]==b["truth"] and a["truth"]==b["prediction"]
        out.append({
            "dataset":a["dataset"],
            "class_label_as_published":a["truth"],
            "training_source_row":f"{a['sheet']}!B{a['excel_row']}:I{a['excel_row']}",
            "test_source_row":f"{b['sheet']}!B{b['excel_row']}:O{b['excel_row']}",
            "upstream_source_row":f"1.CASES!A{line}:E{line}",
            "authoritative_case_matches_both_prefixes":True,
            "authoritative_tumor_id_equals_test_specimen":True,
            "distinct_full_training_specimen_id":True,
            "training_suffix": STJUDE.fullmatch(a["specimen_key"])[3],
            "test_suffix": STJUDE.fullmatch(b["specimen_key"])[3],
            "canid_prediction_exact_match": b["prediction"]==b["truth"],
            "otter_exact_match": bool(b["otter_exact_match"]),
            "otter_below_threshold": bool(b["otter_below_threshold"]),
            "otter_notes_as_published": b["otter_notes"],
        })
        exclude.add(b["excel_row"])
    return sorted(out,key=lambda v:v["dataset"],reverse=True),exclude

def ratio(k,n):
    return {"numerator":k,"denominator":n,"fraction":str(Fraction(k,n)),
            "percent":round(100*k/n,6)}

def scores(group):
    pred=[r for r in group if r["prediction"]!=ABSTAIN]
    correct=sum(r["truth"]==r["prediction"] for r in pred)
    for r in group:
        assert bool(r["match_witness"]) == (r["truth"]==r["prediction"])
        assert isinstance(r["score"],(float,int)) and isinstance(r["cutoff"],(float,int))
        assert (r["score"]>=r["cutoff"])==(r["prediction"]!=ABSTAIN)
        if r["prediction"]!=ABSTAIN:
            assert r["raw_prediction"]==r["prediction"]
    return {"admitted":len(group),"scored":len(pred),"below_threshold":len(group)-len(pred),
            "correct":correct,"missed_among_scored":len(pred)-correct,
            "accuracy_among_scored":ratio(correct,len(pred)),
            "correct_fraction_of_all_admitted":ratio(correct,len(group)),
            "coverage":ratio(len(pred),len(group))}

def otter_scores(group):
    n_below=sum(bool(r["otter_below_threshold"]) for r in group)
    n_correct=sum(bool(r["otter_exact_match"]) for r in group)
    notes=Counter(r["otter_notes"] for r in group)
    assert notes["No prediction"]==n_below and notes["Match"]==n_correct
    return {"n":len(group),"below_threshold":n_below,"exact":n_correct,
            "nonexact_among_outputs":len(group)-n_below-n_correct,
            "partial_match":notes["Partial match"],"incorrect":notes["Incorrect"]}

def flat(element):
    return " ".join("".join(element.itertext()).split())

def labels_and_claims(inputs,rows):
    tree=ET.fromstring(inputs["published_article"])
    ps=[flat(x) for x in tree.iter("p")]
    assert any("subtype labels curated without the use of RNA-seq data" in txt for txt in ps)
    known=next(txt for txt in ps if "gene expression profiles:" in txt and "were reclassified" in txt)
    phrase=re.search(r"gene expression profiles:\s*([A-Z0-9, ]+)[.]",known)
    if not phrase:raise ValueError("Expression-informed cases not matched in Method text")
    explicitly_relabelled={v.strip() for v in phrase[1].split(",")}
    assert len(explicitly_relabelled)==7
    assert "TALLHOXA" in known and "AMLKMT2A" in known
    coords={}
    for k,recs in rows.items():
        info=[r for r in recs if r["specimen_key"].split("_")[0] in explicitly_relabelled]
        coords[k]={"count":len(info),"rows":[r["excel_row"] for r in info],
                   "published_labels":dict(Counter(r["truth"] for r in info)),
                   "correct_among_scored":sum(r["truth"]==r["prediction"] for r in info),
                   "below_threshold":sum(r["prediction"]==ABSTAIN for r in info)}
    assert coords["Train"]["count"]==7 and coords["Train"]["published_labels"]=={"AMLKMT2A":7}
    assert all(coords[k]["count"]==0 for k in ROLE_SHEETS if k!="Train")
    hm_number=next(txt for txt in ps if "485 predicted and 38 below the threshold" in txt)
    assert "n = 523" in hm_number and "TestData1" in hm_number
    table=next(t for t in tree.iter("table-wrap") if t.attrib.get("id")=="qzaf122-T1")
    header=[flat(x) for x in table.find("./table/thead/tr")]
    rt=[flat(x) for row in table.findall("./table/tbody/tr") if flat(row[0])=="RT" for x in row]
    index=header.index("TGT-S Train")
    assert rt[index]=="6"
    c=Counter(r["cohort"] for r in rows["Train"] if r["truth"]=="RT")
    assert c=={"ZERO":6,"SJCloud":5}
    return {
        "article_abstract_vs_method": {
            "explicitly_expression_informed_records":len(explicitly_relabelled),
            "article_old_label":"TALLHOXA","article_curated_label":"AMLKMT2A",
            "by_partition":coords,
        },
        "HM_TestData1_text_disagreement":{
            "results_paragraph_total":523,"results_paragraph_scored":485,
            "reported_below_threshold":38,"displayed_conditional_accuracy":0.936
        },
        "solid_rhabdoid_source":{
            "article_table_label":header[index],"article_table_value_at_RT_row":int(rt[index]),
            "training_supplement_rows_by_cohort":dict(c)
        }
    }

def verify(inputs):
    with ZipFile(io.BytesIO(inputs["published_supplement"])) as z:
        tables=z.read("Supplementary_Tables.xlsx")
    assert sha256(tables).hexdigest()==SUPPLEMENT_XLSX_SHA
    workbook=load_workbook(io.BytesIO(tables),data_only=True,read_only=True)
    rows={k:role_rows(workbook,n) for k,n in ROLE_SHEETS.items()}
    assert {k:len(v) for k,v in rows.items()}==dict(Train=1769,TestData1=703,TestData2=1032,TestData3=48,ClinicalRare=13)
    naming=flat(ET.fromstring(inputs["upstream_naming_convention"]))
    assert "D1 is first diagnostic sample" in naming and "D2 is second diagnostic sample" in naming
    cohort = summarized_groups(rows)
    shared,witness_rows=verify_pilot(rows,inputs["upstream_clinical_case_table"])
    panel_score={}
    matched_main={}
    tabS3=workbook["Table S3"]
    current_group=None
    for tabrow,x in enumerate(tabS3.iter_rows(min_row=6,max_row=11,values_only=True),6):
        _,group,dataset,total,below,scored,correct,missed,acc,*_=x
        current_group=group or current_group
        matched_main[(current_group,dataset)]=(tabrow,total,below,scored,correct,missed,acc)
    for role in ("TestData1","TestData2","TestData3"):
        panel_score[role]={}
        for dataset in DISEASES:
            group=[r for r in rows[role] if r["dataset"]==dataset]
            ss=scores(group)
            tabrow,*source=matched_main[(role,dataset)]
            assert list(source[:5])==[ss[k] for k in ("admitted","below_threshold","scored","correct","missed_among_scored")]
            assert abs(source[5]-ss["correct"]/ss["scored"])<=.0005
            ss["supplement_s3_coordinate"]=f"Table S3!D{tabrow}:I{tabrow}"
            if role=="TestData3":
                ss["post_hoc_case_exclusion_sensitivity"]=scores([r for r in group if r["excel_row"] not in witness_rows])
                ss["otter_counts_original"]=otter_scores(group)
                ss["otter_counts_post_hoc_case_exclusion"]=otter_scores([r for r in group if r["excel_row"] not in witness_rows])
            panel_score[role][dataset]=ss
    return {
        "sample_role_record_counts": {k:len(v) for k,v in rows.items()},
        "upstream_clinical_dual_source_pseudonymous_case_checks": shared,
        "overlap_scope_denominator": {"shared_cases":len(shared),"verified_test_data3_cases":len(rows["TestData3"]),
                                      "verification_scope":"public research case and specimen fields, no person-name or raw expression retained"},
        "pairwise_label_audit":cohort,
        "outcome_accounting":panel_score,
        "label_and_reporting_claims":labels_and_claims(inputs,rows),
        "spreadsheet_member_sha256":SUPPLEMENT_XLSX_SHA
    }

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    args=p.parse_args()
    inputs,provenance=load_sources(args.source_dir)
    print(json.dumps({"paper_doi":"10.1093/gpbjnl/qzaf122","source_provenance":provenance,**verify(inputs)},
                     ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
