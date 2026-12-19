#!/usr/bin/env python3
"""Audit literal public permutation output; no patient records are used or emitted."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path, PurePosixPath
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from openpyxl import load_workbook
from scipy.stats import ttest_ind

PMC="https://pmc-oa-opendata.s3.amazonaws.com"
SOURCES={
 "PMC6231523.1.xml":(PMC+"/PMC6231523.1/PMC6231523.1.xml","e0106a96c9890a4d3eeaacda0c348c3063139191e939ce84e65549fd8f56dd69"),
 "PMC6818181.1.xml":(PMC+"/PMC6818181.1/PMC6818181.1.xml","a1b188ff37f4f9051aaec0acfd69929a6345467804bd131fd811d4b2feb2f64b"),
 "mjy039_supplementary_table_s1.xlsx":(PMC+"/PMC6231523.1/mjy039_supplementary_table_s1.xlsx","8858ad23219001eacd6924ff8afd299210a220f829eb3aca62d9bd857c172edd"),
 "mmc6.xlsx":(PMC+"/PMC6818181.1/mmc6.xlsx","a7b099895004da1fbdb6832b7b52b953d66df16baac5a4ae50ecd2453ec5c2c7"),
 "mmc13.docx":(PMC+"/PMC6818181.1/mmc13.docx","d4db1ac935f154817957406a396b7e0ccb4d06cca02d8ab7d5c4afb676048e95"),
}
W_NS={"ws":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
REL="http://schemas.openxmlformats.org/officeDocument/2006/relationships"
SHEET_NAMES=("CY permutation 1","CY permutation 2","MT permuation test 1","MT permutation test 2")
OBSERVATIONS=("CY model selected genes","MT model selected genes")

def read(k,root,src=SOURCES):
    u,h=src[k]
    if root:
        b=(root/k).read_bytes()
    else:
        with urlopen(Request(u,headers={"User-Agent":"research-reproducibility/1.0"}),timeout=90) as f:
            b=f.read()
    if sha256(b).hexdigest()!=h:
        raise ValueError(f"Source SHA-256 mismatch for {k}")
    return b

def txt(x):
    return " ".join(" ".join(x.itertext()).split())

def table(t):
    return [[txt(c) for c in tr if c.tag in ("td","th")] for tr in t.findall(".//tr")]

def raw_tables(source):
    with ZipFile(BytesIO(source)) as z:
        strings=ET.fromstring(z.read("xl/sharedStrings.xml"))
        strings=["".join(t.text or "" for t in si.findall(".//ws:t",W_NS)) for si in strings]
        wb=ET.fromstring(z.read("xl/workbook.xml"))
        rels={r.attrib["Id"]:r.attrib["Target"] for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        out={}
        for sheet in wb.findall(".//ws:sheet",W_NS):
            name=sheet.attrib["name"]
            if name not in SHEET_NAMES:
                continue
            fn=rels[sheet.attrib[f"{{{REL}}}id"]]
            fn=fn[1:] if fn.startswith("/") else str(PurePosixPath("xl")/fn)
            d=ET.fromstring(z.read(fn))
            els=d.findall(".//ws:sheetData/ws:row/ws:c",W_NS)
            cells={}
            for c in els:
                v=c.find("ws:v",W_NS)
                if v is None:
                    continue
                if c.get("t")=="s":
                    cells[c.attrib["r"]]=("text",strings[int(v.text)])
                else:
                    cells[c.attrib["r"]]=("number",v.text)
            out[name]={"path":fn,"cells":cells,
                       "formula_count":sum(c.find("ws:f",W_NS) is not None for c in els)}
    return out

def count_offset(rows):
    # Numeric comparisons exclude 0 and text NA. Hash-free exact decimal
    # comparisons also retain the workbook's serialized precision at every cell.
    r=[]
    for lag in range(1,len(rows)):
        eq=n=0
        for a,b in zip(rows,rows[lag:]):
            for x,y in zip(a,b):
                if numeric(x) is not None and numeric(y) is not None and numeric(x)!=0 and numeric(y)!=0:
                    n+=1
                    eq+=x==y
        r.append({"lag":lag,"nonzero_paired_cells":n,"exact_nonzero_pairs":eq})
    return r

def numeric(x):
    return float(x[1]) if x and x[0]=="number" else None

def counts(rows):
    return {"n_number":sum(numeric(x) is not None for x in rows),
            "n_literal_zero":sum(numeric(x)==0 for x in rows),
            "n_text_NA":rows.count(("text","NA"))}

def details(cells,names,nrows):
    abc="BCDEFGHIJKLMNO"
    assert all(cells[f"{col}1"]==("text",name) for col,name in zip(abc,names))
    vals={name:[cells.get(f"{col}{r}") for r in range(2,nrows+2)] for col,name in zip(abc,names)}
    rows=list(zip(*vals.values()))
    ar=[x for r in rows for x in r if x and x[0]=="number" and numeric(x)!=0]
    repeat={x:i for x,i in Counter(ar).items() if i>1}
    c={"shape_excluding_index_and_header":[len(rows),len(names)],
       "nonzero_numeric_cells":len(ar),"distinct_nonzero_decimal_values_repeated_anywhere":len(repeat),
       "counts_all":counts([x for row in rows for x in row])}
    if nrows==300:
        blocks={}
        for col,cs in zip(abc,names):
            a,b,d=(vals[cs][off:off+100] for off in (0,100,200))
            flagged=bool(a==b==d)
            blocks[cs]={"Excel_column":col,"complete_repeat":flagged,
                        "pair_matches_0_1__0_2__1_2":[sum(x==y for x,y in zip(j,k))
                                                      for j,k in [(a,b),(a,d),(b,d)]],
                        "nonzero_threefold_cell_positions":sum(x==y==z and numeric(x) is not None and numeric(x)!=0
                                                               for x,y,z in zip(a,b,d)),
                        "first_100_counts":counts(a),"all_300_counts":counts(vals[cs]),
                        "exact_typed_hash_each_100": [sha256(json.dumps(t,separators=(",",":")).encode()).hexdigest()
                                                     for t in (a,b,d)]}
        c["blocks"]=blocks
        c["each_matrix_full_row_match_in_three_pairs"]=[
            sum(x==y for x,y in zip(rows[i:i+100],rows[j:j+100])) for i,j in [(0,100),(0,200),(100,200)]]
        c["exact_nonzero_decimal_duplicate_examples"]={k:[{"coordinate":f"{k}{r}","cell":cells[f"{k}{r}"]}
                                                           for r in (2,102,202)] for k in ("D","E","H")}
        offset=count_offset(rows)
        c["lag_counts_order_lag__nonzero_paired_cells__exact_nonzero_pairs"]=[
            [r["lag"],r["nonzero_paired_cells"],r["exact_nonzero_pairs"]] for r in offset]
        c["most_matching_nonzero_lags"]=sorted(offset,key=lambda t:(-t["exact_nonzero_pairs"],t["lag"]))[:8]
        c["total_repeated_100_row_template_positions"]=sum(100 for d in blocks.values() if d["complete_repeat"])
        c["redundant_positional_cells_if_once"]=2*c["total_repeated_100_row_template_positions"]
        c["nonzero_template_positions"]=sum(d["nonzero_threefold_cell_positions"] for d in blocks.values()
                                               if d["complete_repeat"])
        assert c["total_repeated_100_row_template_positions"]==1200
        assert c["nonzero_template_positions"]==1111
        assert all(d["complete_repeat"]==(i>=2) for i,d in enumerate(blocks.values()))
        assert c["each_matrix_full_row_match_in_three_pairs"]==[0,0,0]
        assert offset[99]["exact_nonzero_pairs"]==2222 and offset[199]["exact_nonzero_pairs"]==1111
    return c,vals

def assay(blobs):
    f=ET.fromstring(blobs["PMC6231523.1.xml"])
    w=ET.fromstring(blobs["PMC6818181.1.xml"])
    t=f.find(".//table-wrap[@id='mjy039TB1']")
    published={v[0]:[s.replace("−","-") for s in v[1:]] for v in table(t) if len(v)==12 and v[0]!="P -value of upregulated proteasome"}
    assert len(published)==14
    old_blob=blobs["mjy039_supplementary_table_s1.xlsx"]
    raw=raw_tables(old_blob)
    source=load_workbook(BytesIO(old_blob),read_only=True,data_only=True)
    names=list(published)
    out, vals={}, {}
    for name,n in zip(SHEET_NAMES,[300,65,200,200]):
        d,vals[name]=details(raw[name]["cells"],names,n)
        d["xl_member"]=raw[name]["path"]
        d["numeric_formula_count"]=raw[name]["formula_count"]
        out[name]=d
    assert all(out[k]["distinct_nonzero_decimal_values_repeated_anywhere"]==0 for k in SHEET_NAMES[1:])
    fit={}
    for name in OBSERVATIONS:
        groups=defaultdict(list)
        for r in source[name].values:
            if r[0] in published and isinstance(r[-1],(int,float)):
                groups[r[0]].append(float(r[-1]))
        fit[name]=groups
    p_cases={}
    def desc(v,p):
        v=sorted(v)
        mean=sum(v)/len(v)
        return {"n_selected_fit_rows":len(v),"min":v[0],"max":v[-1],"mean":round(mean,8),
                "mean_sqrt_R2":round(sum(map(math.sqrt,v))/len(v),8),
                "published_Averaged_R2":p,"published_exceeds_all_selected_values":p>v[-1],
                "published_exceeds_all_selected_values_after_rounding_margin":p-.0005>v[-1]}
    cp={}
    for comp,cases in published.items():
        p_cases[comp]={"CY_protein_damage_up_p_as_printed":cases[0],"CY_permuting_x_p_as_printed":cases[2],
                       "CY_permuting_y_p_as_printed":cases[3],"MT_protein_damage_up_p_as_printed":cases[4],
                       "MT_permuting_x_p_as_printed":cases[6],"MT_permuting_y_p_as_printed":cases[7],
                       "CY_two_sheet_tails":{},"MT_two_sheet_tails":{},
                       "cy_selected":desc(fit[OBSERVATIONS[0]][comp],float(cases[1])),
                       "mt_selected":desc(fit[OBSERVATIONS[1]][comp],float(cases[5]))}
        for k,case,label0 in [(0,1,"CY"),(1,1,"CY"),(2,5,"MT"),(3,5,"MT")]:
            name=SHEET_NAMES[k]
            v=vals[name][comp]
            numeric_values=[numeric(x) for x in v if numeric(x) is not None]
            if name==SHEET_NAMES[0] and out[name]["blocks"][comp]["complete_repeat"]:
                v0=[numeric(x) for x in v[:100] if numeric(x) is not None]
            else:
                v0=numeric_values
            A=float(cases[case])
            def tail(vv):
                N=len(vv); b=sum(x>=A for x in vv)
                return {"n":N,"at_least_reported_average":b,"min":min(vv),"max":max(vv),
                        "raw_b_over_B":round(b/N,8),"add_one":round((b+1)/(N+1),8),
                        **({"upper_95pct_Bernoulli_independent_zero_hits":round(1-.05**(1/N),8)} if b==0 else {})}
            p_cases[comp][label0+"_two_sheet_tails"][name]={"literal_rows":tail(numeric_values),
                   "one_positional_template_when_exact":tail(v0),
                   "one_template_without_numeric_zero":tail([x for x in v0 if x!=0])}
            if name==SHEET_NAMES[0] and out[name]["blocks"][comp]["complete_repeat"]:
                ys=fit[OBSERVATIONS[0]][comp]
                sig=lambda arr:float(f"{ttest_ind(ys,arr,equal_var=False,alternative='greater').pvalue:.9g}")
                cp[comp]={"Welch_one_sided_literal":sig(numeric_values),"Welch_one_sided_one_template":sig(v0),
                          "conditions":{"n_selected":len(ys),"n_literal_null":len(numeric_values),"n_template":len(v0)}}
    assert sum(row["mt_selected"]["published_exceeds_all_selected_values_after_rounding_margin"] for row in p_cases.values())==13
    assert sum(row["cy_selected"]["published_exceeds_all_selected_values"] for row in p_cases.values())==0
    mmc=load_workbook(BytesIO(blobs["mmc6.xlsx"]),read_only=True,data_only=True)
    def compatible(old,new):
        if isinstance(new,str) and new.startswith("<"):
            return float(old)<float(new[1:].strip())
        return math.isclose(float(old),float(new),rel_tol=.004,abs_tol=1e-15)
    upstream={}
    for row in mmc.active.values:
        if row[0] in published:
            c,*rest=row
            cy=published[c][:4]
            upstream[c]=[float(cy[0])==rest[0],float(cy[1])==rest[1],
                         compatible(cy[2],rest[2]),compatible(cy[3],rest[3])]
    citations=[x.attrib["id"] for x in w.findall(".//ref") if "10.1093/jmcb/mjy039" in ET.tostring(x,encoding="unicode")]
    assert len(citations)==1 and len(upstream)==14 and all(all(b) for b in upstream.values())
    W={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with ZipFile(BytesIO(blobs["mmc13.docx"])) as z:
        d=ET.fromstring(z.read("word/document.xml"))
    c13=[["".join(t.text or "" for t in c.findall(".//w:t",W)) for c in row.findall("w:tc",W)]
         for row in d.findall(".//w:tr",W)][1:]
    gp={re.search(r"\(([A-Z]+)\)",row[0]).group(1):[int(v) for v in row[1:]] for row in c13}
    jc={row[0]:[int(v) for v in row[1:]] for row in table(f.find(".//table-wrap[@id='mjy039TB2']")) if row[0] in names}
    assert gp==jc and len(gp)==14
    selected={}
    for row in table(w.find(".//table-wrap[@id='t0005']")):
        m=re.search(r"\(([A-Z]+)\)",row[0])
        if m and m.group(1) in names:
            selected[m.group(1)]=[int(row[1].rstrip("*")),int(row[2])]
    assert len(selected)==14
    def flags(x,y):
        return [int(sum(float(p[i].lstrip("<"))<.005 for p in published.values())) for i in (x,y)]+[
            int(sum(float(p[x].lstrip("<"))<.005 and float(p[y].lstrip("<"))<.005 for p in published.values()))]
    return {"four_null_sheets":out,"per_cancer_reported_and_workbook_numbers":p_cases,
            "Welch_sensitivity_not_authors_method":cp,
            "published_P_under_point005_n_order_x_y_both":{"CY":flags(2,3),"MT":flags(6,7)},
            "downstream_Table_S3_same_results":{"source_reference_ids":citations,
                     "format_columns":["same_numeric_upregulated_proteasome_P","same_numeric_averaged_R2",
                                       "permuting_x_P_same_or_rounded","permuting_y_P_same_or_rounded"],
                     "each_cancer":upstream,
                     "identical_pre_purity_TCGA_counts":gp,
                     "subset_TCGA_counts_GPB_main":selected,
                     "pre_purity_total_tumor_and_control":[sum(a[j] for a in gp.values()) for j in [0,1]],
                     "after_purity_total_tumor_and_control":[sum(a[j] for a in selected.values()) for j in [0,1]]}}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    a=p.parse_args()
    with ThreadPoolExecutor(max_workers=4) as ex:
        b=dict(zip(SOURCES,ex.map(lambda k:read(k,a.source_dir),SOURCES)))
    r={"sources":{f:{"url":u,"sha256":h} for f,(u,h) in SOURCES.items()},**assay(b)}
    print(json.dumps(r,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False))
if __name__=="__main__":main()
