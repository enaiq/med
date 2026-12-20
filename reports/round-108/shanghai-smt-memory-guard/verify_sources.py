#!/usr/bin/env python3
"""Verify publication captures and numeric rows, distinct from original PDF byte checks."""
import argparse
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import re

HERE=Path(__file__).resolve().parent


def norm(s):
    return re.sub(r"\s+"," ",s).strip()


def assert_markers(content, markers):
    s=norm(content)
    for marker in markers:
        assert marker in s, marker


def wang_checks(s,inputs):
    v=inputs["wang"]
    # The publisher extraction emits Table 1 column-major. Select the local
    # complete block, then cross-check the printed MoCA/SMT quantiles.
    t1=s[s.index("表1 参与者的人口学和临床资料"):s.index("F/H/χ ²")]
    for g,n in v["counts"].items():
        tag=g+"（ _n_ ="+str(n)+"）"
        seg=t1[t1.index(tag):]
        group_start=seg.index(tag)+len(tag)
        a,b,c=v["table1_moca_median_q1_q3"][g]
        assert any(line.startswith(f"{a}（{b},{c}）") for line in seg[group_start:].split("\n\n",15)[12:14]),(g,seg[:475])
    mci=t1[t1.index("MCI（ _n_ =139）"):]
    assert "6（5,8）" in mci
    b=s.index("表2 SMT与MoCA固定临界值的临床筛查效能比较")
    e=s.index("2.5 基于年龄与教育水平的分层及交叉分析",b)
    grid=s[b:e]
    tokens=re.findall(r"(?:SMT|MoCA)≤\d+|\d+(?:\.\d+)?%",grid)
    tokens=[f"{Decimal(t[:-1]):.2f}%" if t.endswith("%") else t for t in tokens]
    expected=[]
    for name,row in v["table2"].items():
        tool,_,cutoff=name.split("_")
        expected.append(tool+"≤"+cutoff)
        expected.extend(p+"%" for p in row)
    assert tokens==expected,(tokens,expected)
    rows_total=0
    key=s.index("表3 各年龄组中不同教育水平")
    table3=s[key:s.index("1.0\n\n0.8",key)]
    controls=[]
    lines=[t.strip() for t in table3.splitlines() if t.strip()]
    for i,entry in enumerate(lines):
        hit=re.search(r"(NC|SCD)=(\d+) _vs(?:_\s*\.|\._)(?:\s+MCI=(\d+))?$",entry)
        if hit:
            g, n, m=hit.groups()
            step=1
            if m is None:
                m=lines[i+1].removeprefix("MCI=")
                step=2
            if m.isdigit() and len(lines)>i+step+2:
                se,sp,threshold=lines[i+step:i+step+3]
                controls.append((g,int(n),int(m),float(threshold),float(se),float(sp)))
    for name,val in v["table3_groups"].items():
        for tool in ("MoCA","SMT"):
            for cc,row in zip(("NC","SCD"),val[tool]):
                cut,se,sp,auc=map(float,row)
                expected_tuple=(cc,val[cc],val["MCI"],cut,se,sp)
                assert expected_tuple in controls,expected_tuple
                rows_total+=1
    return {"table1_moca_smt_quartile_cells_checked":4,
            "table2_numeric_fields_checked":20,
            "table3_threshold_and_rate_columns_checked":rows_total,
            "capture_type":"original publisher PDF access via text extraction; file bytes are UTF-8 rendering, not the published PDF"}


def xiao_checks(s,inputs):
    z=inputs["xiao"]
    table4=s[s.index("## Table 4."):s.index("## Table 5.")]
    start=s.index("## Table 5.")
    table5=s[start:s.index("</table>",start)]
    for expected_content,segment in ((z["table4"],table4),(z["table5"],table5)):
        grid=[]
        for line in segment.splitlines():
            a=re.findall(r"\d+\.\d\d%",line)
            if a: grid.append([i[:-1] for i in a])
        assert grid==list(expected_content.values()),(grid,list(expected_content.values()))
    return {"table4_table5_accuracy_fields_checked":24,
            "capture_type":"original publisher PDF pages in text index; file bytes are UTF-8 excerpt, not the published PDF"}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-dir",required=True,type=Path)
    args=parser.parse_args()
    sources=json.loads((HERE/"sources.json").read_text())
    inputs=json.loads((HERE/"inputs.json").read_text())
    out={}
    for rec in sources["assets"]:
        p=args.cache_dir/rec["filename"]
        b=p.read_bytes()
        digest=hashlib.sha256(b).hexdigest()
        assert digest==rec["sha256"],p.name
        row={"sha256":digest,"bytes":len(b)}
        kind=rec["kind"]
        if kind in ("publisher_pdf_text","publisher_pdf_index","published_text_index"):
            text=b.decode()
            for group in rec["marker_groups"]:
                assert_markers(text,group)
            if rec["filename"]=="wang-press-pdf-text.txt":
                row.update(wang_checks(text,inputs))
            if rec["filename"]=="xiao-press-pdf-index.txt":
                row.update(xiao_checks(text,inputs))
            row["checked_field_groups"]=len(rec["marker_groups"])
        elif kind=="crossref":
            d=json.loads(b)["message"]
            assert d["DOI"]==rec["doi"]
            assert d["volume"]=="131" and d.get("article-number",d.get("page"))=="104108"
            row["doi_verified"]=d["DOI"]
        elif kind=="nlm_bioc":
            docs=[d for obj in json.loads(b) for d in obj["documents"]]
            ps=[norm(x["text"]) for d in docs for x in d["passages"] if "text" in x]
            for group in rec["marker_groups"]:
                assert any(all(m in text for m in group) for text in ps),group
            row["checked_primary_passages"]=len(rec["marker_groups"])
        out[p.name]=row
    print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))


if __name__=="__main__":
    main()
