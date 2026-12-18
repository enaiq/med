#!/usr/bin/env python3
"""Reproduce the audit offline, or re-extract the selected cells from primary sources.
Usage: python verify.py [--source-dir DIR | --refetch]
Standard library only. Outputs JSON on stdout; records input hashes on stderr.
"""
import argparse
from hashlib import sha256
import html
import json
from pathlib import Path
import re
import sys
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
HERE=Path(__file__).resolve().parent
SOURCES={
    "wang2024.html":"https://www.qk.sjtu.edu.cn/jdcp/CN/abstract/abstract48583.shtml",
    "zhi2025primary.xml":"https://pmc-oa-opendata.s3.amazonaws.com/PMC12336476.1/PMC12336476.1.xml",
    "yang2024primary.xml":"https://pmc-oa-opendata.s3.amazonaws.com/PMC11567818.1/PMC11567818.1.xml"
}
def norm(s):
    return " ".join(s.split())
def text(node):
    return norm(" ".join(node.itertext()))
def triple(s):
    s="".join(s.split()).replace("to",";")
    v=re.findall(r"\d+(?:\.\d+)?",s)
    if len(v)!=3:raise ValueError(s)
    return [float(a) if "." in a else int(a) for a in v]
def htmltable(blob, n):
    # The publisher directly tags the relevant table in the HTML by its Chinese table number.
    m=re.search(r"<b>\s*表"+str(n)+r"\s*</b>.*?<table\b[^>]*>(.*?)</table>",blob,re.S|re.I)
    if m is None:raise ValueError(f"missing publisher table {n}")
    rows=[]
    for row in re.findall(r"<tr\b[^>]*>(.*?)</tr>",m[1],re.S|re.I):
        rows.append([norm(html.unescape(re.sub(r"<[^>]+>","",c))) for c in re.findall(r"<t[hd]\b[^>]*>(.*?)</t[hd]>",row,re.I|re.S)])
    return rows
def jtab(root,tab):
    w=root.find(".//table-wrap[@id='%s']"%tab)
    return [[text(c) for c in row] for row in w.findall(".//tbody/tr")]
def select(rows,lab):
    xs=[r for r in rows if r[0]==lab]
    if len(xs)!=1:raise ValueError((lab,len(xs)))
    return xs[0]
def after(rows,heading,subrow):
    i=next(i for i,r in enumerate(rows) if r[0]==heading)
    r=next(r for r in rows[i+1:] if r[0]==subrow)
    return r
def extract(bs):
    china=bs["wang2024.html"].decode("utf-8")
    en=ET.fromstring(bs["zhi2025primary.xml"])
    other=ET.fromstring(bs["yang2024primary.xml"])
    zh={n:htmltable(china,n) for n in [1,4,7]}
    assert 'Death toll' in zh[1][0][1] and 'ASP' in zh[4][0][3] and 'DALY rate' in zh[7][0][2]
    jt={n:jtab(en,"T"+str(n)) for n in [1,3,4,5]}
    yt=jtab(other,"alz14254-tbl-0001")
    out={}
    for src,cells in [
        ("Wang2024.T1", [("deaths_total", select(zh[1],"Total")[1])]),
        ("Wang2024.T4", [("prevalence_ASR_total", select(zh[4],"Total")[3])]),
        ("Wang2024.T7", [("DALY_total",select(zh[7],"Total")[1]),("DALY_crude_rate_total",select(zh[7],"Total")[2])]),
        ("Zhi2025.T1",[("prevalence_ASR_total",select(jt[1],"Total")[3])]),
        ("Zhi2025.T3",[("deaths_"+s.lower(),select(jt[3],s)[1]) for s in ("Male","Female","Total")]),
        ("Zhi2025.T4",[("DALY_total",select(jt[4],"Total")[1]),("DALY_crude_rate_total",select(jt[4],"Total")[2])]),
        ("Zhi2025.T5",[("prevalence_ASR_total",after(jt[5],"Prevalence","Age-standardised rate (/100 000)")[2]),("deaths_total",after(jt[5],"Deaths","Cases")[2]),("DALY_total",after(jt[5],"DALY","Person-years")[2])]),
        ("Yang2024.T1",[("DALY_total_thousands",after(yt,"DALYs","Total")[2]),("prevalence_ASR_total",after(yt,"Prevalence","Total")[5])]),
    ]:
        out[src]={key:triple(value) for key,value in cells}
    return out
def calc(c):
    a=c["Zhi2025.T4"]["DALY_total"]; b=c["Zhi2025.T4"]["DALY_crude_rate_total"]
    p=a[0]*1e5/b[0]
    # Nearest whole person-year for number and nearest 0.1/100,000 for rate.
    intervals=[[round((d-.5)*1e5/(r+.05),1),round((d+.5)*1e5/(r-.05),1)] for d,r in zip(a,b)]
    bounds=[round(d*1e5/r,1) for d,r in zip(a,b)]
    s1=c["Zhi2025.T1"]["prevalence_ASR_total"];s5=c["Zhi2025.T5"]["prevalence_ASR_total"]
    m=c["Zhi2025.T3"]["deaths_male"][0]; f=c["Zhi2025.T3"]["deaths_female"][0]
    d3=c["Zhi2025.T3"]["deaths_total"][0];d5=c["Zhi2025.T5"]["deaths_total"][0]
    return {
        "upper_ASR_contrast":{"T1":s1[2],"T5":s5[2],"difference_per_100000":round(s5[2]-s1[2],1),"ratio":round(s5[2]/s1[2],6)},
        "DALY_same_cells":{"count_T4_equals_T5":a==c["Zhi2025.T5"]["DALY_total"],"CN2024_T7_equals_EN2025_T4":c["Wang2024.T7"]==c["Zhi2025.T4"]},
        "implied_populations_point_lower_upper":bounds,
        "rounding_bounds_for_each_implied_population_point_lower_upper":intervals,
        "minimum_maximum_population_for_paired_draws_using_lower_quantiles":intervals[1][0],
        "conditional_DALY_lower_at_point_implied_population":round(p*b[1]/1e5,1),
        "printed_lower_minus_conditional_lower_person_years":round(a[1]-p*b[1]/1e5,1),
        "mortality":{"T3_sex_sum":m+f,"T3_total":d3,"T5_total":d5,"difference":d3-d5},
        "other_analysis_Yang_DALYs_thousands":c["Yang2024.T1"]["DALY_total_thousands"]
    }
def main():
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group()
    group.add_argument("--source-dir",type=Path);group.add_argument("--refetch",action="store_true")
    args=p.parse_args();cells=json.loads((HERE/"cells.json").read_text())
    if args.source_dir or args.refetch:
        blobs={}
        for filename,url in SOURCES.items():
            if args.source_dir:data=(args.source_dir/filename).read_bytes()
            else:
                with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0 (academic source verification)"}),timeout=60) as r:data=r.read()
            blobs[filename]=data;print(filename,sha256(data).hexdigest(),file=sys.stderr)
        obtained=extract(blobs)
        if obtained!=cells:raise SystemExit("Published cells differ; inspect source/version before inference.")
    print(json.dumps(calc(cells),ensure_ascii=False,indent=2))
if __name__=="__main__":main()
