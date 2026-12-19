#!/usr/bin/env python3
"""Check exact eTumorMetastasis archive method wording, released signatures, and test distinction."""
import argparse, hashlib, io, json, math, re, xml.etree.ElementTree as ET
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile
from docx import Document
from scipy.stats import fisher_exact

PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC9402585.1/"
CODE_SHA="258b10b5254bcbbe125ec4a91e73283201878a8d"
GITHUB="https://raw.githubusercontent.com/WangEdwinLab/eTumorMetastasis/"+CODE_SHA+"/Software_code.zip"
FILES={
 "article":(PMC+"PMC9402585.1.xml","etumor.xml","2d043beb8880ff3af1610e00072081bf57d78ec65d22794e593e2d33f6035981"),
 "figure3":(PMC+"gr3.jpg","etu-gr3.jpg","0c77bd8ab923d9b573333551884740160f1da7e5b0a8df3d2ee0bdf5e53c633c"),
 "source_zip":(GITHUB,"etu-code.zip","002753b2cf613f6361fd1474d3e6a83a935a3ee8b00c932950e165e0df15f490"),
 "S6":(PMC+"mmc7.docx","etu-7.docx","537439933150f882a5bfe5dd9ea7d6dfcc1df9d3a4e62243b438a164ea138726"),
 "S10":(PMC+"mmc11.xlsx","etu-11.xlsx","78df918e8a7c5453399a21e4972046bed526d3bab65481fd13c827775802e676"),
 "S10_publisher":("https://ars.els-cdn.com/content/image/1-s2.0-S1672022921000085-mmc11.xlsx","els-etu-s10.xlsx","78df918e8a7c5453399a21e4972046bed526d3bab65481fd13c827775802e676"),
 "S11":(PMC+"mmc12.docx","etu-12.docx","f134b6759e09751cb6ef15ffb1aff0ec7ee6d243d10a092a310eb7690efa65ad")}
def source(k,local):
    u,path,h=FILES[k]
    if local:b=(local/path).read_bytes()
    else:
        with urlopen(Request(u,headers={"User-Agent":"Academic reproducibility audit/1.0"}),timeout=30) as stream:b=stream.read(4*1024*1024)
    a=hashlib.sha256(b).hexdigest()
    if a!=h:raise ValueError("Version mismatch "+k)
    return b
def ln(text,needle):
    hits=[i for i,l in enumerate(text.splitlines(),1) if needle in l]
    if len(hits)!=1:raise ValueError((needle,hits))
    return hits[0]
def doc(b):
    return Document(io.BytesIO(b))
def word(sec):
    return " ".join("".join(sec.itertext()).split())
def compare_time(g1,g2):
    magnitude=0.0
    variance=0.0
    for t in sorted({x for x,e in g1+g2 if e}):
        a=sum(t0>=t for t0,_ in g1)
        b=sum(t0>=t for t0,_ in g2)
        e=sum(t0==t and d for t0,d in g1)
        f=sum(t0==t and d for t0,d in g2)
        z=e+f; n=a+b
        magnitude+=e-z*a/n
        if n>1:variance+=a*b*z*(n-z)/(n*n*(n-1))
    return math.erfc(abs(magnitude)/math.sqrt(2*variance))
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache-dir",type=Path)
    local=p.parse_args().cache_dir
    data={k:source(k,local) for k in FILES}
    tree=ET.fromstring(data["article"])
    sec=next(s for s in tree.iter("sec") if word(s.find("title"))=="Identification of the NOG signatures")
    t=word(sec)
    assert "log-rank test, P < 0.05" in t and "more than 80%" in t
    fig=next(s for s in tree.iter("fig") if s.findtext("label")=="Figure 3")
    cap=word(fig.find("caption"))
    assert all(x in cap for x in ("M = 18","LN = 9","HN = 15"))
    s3=doc(data["S11"]).tables[0]
    source_s11=[j for j,row in enumerate(s3.rows,1) if row.cells[2].text.strip()=="Cell Proliferation 3"]
    assert len(source_s11)==3
    assert data["S10"]==data["S10_publisher"]
    z=ZipFile(io.BytesIO(data["S10"]))
    sheet=ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    ns={"m":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    dim=sheet.find("m:dimension",ns).get("ref")
    headers=sheet.find('m:sheetData/m:row[@r="3"]',ns)
    assert len([n for n in headers if n.find("m:v",ns) is not None])==17 and dim.endswith("Q35")
    z=ZipFile(io.BytesIO(data["source_zip"]))
    name="Software_code/MSS_modify.r"
    rcode=z.read(name)
    text=rcode.decode()
    guide=doc(z.read("Software_code/Guide.docx"))
    assert any("MSS_modify.r for identifying gene signatures using netProfiles" in q.text for q in guide.paragraphs)
    line_details={"threshold_line":ln(text,"minPvl    ="),"Fisher_on_label_crosstab_line":ln(text,"format(fisher.test"),
                  "threshold_comparison_line":ln(text,"if ( PValues[row,dsId] <= minPvl"),
                  "resampling_coverage_line":ln(text,"psdSets    =")}
    assert "0.005" in text.splitlines()[line_details["threshold_line"]-1]
    Rfiles=sorted(q.filename for q in z.infolist() if re.fullmatch(r"Software_code/[^/]+[.]r",q.filename,re.I))
    assert Rfiles==["Software_code/MSS_modify.r","Software_code/Network_propagation.r"]
    e=[(i,1) for i in range(1,12)]+[(200,0)]
    l=[(i+100,1) for i in range(1,12)]+[(200,0)]
    neutral=compare_time(e,e)
    print(json.dumps({
       "doi":"10.1016/j.gpb.2020.06.009",
       "verification_sources":{k:{"url":v[0],"sha256":v[2]} for k,v in FILES.items()},
       "figure3_explicit_vote_parameters":{"num_signatures":18,"relapse_free_votes_for_low":9,"recurrence_votes_for_high":15},
       "PMC_and_original_publisher_S10_byte_identical":True,
       "S10_xlsx_worksheet_dimension":dim,"S10_gene_signature_columns":17,
       "S11_cell_proliferation3_rows_1_based_including_two_header_rows":source_s11,
       "article_methods_resample_screen":{"test":"time-to-event log-rank","threshold":0.05,"fraction_comparison":"more than 80%"},
       "linked_repository_release":{"commit":CODE_SHA,"R_scripts":Rfiles,
          "MSS_script_name":name,"MSS_script_sha256":hashlib.sha256(rcode).hexdigest(),
          "MSS_listed_test":"Fisher on 2x2 group-count table","MSS_listed_threshold":0.005,
          "MSS_implementation_line_numbers":line_details},
       "synthetic_test_non_equivalence_control":{
          "each_group_event_count":11,"each_group_censored_count":1,
          "Fisher_p_value_with_either_time_layout":fisher_exact([[11,1],[11,1]]).pvalue,
          "logrank_p_value_same_times_both_groups":neutral,
          "logrank_p_value_one_groups_events_shifted_100_units":compare_time(e,l),
          "times_are_synthetic": True}
    },indent=2))
if __name__=="__main__":main()
