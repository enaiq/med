"""Create the two compact transcriptions from NLM's published JATS XML; stdlib only."""
import csv
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

def extract(path):
    root=ET.parse(path).getroot()
    assert root.findtext(".//article-id[@pub-id-type='doi']")=="10.1002/alz.12153"
    def readtab(i):
        n=root.find(f".//table-wrap[@id='alz12153-tbl-000{i}']")
        return [[" ".join("".join(c.itertext()).split()) for c in list(r)] for r in n.iter("tr")]
    td=readtab(2)
    groups=["FAD_unknown","FAD_PSEN_APP","SAD","NC"]
    by={r[0]:r[1:] for r in td if len(r)==5}
    rows=[]
    for j,g in enumerate(groups):
        def intro(k):return int(by[k][j].split()[0])
        N=int(by["Group (N)"][j].split()[-1])
        rows.append([g,N]+[intro(i) for i in ("APOE ε2/ε2","APOE ε2/ε3","APOE ε2/ε4","APOE ε3/ε3","APOE ε3/ε4","APOE ε4/ε4","ε4","APOE ε4+")])
    reg=[]
    for row in readtab(3):
        if len(row)!=4: continue
        name=row[0].replace('ε','').strip()
        for g,s in zip(groups[:3],row[1:]):
            s=s.replace('‐','-')
            m=re.fullmatch(r"(\d+\.\d+)\s*\((\d+\.\d+)-(\d+\.\d+)\),\s+P\s*([=<])\s*(\.\d+)",s)
            if m: reg.append([g,name,*m.groups()])
    assert len(rows)==4 and len(reg)==25
    return rows,reg

if __name__=="__main__":
    out=Path(sys.argv[2]) if len(sys.argv)>2 else Path(".")
    rows,reg=extract(Path(sys.argv[1]))
    with (out/"apoe_table2.csv").open("w",encoding="utf-8",newline="") as f:
        csv.writer(f,lineterminator="\n").writerows([["group","n","g22","g23","g24","g33","g34","g44","apoe4_alleles","apoe4_carriers"],*rows])
    with (out/"apoe_table3.csv").open("w",encoding="utf-8",newline="") as f:
        csv.writer(f,lineterminator="\n").writerows([["group","contrast","odds_ratio","lower_95","upper_95","p_operator","p"],*reg])
