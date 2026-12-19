#!/usr/bin/env python3
"""Optional independent backcheck of downloaded PDF and JATS. Requires pdftotext."""
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from xml.etree import ElementTree as E

here=Path(__file__).parent
m=json.loads((here/"sources.json").read_text(encoding="utf-8"))
source={p.get("artifact"):p for p in m["source_catalog"]}

def normalized(t):
    t=t.replace("−","-").replace("–","-").replace("\u00ad","").replace("‑","-").replace("·",".")
    return re.sub(r"\s+","",t)

def pdf(d,f,first,last,expected):
    p=subprocess.check_output(["pdftotext","-layout","-f",str(first),"-l",str(last),d/f,"-"],text=True)
    clean=normalized(p)
    for x in expected:
        assert normalized(x) in clean,(f,x)

def main():
    assert len(sys.argv)==2, "Usage: python3 verify_sources.py path/to/originals"
    d=Path(sys.argv[1]).resolve()
    for f in m["foreground_local_verification"]["required"]:
        data=(d/f).read_bytes()
        assert hashlib.sha256(data).hexdigest()==source[f]["sha256"],f
    pdf(d,"guideline.pdf",5,6,["BDSI","体重下降","0.68~0.78","0.64~0.74","ANU","65~79","CAIDE"])
    pdf(d,"guideline.pdf",11,11,["8587(13)70048-2","pone.0086141","10.1093/ageing/afac282"])
    pdf(d,"gdhk.pdf",1,11,["A score above 9","CAIDE<10","CAIDE≥10","BDSI and AD8 assessments"])
    pdf(d,"retina-native.pdf",4,4,["543 (4.0%)","236 (1.1%) participants in the internal validation",
        "13,680 7,010","(mean age 49.2 ± 8.0 years, men: 68.4%)","42.2 ± 13.6 41.9 ± 13.9",
        "6.793","10,566 (4.1%)"])
    pdf(d,"anu.pdf",1,1,["MAP study c-statistic was 0?637","KP study it was 0?740","CVHS it was 0?733"])
    pdf(d,"anu.pdf",6,6,["AUC overall 0?733 (0?691-0?776) 0?637 (0?596-0?678) 0?740 (0?712-0?768)"])
    pdf(d,"external-s3.pdf",8,8,["8 (0·1) 31 (0·3) 22 (0·2) 46 (0·4) 40 (0·4) 196 (1·8) 289 (2·6)",
        "1832 (100·0) 462 (20·1) 355 (24·6) 192 (12·6) 765 (57·8) 164 (11·9) 411 (30·4)"])
    pdf(d,"external-s3.pdf",10,10,["None=4468 (40·2)", "None=947 (51·9)", "3051 (36·5)"])
    r=E.parse(d/"external.xml")
    vals = " ".join(" ".join(t.itertext()) for t in r.findall(".//table-wrap[@id='tbl2']//td"))
    for x in ("1832/2162","1353/1965","1373/1998","11 143/15 016"):
        assert normalized(x) in normalized(vals),x
    bd=E.parse(d/"bdsi.xml")
    s="".join(bd.getroot().itertext())
    for x in ("age 80 years or older","age 65 to 79 years","18.5","(8 points)"):
        assert normalized(x) in normalized(s),x
    print("7 source files, text anchors in 5 original PDFs and cohort/source cells in 2 JATS files: OK")

if __name__=="__main__":
    main()
