"""Verify the figure steps as vector graphics and check all aggregate/source snapshots."""
import argparse
import hashlib
from html import unescape
import json
from pathlib import Path
import re
import subprocess
import unicodedata
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
import fitz  # PyMuPDF, only needed for the vector-source check

ROOT=Path(__file__).resolve().parent

def norm(s):
    s=unicodedata.normalize("NFKC",s)
    for a in "−–‑":
        s=s.replace(a,"-")
    return " ".join(s.replace("·",".").split())

def substr(s,*parts):
    for t in parts:
        assert t in s,t

def readpage(b,k):
    return norm(subprocess.check_output(["pdftotext","-f",str(k),"-l",str(k),"-layout","-","-"],input=b).decode("utf8"))

def nulhtml(b):
    return norm(unescape(re.sub("<[^>]+>"," ",b.decode("utf8",errors="replace"))))

def xabstract(b,pmid):
    j=ET.fromstring(b)
    assert j.findtext(".//PMID")==pmid
    return norm(" ".join("".join(z.itertext()) for z in j.iter("AbstractText"))),j

def vectors(b,s):
    d=fitz.open(stream=b,filetype="pdf")
    p=d[s["source_page"]-1]
    paths=p.get_drawings()
    def region(r):
        return 174<r.x0<188 and 135<r.y0<147 and 260<r.x1<320 and 205<r.y1<234
    blue=next(z for z in paths if region(z["rect"]) and z["color"] and z["color"][0]<.02 and z["color"][2]>.74)
    red=next(z for z in paths if region(z["rect"]) and z["color"] and .50<z["color"][0]<.55 and z["color"][2]>.41)
    axis=next(z for z in paths if 169<z["rect"].x0<170 and 139<z["rect"].y0<140 and 323<z["rect"].x1<324 and z["rect"].y1>275)
    ticks=sorted(z[1].y for z in axis["items"] if z[0]=="l" and 168.8<z[2].x<169.4 and abs(z[2].y-z[1].y)<.045)
    assert len(ticks)==5
    unit=(ticks[3]-ticks[0])/.6
    rt,bt=[],[]
    for x,v,n in ((red,rt,64),(blue,bt,16)):
        for z in x["items"]:
            if z[0] in ("l","c"):
                a,b=z[1],z[-1]
                if abs(a.x-b.x)<.045 and b.y-a.y>.15:
                    v.append([round(b.x,3),round((b.y-a.y)*n/unit)])
    origin=red["items"][0][1]
    base=blue["items"][0][1]
    rt.insert(0,[round(origin.x,3),round((origin.y-base.y)*64/unit)])
    assert rt==s["curve_steps_active"] and bt==s["curve_steps_placebo"]
    return {"source_page":p.number+1,"active_steps":len(rt),"placebo_steps":len(bt),
            "active_events":sum(w[1] for w in rt),"placebo_events":sum(w[1] for w in bt),"vertical_points_per_survival_unit":unit}

def main():
    q=argparse.ArgumentParser()
    q.add_argument("--cache",type=Path)
    a=q.parse_args()
    m=json.loads((ROOT/"sources.json").read_bytes())
    i=json.loads((ROOT/"inputs.json").read_bytes())
    raw=dict()
    hashes={}
    for k,t in m["artifacts"].items():
        loca=a.cache/t["file"] if a.cache else None
        if loca and loca.is_file():
            b=loca.read_bytes()
        else:
            request=Request(t["url"],headers={"User-Agent":"Mozilla/5.0"})
            with urlopen(request,timeout=45) as f:
                b=f.read()
        raw[k]=b
        h=hashlib.sha256(b).hexdigest()
        hashes[k]={"sha256":h,"matches_snapshot_bytes":h==t["sha256"]}

    pdf=raw["holmes_print"]
    pa=readpage(pdf,1)
    substr(pa,"0.93, 95% CI","0.43-3.11; p=0.86","1.18, 0.45-3.11; p=0.73")
    p2=readpage(pdf,2)
    p3=readpage(pdf,3)
    substr(p2,"April, 2000","September, 2000")
    substr(p3,"Sept 1, 2006")
    substr(readpage(pdf,4),"version 14")
    pg5=readpage(pdf,5)
    substr(pg5,"0.96 (0.35-3.10)","66 (IQR 41-91)","50 (31-69)","64 59 49 36 30","16 14 10 8 8","Unadjusted Cox regression p=0.86")
    for nm,hr,lo,hi in i["Holmes"]["intervals"]:
        p=pg5 if nm.startswith("table 2") else readpage(pdf,6)
        if nm.startswith("table 2"):
            substr(p,f"{hr} ({lo}-{hi})")
        else:
            assert re.search(re.escape(hr)+r",.{0,20}"+re.escape(lo+"-"+hi),p),nm
    v=vectors(pdf,i["Holmes"]["figure_4"])
    z,j=xabstract(raw["holmes_pubmed"],"18640458")
    substr(z,"Seven of the eight","0.43-3.11","0.45-3.11")
    assert sum(x.get("RefType")=="CommentIn" for x in j.iter("CommentsCorrections"))==3

    z,_=xabstract(raw["orgogozo"],"12847155")
    substr(z,"18 of 298 (6%)","0 of 74","remains blinded")
    z,_=xabstract(raw["gilman"],"15883316")
    substr(z,"(300 patients)","(72 patients)","Injections were planned","18/300","two (274 patients), or three (24 patients)")
    j=json.loads(raw["register"])["protocolSection"]
    assert j["identificationModule"]["nctId"]==i["Phase_II"]["registry_NCT"]
    assert j["identificationModule"]["orgStudyIdInfo"]["id"]==i["Phase_II"]["registry_name"]
    assert j["designModule"]["enrollmentInfo"]["count"]==i["Phase_II"]["registry_enrollment_field"]

    jd=json.loads(raw["vellas"])[0]["documents"][0]
    assert jd['id'].removeprefix("PMC")=="2825665"
    z=norm(" ".join(b.get("text","") for b in jd["passages"]))
    substr(z,"30 placebo; 129 AN1792","104/241","27/30 placebo-treated patients","24/25 antibody responders",
        "-56.34","-42.28","p=0.015","p=0.033")
    t=nulhtml(raw["pibb_cn"])
    substr(t,"阿尔茨海默病中的淀粉样蛋白","300名","约59名受试者","Aducanumab")
    t=raw["sun_cn_ref_catalog"].decode("utf-8",errors="replace")
    substr(t,"10.3969/j.issn.2096-5516.2023.02.012","18640458","19355849")
    print(json.dumps({"source_checks":hashes,"geometry":v,"original_formula_and_HRs":True,
                        "Holmes_unadjusted_and_autopsy_fields":True,"Vellas_DAD_fields":True,"publication_versions_public_safety":True,
                        "Chinese_publisher_cross_references":True,"manual_visible_checks":list(m["manual_visible_checks"])},indent=2,ensure_ascii=False))

if __name__=="__main__":
    main()
