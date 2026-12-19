#!/usr/bin/env python3
"""Verify SHA and publicly sourced anchor pages; use rendered pages for OCR confirmation."""
import argparse
from pathlib import Path
import hashlib
import html
import json
import re
import subprocess
import xml.etree.ElementTree as ET

BASE = Path(__file__).resolve().parent

def normal(raw):
    return " ".join(html.unescape(re.sub(r"<[^>]+>"," ",raw)).split())

def check(name, text, must_contain):
    for part in must_contain:
        if part not in text:
            raise AssertionError(f"{name}: missing {part!r}")
    return True

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--cache",required=True,type=Path,help="directory with files named in sources.json")
    args=p.parse_args()
    source=json.loads((BASE/"sources.json").read_text())
    cache=args.cache
    digests={}
    for s in source["cached_sources"]:
        fn=s["file"]
        h=hashlib.sha256((cache/fn).read_bytes()).hexdigest()
        if h!=s["sha256"]:
            raise AssertionError(f"wrong bytes: {fn}")
        digests[fn]=h

    def pdf(f,n,m=None):
        txt=subprocess.check_output(["pdftotext","-f",str(n),"-l",str(m or n),"-layout",str(cache/f),"-"],text=True)
        return " ".join(txt.split())

    def pdfcheck(label,f,pages,needles):
        p1,p2=(pages,pages) if isinstance(pages,int) else pages
        return check(label,pdf(f,p1,p2),needles)

    def xmlabstract(f,doi,needles):
        r=ET.parse(cache/f).find(".//result")
        if r is None or r.findtext("doi","").lower()!=doi.lower():
            raise AssertionError(f"{f}: DOI")
        return check(f, normal(r.findtext("abstractText","")), needles)

    a={}
    a["emre_abstract_541_and_410"]=pdfcheck("Emre p1", "emre.pdf", 1, ["541 patients were enrolled, and 410 completed the study"])
    a["emre_flow_263_147_99_32"]=pdfcheck("Emre p4", "emre.pdf", 4, ["99 Prematurely discontinued", "32 Prematurely discontinued","263 (72.7%)","147 (82.1%)"])
    a["emre_table1_sex"] = pdfcheck("Emre p5", "emre.pdf", 5, ["128 (35.4)","62 (34.6)","234 (64.6)","117 (65.4)","501 patients were included"])
    a["emre_fig2_and_adjacent_rates"] = pdfcheck("Emre p7", "emre.pdf", 7, ["40.8 per-","42.5 percent","33.7 percent","23.1 percent","13.0 percent","(n=329)", "(n=165)", "27.9","25.5","6.7","2.4"])
    for n in (44,125):
        a[f"FDA_442_plus_arm_cells_p{n}"]=pdfcheck(f"FDA p{n}","fda.pdf",n,["442 patients completed the study","Number completed","263","147"])
    a["FDA_detail_410_and_131"]=pdfcheck("FDA p70","fda.pdf",70,["263","147","410","131","75.8"])
    a["FDA_analysis_sets_and_retrieved"]=pdfcheck("FDA p71","fda.pdf",71,["335","166","501","290","159","449","23"])
    a["FDA_ADAS_week24_OC"] = pdfcheck("FDA p177","fda.pdf",177,["Table 7","256","139","2.9","7.6"])
    a["FDA_CGIC_week24_OC"] = pdfcheck("FDA p178","fda.pdf",178,["Table 8","329","165","252","145"])
    a["FDA_CGIC_country_and_sex"] = pdfcheck("FDA p180","fda.pdf",180,["Table 11","Belgium","Turkey","190 female patients","117 females","117 males","234 males"])
    a["EMA_completion_and_endpoint"]=pdfcheck("EMA pp6-8","ema.pdf",(6,8),["410 (75.8 %) completed","(p=0.082)","23 patients"])
    a["EMA_Giladi_open_design"]=pdfcheck("EMA p18","ema.pdf",18,["Giladi et al","28 patients with PD and dementia were treated openly"])
    a["sponsor_protocol"]=pdfcheck("Sponsor p1","sponsor.pdf",1,["CENA713B2311"])
    a["sponsor_image_table_heading"]=pdfcheck("Sponsor p4","sponsor.pdf",4,["Participant Flow Table","Patient disposition for each treatment group"])
    a["China_MCI_guideline_claims_p6"]=pdfcheck("Guide p6","guid-mci.pdf",6,["卡 巴 拉 汀","1 级 证","临床整体印象、整体认知功能","80%"])
    a["China_MCI_guideline_refs_p11"]=pdfcheck("Guide p11","guid-mci.pdf",11,["[42] EMRE M","[43] GILADI N","[44] MAMIKONYAN E"])
    page=(cache/"guid2021.html").read_text()
    data=re.search(r'xmlData:("(?:[^"\\]|\\.)*")', page)
    if not data:
        raise AssertionError("CMA site structured reference payload")
    jats=json.loads(data.group(1))
    ref=re.search(r'<ref\s+id="R58"[^>]*>(.*?)</ref>',jats,flags=re.S)
    if not ref:
        raise AssertionError("CMA site reference [58]")
    a["China_PDD_guideline_official_ref58"]=check("CMA R58",normal(ref.group(1)),["Rivastigmine for dementia associated","10.1056/NEJMoa041470"])
    a["Emre_authors_abstract"]=xmlabstract("emre.xml","10.1056/NEJMoa041470",["541 patients","410 completed"])
    a["Giladi_authors_abstract"]=xmlabstract("giladi.xml","10.1034/j.1600-0404.2003.00211.x",["twenty-eight","openly","Twenty patients completed","eight dropped out"])
    a["Mamikonyan_authors_abstract"]=xmlabstract("mami.xml","10.1002/mds.26236",["Twenty-six participants","23 (82.1%)","0.096","0.03","no treatment effect was found on any cognitive measures"])
    print(json.dumps({"content_anchors":a,"hash_verified":digests,
      "visual_only_details":["Sponsor p4 embedded raster flow numbers", "Emre figure 2B bars across both 7-class series", "FDA p44/p125 442 vs two cells", "FDA p177/p178 week 24 OC columns", "FDA p180 Table 11 exact country counts and female/male line"]},
      ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
