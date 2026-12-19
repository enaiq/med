#!/usr/bin/env python3
"""Verify snapshots of original public evidence. --cache ../raw --offline for local bytes."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen
from unicodedata import normalize
import xml.etree.ElementTree as ET

base = Path(__file__).resolve().parent
s = json.loads((base/"sources.json").read_text())
d = json.loads((base/"inputs.json").read_text())
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--cache",type=Path)
p.add_argument("--offline",action="store_true")
a = p.parse_args()


def require(result,message):
    if not result:
        raise ValueError(message)


def tokens(haystack,*needles):
    for z in needles:
        require(z in haystack,"missing locator: "+z)


def text_pdf(path,page):
    return normalize("NFKC",subprocess.check_output(["pdftotext","-f",str(page),"-l",str(page),"-layout",str(path),"-"],text=True))


def closed(s):
    return re.sub(r"\s+","",normalize("NFKC",s))


def xml_info(blob, DOI):
    root=ET.fromstring(blob)
    identifiers=[z.text for z in root.findall(".//article-id") if z.attrib.get("pub-id-type")=="doi"]
    require(DOI.lower() in [z.lower() for z in identifiers],"article identity")
    return root


def xt(node):
    return "".join(node.itertext())


def main_liang(path):
    p1,p2,p3,p4,p5=[text_pdf(path,i) for i in range(1,6)]
    tokens(closed(p1),"梁思浩","20240208⁃00058")
    tokens(closed(p2),"多组间比较采用单因素","方差分析,组间两两比较采用Bonferroni法","以任意脑区SUVR>1.2为阳性")
    tokens(closed(p3),"48、15和16例患者","Kappa=0.765","0􀆰151、0.211","13.18±6.22","100.65","54/79","29/79")
    # Parse the two horizontal blocks out of the original layout text.
    groups=[[],[],[]]
    fvals=[]
    small=p4.split("表3",1)[0]
    for line in small.splitlines():
        for k,g in enumerate(("CU","MCI","AD")):
            if re.match(r"\s*"+g+r"\s+",line):
                groups[k].extend((float(m),float(sd)) for m,sd in re.findall(r"([0-9]+\.[0-9]{2})\s*±\s*([0-9]+\.[0-9]{2})",line))
        if re.match(r"\s*F\s*值\s+",line):
            fvals.extend(float(v) for v in re.findall(r"\d+\.\d{2}",line))
    expect=d["table2_means_sds_f"]
    require(fvals==[g["F"] for g in expect],"table 2 F row")
    for k,group in enumerate(groups):
        require(group==[(g["means"][k],g["sds"][k]) for g in expect],"table 2 data cells")
    # Each row's confidence/percent and counts are visually checked and extracted again here.
    block=p4.split("表3",1)[1]
    for row in d["table3"]["rows"]:
        lines=[closed(line) for line in block.splitlines() if line.lstrip().startswith(row["region"])]
        require(len(lines)==1,"table 3 row identity: "+row["region"])
        parts=[]
        for side,nn in [("CU-AD",48),("MCI-AD",15)]:
            th,auc,tp,tn,sp,nnright,acc=row[side]
            specstr=f"{sp:.1f}%({tn}/{nn})" if sp is not None else f"{tn}/{nn}"
            parts.append(f"{th:.2f}{auc:.2f}{tp}/16{specstr}{acc:.1f}%({nnright}/{nn+16})")
        require(all(part in lines[0] for part in parts),"table 3 values: "+row["region"])
    tokens(closed(p4),"并阻止或延缓其转化为AD[3]")
    tokens(closed(p5),"SperlingRA,DonohueMC,RamanR","10.1056/NEJMoa2305032")


def check(sid,path,blob):
    if sid=="liang":
        main_liang(path)
    elif sid=="journal":
        t=blob.decode("utf-8-sig")
        tokens(t,"20240208-00058","20240403-00124","ce7c18fb87d34ae1a3a33fb0149e8568","bb2494ddcd1840fb8c925b6a17f7fa4c")
    elif sid=="zhou":
        tokens(closed(text_pdf(path,1)),"20240403⁃00124","本期梁思浩","等[7]的研究证实")
        tokens(closed(text_pdf(path,2)),"在评估Aβ脑内沉积中具有良好价值","p⁃tau181")
        tokens(closed(text_pdf(path,3)),"[7]梁思浩","20240208⁃00058")
    elif sid=="a4":
        reg=d["a4"]
        x=xml_info(blob,reg["doi"])
        ab=closed(xt(x.find(".//abstract")))
        tokens(ab,"1169persons","578wereassigned","591totheplacebogroup","−1.43","−1.13","P=0.26","11.6centiloids","19.3centiloids")
        tabs=x.findall(".//table-wrap")
        require(len(tabs)>=2,"A4 original tables")
        tokens(closed(xt(tabs[0])),"N=564","N=583","43.4±2.7","43.5±2.6","higherscoresindicatingmoredifficulty")
        tokens(closed(xt(tabs[1])),"401423","−2.24−1.63","−0.61(−1.44to0.23)","0.350.32")
        for xpath in (".//body",".//fig[@id='F2']"):
            n=x.find(xpath)
            if n is None and xpath.endswith("F2']"):
                n=next((z for z in x.findall(".//fig") if "Panel C shows" in xt(z)),None)
            require(n is not None,"publication figure " + xpath)
            tokens(closed(xt(n)),"higherscoresindicatingmoredifficulty")
    elif sid=="a4_registry":
        j=json.loads(blob)
        require(j["protocolSection"]["identificationModule"]["nctId"]==d["a4"]["nct"],"A4 registry ID")
        res=j["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
        pacc=res[0]
        require(pacc["type"]=="PRIMARY" and "240" in pacc["timeFrame"],"primary timepoint")
        vals=pacc["classes"][0]["categories"][0]["measurements"]
        require([float(v["value"]) for v in vals]==d["a4"]["cognitive_change_week240"],"PACC group changes")
        require([int(v["value"]) for v in pacc["denoms"][0]["counts"]]==[564,583],"PACC model N")
        compare=pacc["analyses"][0]
        require(float(compare["paramValue"])==-0.30 and float(compare["pValue"])==0.26,"PACC contrast")
        require(round(float(compare["ciLowerLimit"]),2)==-0.82 and float(compare["ciUpperLimit"])==.22,"PACC interval")
        tokens(res[4]["description"],"no difficulty = 3","with higher scores indicating less impairment","15 activities")
    elif sid=="a4_instrument":
        x=xml_info(blob,s["snapshots"][sid]["doi"])
        tokens(xt(x),"no difficulty","0 to 45","higher scores indicating better performance")
    elif sid=="ghabs_registry":
        require(json.loads(blob)["protocolSection"]["identificationModule"]["nctId"]=="NCT06183658","cohort registry ID")
    elif sid=="ghabs_cohort":
        x=xml_info(blob,s["snapshots"][sid]["doi"])
        tokens(xt(x),"195, and 70 individuals","Greater-Bay-Area Healthy Aging Brain Study")
    elif sid=="ghabs_li":
        tokens(blob.decode(),"203 participants","five reference regions","10.1007/s00259-024-06835-2")


results={}
with TemporaryDirectory(prefix="r77-source-") as work:
    for k,record in s["snapshots"].items():
        try:
            path=a.cache/record["file"] if a.cache else Path(work)/record["file"]
            if path.exists():
                blob=path.read_bytes()
            else:
                require(not a.offline,"cached snapshot missing while offline")
                req=Request(record["url"],headers={"User-Agent":"Mozilla/5.0"})
                with urlopen(req,timeout=30) as response:
                    blob=response.read()
                path=Path(work)/record["file"]
                path.write_bytes(blob)
            check(k,path,blob)
            signature=sha256(blob).hexdigest()
            results[k]={"content_anchors_verified":True,"sha256":signature,"matches_original_snapshot":signature==record["sha256"]}
        except Exception as exc:
            results[k]={"content_anchors_verified":False,"error":str(exc)}
print(json.dumps({"sources":results,"note":"Live public registries can change bytes while holding source anchors."},ensure_ascii=False,indent=2))
if any(not k["content_anchors_verified"] for k in results.values()):
    raise SystemExit(1)
