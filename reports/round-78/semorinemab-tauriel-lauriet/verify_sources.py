#!/usr/bin/env python3
"""Validate the original public records; use --cache ../raw --offline to verify pinned bytes."""
import argparse
from contextlib import nullcontext
from fractions import Fraction
from hashlib import sha256
from html import unescape
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from unicodedata import normalize
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET

base=Path(__file__).resolve().parent
m=json.loads((base/"sources.json").read_text())
d=json.loads((base/"inputs.json").read_text())
ta,la=d["tauriel"],d["lauriet"]
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--cache",type=Path)
parser.add_argument("--offline",action="store_true")
args=parser.parse_args()


def require(x,why):
    if not x:
        raise ValueError(why)


def has(s,*ts):
    for t in ts:
        require(t in s,f"missing locator {t!r}")


def ws(s):
    return " ".join(normalize("NFKC",s).split())


def compact(s):
    return "".join(ws(s).split())


def html(s):
    return ws(unescape(re.sub(r"<[^>]+>"," ",s)))


def xt(e):
    return ws("".join(e.itertext()))


def pdf(path,pg):
    return subprocess.check_output(["pdftotext","-f",str(pg),"-l",str(pg),"-layout",str(path),"-"],text=True)


def article(blob,doi):
    x=ET.fromstring(blob)
    require(doi.lower() in [i.text.lower() for i in x.findall(".//article-id") if i.attrib.get("pub-id-type")=="doi"],"DOI")
    return x


def rows(tab):
    return [[xt(td) for td in tr if td.tag in ("td","th")] for tr in tab.findall(".//tr")]


def percent_pair(s):
    match=re.fullmatch(r"(\d+) \(([0-9]+(?:\.[0-9]+)?)%?\)",s)
    return (int(match.group(1)),float(match.group(2))) if match else None


def fixed(n,d):
    y=Fraction(1000*n,d)+Fraction(1,2)
    return float(Fraction(y.numerator//y.denominator,10))


def primary(study):
    return study["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]


def nlist(denoms):
    return [int(q["value"]) for q in denoms[0]["counts"]]


def value_list(o):
    return [float(v["value"]) for v in o["categories"][0]["measurements"]]


def verify(key,path,blob):
    out={}
    if key=="tauriel":
        x=article(blob,ta["doi"])
        ab=" ".join(xt(z) for z in x.findall(".//abstract"))
        has(ab,*[f"{n} [{p}%]" for n,p in zip(ta["safety_n"],ta["abstract_pct"])])
        tb1,tb2=x.findall(".//table-wrap")[:2]
        a,b=rows(tb1),rows(tb2)
        has(xt(tb2),"Safety-Evaluable Cohort","n = 130","n = 89","n = 132","n = 90")
        any_row=[l for l in b if l[0]=="Any AE"][0]
        require([percent_pair(q) for q in any_row[1:]]==list(zip(ta["table2_any_ae_n"],ta["table2_any_ae_pct"])),"Any AE row")
        race=[l for l in a if l[0].startswith("Non-Hispanic White")][0]
        require(percent_pair(race[2])==(72,87.3),"specific Table 1 subgroup percentage")
        compare=[]
        wrong=[]
        for r in b:
            if len(r)!=5 or not all(percent_pair(z) for z in r[1:]):
                continue
            for i,z in enumerate(r[1:]):
                p,pct=percent_pair(z)
                compare.append((r[0],i,p,pct))
                if fixed(p,ta["safety_n"][i])!=pct:
                    wrong.append((r[0],i,p,pct))
        require(wrong==[(p["endpoint"],p["arm_index"],p["count"],p["printed_pct"]) for p in ta["table2_fixed_denominator_mismatches"]],"entire table 2 arithmetic scan")
        out["published_table2_count_percent_pairs_scanned"]=len(compare)
        out["fixed_column_denominator_mismatches"]=[str(r) for r in wrong]
    elif key=="tauriel_publisher":
        h=html(blob.decode())
        has(h,"94.7%","121 (93.1)","79 (88.8)","124 (93.9)","83 (92.2)","72 (87.3)","12 (9.3)","6 (4.6)")
    elif key=="tauriel_registry":
        j=json.loads(blob)
        require(j["protocolSection"]["identificationModule"]["nctId"]==ta["nct"],"trial identifier")
        o=primary(j)
        require(nlist(o[0]["denoms"])==ta["registry_cdr_week73_observed_n"],"CDR endpoint observed population")
        require(value_list(o[0]["classes"][0])==ta["cdr73_arm_ls_changes"] and [float(x["pValue"]) for x in o[0]["analyses"]]==ta["cdr73_p_vs_placebo"],"CDR effect and contrasts")
        has(o[1]["timeFrame"],"15 January 2021")
        require(nlist(o[1]["denoms"])[:4]==ta["safety_n"] and value_list(o[1]["classes"][0])[:4]==ta["abstract_pct"],"AE outcome n and pct")
        require(all("Double Blind" in z["title"] for z in o[1]["groups"][:4]) and "Open Label" in o[1]["groups"][4]["title"],"blind/extension separation")
        ae=j["resultsSection"]["adverseEventsModule"]["eventGroups"]
        require([x["seriousNumAffected"] for x in ae[:4]]==ta["table2_serious_ae_n"],"positive control serious AE counts")
    elif key=="lauriet":
        x=article(blob,la["doi"])
        has(xt(x.find(".//abstract")),"272 participants","238","co-primary") if "co-primary" in xt(x.find(".//abstract")) else has(xt(x.find(".//abstract")),"272 participants","238","coprimary")
        has(xt(x.find(".//body")),"higher scores indicate better function","lower scores indicate better cognitive performance")
        tb=x.findall(".//table-wrap")[1]
        rr=rows(tb)
        for z in la["co_primary"]:
            hits=[r for r in rr if r[0].endswith(f"week {z['week']} in the {z['endpoint']}")]
            require(len(hits)==1,"LAURIET original table row")
            q=hits[0]
            require([int(q[1]),int(q[3])]==z["observed_n"] and float(q[-1])==z["p"],"original observed N/p")
            nums=[float(p.replace("−","-")) for p in re.findall(r"[−-]?\d+\.\d+",q[-3])]
            require(nums==[z["contrast"],*z["ci"]],"published contrast and interval")
    elif key=="lauriet_registry":
        r=json.loads(blob)
        require(r["protocolSection"]["identificationModule"]["nctId"]==la["nct"],"trial id")
        for j,endpoint in enumerate(primary(r)[:2]):
            require(endpoint["type"]=="PRIMARY" and nlist(endpoint["denoms"])==la["mitt_n"],"co-primary label/mITT n")
            for i in range(2):
                q=la["co_primary"][2*j+i]
                s=endpoint["analyses"][i]
                require([float(s[k]) for k in ("paramValue","ciLowerLimit","ciUpperLimit","pValue")]==[q["contrast"],*q["ci"],q["p"]],"registered contrast, interval, p")
                c=endpoint["classes"][i+1]
                require(value_list(c)==q["change"] and nlist(c["denoms"])==q["observed_n"],"registered arm changes and observed n")
    elif key=="annual_pdf":
        has(compact(pdf(path,1)),d["chinese_review"]["doi"])
        has(compact(pdf(path,5)),"Sandoval等[54]","Semorinemab","临床进展[55]","1951")
        has(compact(pdf(path,8)),"10.1002/alz.14271","jamaneurol.2022.1375")
    elif key=="annual_publisher":
        has(blob.decode(),"1544101","阿尔茨海默病研究年度进展")
    elif key=="sandoval":
        x=article(blob,d["chinese_review"]["sandoval_doi"])
        a=xt(x)
        has(a,"Tauriel, n = 79","Lauriet, n = 71","CU (n = 36)","soluble tau","complement")
    elif key=="medsci":
        a=html(blob.decode())
        has(a,"10.1001/jamaneurol.2022.1375",*[f"{n} [{p}%]" for n,p in zip(ta["safety_n"],ta["abstract_pct"])])
    return out


checks={}
if args.offline and args.cache is None:
    parser.error("--offline requires --cache")
work = nullcontext(args.cache) if args.offline else TemporaryDirectory(prefix="r78-source-")
with work as td:
    for sid,r in m["snapshots"].items():
        p=args.cache/r["file"] if args.cache else Path(td)/r["file"]
        try:
            if p.exists():
                bytes_=p.read_bytes()
            else:
                require(not args.offline,"snapshot absent")
                req=Request(r["url"],headers={"User-Agent":"Mozilla/5.0"})
                with urlopen(req,timeout=35) as res:
                    bytes_=res.read()
                p=Path(td)/r["file"]
                p.write_bytes(bytes_)
            vals=verify(sid,p,bytes_)
            h=sha256(bytes_).hexdigest()
            checks[sid]={"content_anchors_verified":True,"same_bytes":h==r["sha256"],"sha256":h,**vals}
        except Exception as e:
            checks[sid]={"content_anchors_verified":False,"error":str(e)}
print(json.dumps({"sources":checks,"note":"ClinicalTrials.gov and wrappers can change bytes; textual anchors are verified separately."},ensure_ascii=False,indent=2))
if not all(q["content_anchors_verified"] for q in checks.values()):
    raise SystemExit(1)
