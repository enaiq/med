"""Check the original clinical trial evidence, publicly deposited proof and published translation."""
import argparse
import hashlib
from html import unescape
import json
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

ROOT=Path(__file__).resolve().parent

def ascii_sign(s):
    return s.replace("−","-").replace("–","-").replace("‐","-")

def norm(s):
    return " ".join(ascii_sign(s).split())

def html_text(b):
    return norm(unescape(re.sub("<[^>]*>"," ",b.decode("utf-8",errors="replace"))))

def pdf_page(b,n):
    return subprocess.check_output(["pdftotext","-f",str(n),"-l",str(n),"-layout","-","-"],input=b).decode()

def rows(t,linestart):
    return [l for l in t.splitlines() if l.strip().startswith(linestart)]

def plain(t,v):
    assert v in t,v

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--cache",type=Path)
    a=p.parse_args()
    s=json.loads((ROOT/"inputs.json").read_bytes())
    manifest=json.loads((ROOT/"sources.json").read_bytes())
    raw,hashes={},{}
    for k,v in manifest["artifacts"].items():
        f=a.cache/v["file"] if a.cache else None
        if f and f.is_file():
            b=f.read_bytes()
        else:
            req=Request(v["url"],headers={"User-Agent":"Mozilla/5.0"})
            with urlopen(req,timeout=45) as data:
                b=data.read()
        raw[k]=b
        sha=hashlib.sha256(b).hexdigest()
        hashes[k]={"sha256":sha,"matches_snapshot_bytes":sha==v["sha256"]}

    reg={}
    for k in ("301","302","3000","3001","351"):
        j=json.loads(raw[k+"_us"])["protocolSection"]
        nct=j["identificationModule"]["nctId"]
        sponsor=j["identificationModule"]["orgStudyIdInfo"]["id"]
        e=j["designModule"]["enrollmentInfo"]
        title=j["identificationModule"]["officialTitle"]
        if k in ("301","302"):
            x=s[k]
            assert nct==x["nct"] and sponsor==x["sponsor"]
            assert e=={"count":sum(x["randomized_and_treated"]),"type":"ACTUAL"}
            assert ("Non-" in title)==(k=="301")
        elif k=="351":
            x=s["351_open_label"]
            assert nct==x["registry_nct"] and sponsor==x["registry_sponsor"]
            assert e=={"count":x["registry_actual_enrollment"],"type":"ACTUAL"}
            assert j["statusModule"]["lastUpdatePostDateStruct"]["date"]==x["registry_update"]
            assert all(s[n]["sponsor"] in title for n in ("301","302"))
        else:
            assert nct==s["global_positive_control"][k] and sponsor.endswith(k)
        reg[k]={"id":nct,"sponsor":sponsor,"actual_enrollment_field":e["count"]}

    d=json.loads(raw["clinical_paper_NLM_BioC"])[0]["documents"][0]
    assert d["id"]=="4159618" and d["passages"][0]["infons"]["article-id_doi"]=="10.1056/NEJMoa1304839"
    full=norm(" ".join(q.get("text","") for q in d["passages"]))
    for v in ("1121 patients underwent randomization","1331 patients underwent randomization",
              "673 were randomly assigned","and 448 to placebo","329 to a dose","and 524 to placebo",
              "included 1090 patients","and 1114 patients"):
        plain(full,v)
    actual_pdf=norm(pdf_page(raw["clinical_paper_PMC_print_mirror"],6))
    for v in ("1121 patients underwent randomization","1331 patients","and received at least one dose","and 448 to placebo"):
        if v=="1331 patients":
            assert re.search(r"1331\s+(?:NIH-PA Author Manuscript )?patients",actual_pdf),actual_pdf
        else:
            plain(actual_pdf,v)
    table=ascii_sign(pdf_page(raw["clinical_paper_PMC_print_mirror"],17))
    for end,label in (("ADAS_cog11","ADAS-cog11 total score"),("DAD","DAD total score")):
        lines=rows(table,label)
        assert len(lines)==2
        for k,l in zip(("302","301"),lines):
            q=s["table_2"][k+"_"+end]
            refs=re.findall(r"(-?\d+\.\d+)±\d+\.\d+",l)
            eff=re.findall(r"(-?\d+\.\d+)\s+\(-?\d+\.\d+\s+to\s+-?\d+\.\d+\)\s+(0\.\d{2})",l)
            assert refs==q["change"] and [z[0] for z in eff]==q["versus_placebo"]
            assert [z[1] for z in eff]==q["p"]

    c=ascii_sign(pdf_page(raw["ctad_original"],5))
    for title,fld in [("CSF","CSF"),("PiB PET","PET"),("mITT","mITT"),("vMRI","vMRI"),("Randomized","randomized_and_treated")]:
        ls=[l for l in c.splitlines() if re.search(r"\b"+title+r"\s+\d+\s*\(",l)]
        assert len(ls)==2,(title,ls)
        for k,l in zip(("302","301"),ls):
            numbers=[int(z) for z in re.findall(r"\b(\d+)\s+\([\d.]+\)",l)]
            original=s[k][fld]
            if fld=="randomized_and_treated" and k=="301":
                original=original[:3]
            assert numbers==original,(k,fld,l,numbers)
    for k in ("302","301"):
        plain(c,"Study "+k)
        assert re.search(r"N =\s*"+str(sum(s[k]["randomized_and_treated"])),c)
    assert "n=141" in pdf_page(raw["ctad_original"],7)

    proof2=pdf_page(raw["extension_corrected_proof"],2)
    pp=s["351_open_label"]["printed_parent_mapping_pdf_page_2"]
    assert re.search(r"Studies 301 and 302 \("+pp["301"]+r" and",proof2)
    assert re.search(pp["302"]+r", respectively\)",proof2)
    assert all(u in proof2 for u in s["global_positive_control"].values())
    proof7=norm(pdf_page(raw["extension_corrected_proof"],7))
    for v in ("2,452","1,738","1462","688 (47.1%)","774 (52.9%)","2,204","78 noncarriers","105/688","199/774"):
        plain(proof7,v)
    proof9=norm(pdf_page(raw["extension_corrected_proof"],9))
    x=s["351_open_label"]
    for marker, key in (("final database lock","paper_final_lock_four_safety_arms"),("first database lock","paper_first_lock_four_safety_arms")):
        tail=proof9[proof9.index(marker):proof9.index(marker)+65]
        assert [int(z) for z in re.findall(r"N = (\d+)",tail)]==x[key],tail

    jt=ET.fromstring(raw["global_original"])
    g=norm(" ".join("".join(q.itertext()) for q in jt.iter("p")))
    assert re.search(r"Study 302 in ApoE .*?NCT00575055\) and Study 301 in noncarriers .*?NCT00574132\)",g)
    for v in ("Study 3001","Study 3000","NCT00667810","NCT00676143"):
        plain(g,v)
    dxy=html_text(raw["dxy_2014"])
    for a in ("2014-01-25 23:21","1221 例携带 APOE 基因和 1331","1090 例携带者及 1114 例非携带者",
              "与基线时相比","-0.2 和-1.2"):
        plain(dxy,a)
    cn=html_text(raw["cn_biblio"])
    for v in ("10.3969/j.issn.2096-5516.2023.02.012","孙文静"):
        plain(cn,v)
    yoda=html_text(raw["yoda_302"])
    for v in ("NCT00575055","ELN115727-302","1121"):
        plain(yoda,v)
    print(json.dumps({"source_hashes":hashes,"register_fields":reg,
        "original_clinical_table_2":True,"CTAD_per_arm_analysis":True,"independent_global_parent_crosswalk":True,
        "extension_per_page_checks":[2,7,9],"extension_actual_n_registry_vs_article":[896,1462],
        "dxy_translation_passages":True,"China_publisher_bibliography":True,"YODA_302":True,
        "manual_checks":list(manifest["manual_checks"])
    },ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
