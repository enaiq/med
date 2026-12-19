"""Check public trial, regulatory, Chinese article and safety-table sources by field."""
import argparse
import hashlib
import html
import json
from pathlib import Path
import re
import subprocess
import unicodedata
from urllib.request import Request,urlopen

ROOT=Path(__file__).resolve().parent

def norm(s):
    s=unicodedata.normalize("NFKC",s)
    for dash in "−–‑‐":
        s=s.replace(dash,"-")
    return " ".join(s.split())

def page(b,n):
    return norm(subprocess.check_output(["pdftotext","-f",str(n),"-l",str(n),"-layout","-","-"],input=b).decode("utf8"))

def included(p,*keys):
    for k in keys:
        assert k in p,k

def out(j,term):
    os=j["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
    return next(z for z in os if term in z["title"] and z["timeFrame"]=="Baseline, Week 78")

def field(a):
    return {"point":a["paramValue"],"ci":[a["ciLowerLimit"],a["ciUpperLimit"]],
            "p":a["pValue"],"type":a["paramType"]}

def paper_record_ref(b,label):
    s=b.decode("utf8")
    s=re.sub(r"\\u([\da-fA-F]{4})",lambda m:chr(int(m[1],16)),s)
    s=html.unescape(s)
    return re.search(r'<ref id=\\"R'+str(label)+r'\\">.*?</ref>',s,re.S)[0]

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--cache",type=Path)
    args=parser.parse_args()
    inputs=json.loads((ROOT/"inputs.json").read_bytes())
    src=json.loads((ROOT/"sources.json").read_bytes())
    raw,h={},{}
    for k,s in src["artifacts"].items():
        loc=args.cache/s["file"] if args.cache else None
        if loc and loc.is_file():
            b=loc.read_bytes()
        else:
            req=Request(s["url"],headers={"User-Agent":"Mozilla/5.0"})
            with urlopen(req,timeout=50) as w:
                b=w.read()
        raw[k]=b
        sha=hashlib.sha256(b).hexdigest()
        h[k]={"sha256":sha,"matches_snapshot_bytes":sha==s["sha256"]}

    trial={}
    for name in ("EMERGE","ENGAGE"):
        t=inputs[name]
        j=json.loads(raw[name.lower()+"_US"])
        p=j["protocolSection"]
        assert p["identificationModule"]["nctId"]==t["source_nct"]
        assert p["identificationModule"]["orgStudyIdInfo"]["id"]==t["source_sponsor_id"]
        assert p["designModule"]["enrollmentInfo"]=={"count":t["randomized"],"type":"ACTUAL"}
        flow=j["resultsSection"]["participantFlowModule"]
        included(flow["preAssignmentDetails"],str(t["randomized"]),str(t["randomized_and_dosed"]))
        st=next(z for z in flow["periods"][0]["milestones"] if z["type"]=="STARTED")
        assert [int(q["numSubjects"]) for q in st["achievements"][:3]]==t["dosed_arms"]
        o=out(j,"CDR-SB")
        assert [g["title"] for g in o["groups"]]==inputs["clinical_arms"]
        assert [int(g["value"]) for g in o["denoms"][0]["counts"]]==t["CDRSB_78_n"]
        assert [g["value"] for g in o["classes"][0]["categories"][0]["measurements"]]==t["CDRSB_adjusted_change_78"]
        assert [a["groupIds"] for a in o["analyses"]]==[["OG000","OG001"],["OG000","OG002"]]
        assert [field(a) for a in o["analyses"]]==t["registry_CDRSB"]
        m=out(j,"ADCS-ADL-MCI")
        hi=m["analyses"][1]
        assert hi["groupIds"]==["OG000","OG002"] and [hi["paramValue"],hi["pValue"]]==t["high_ADCS_ADL_MCI_point_and_p"]
        if name=="ENGAGE":
            assert hi["paramType"]==t["reported_high_ADCS_ADL_MCI_wrong_comparator_type"]
            assert [g["title"] for g in m["groups"]]==inputs["clinical_arms"]
        else:
            for term,var in (("MMSE","high_MMSE_point_and_p"),("ADAS-Cog 13","high_ADAS_Cog13_point_and_p")):
                v=out(j,term)["analyses"][1]
                assert [v["paramValue"],v["pValue"]]==t[var]
        trial[name]={"95pct_CI_and_effect":t["registry_CDRSB"],"CDRSB_78_n":t["CDRSB_78_n"],
                     "secondary_high_ADCS_type":hi["paramType"]}

    f=raw["FDA_Krudys"]
    included(page(f,73),"1.56 1.38 1.59","-0.18 0.03","(-0.469, 0.110)","(-0.262, 0.326)","0.2250 0.8330")
    included(page(f,59),"0.0493")
    included(page(f,47),"December 26, 2018","futility")
    j=raw["trial_article"]
    included(page(j,5),"-18%","15% treatment difference","December","2018")
    included(page(j,6),"March 20, 2019","65.2%")
    included(page(j,7),".049")
    included(page(j,9),"-0.278","-0.232","At week 78","between high-dose aducanumab and")

    cn=raw["cn_internal_medicine"]
    included(page(cn,1),"10.3760/cma.j.cn112138-20241028-00709")
    included(page(cn,3),"中期结果显示","EMERGE")
    included(page(cn,4),"0.6(18%),P 值不显著","P=0.049","较基线降低 0.232","降低 0.278","76 周")
    included(page(cn,10),"[31]","10.14283/jpad.2022.30")
    included(paper_record_ref(raw["cn_internal_medicine_record"],31),"10.14283/jpad.2022.30")
    included(paper_record_ref(raw["cn_aria_record"],16),"10.1001/jamaneurol.2021.4161")

    ari=page(raw["ARIA_JAMA"],5)
    a=inputs["ARIA_source_table_1"]
    for g in ("APOE_4_carriers","APOE_4_noncarriers"):
        for n in ("ARIA_E_n","microhemorrhage_n","superficial_siderosis_n"):
            for k,l in zip(a[g][n],a[g]["MRI_n"]):
                if l:
                    included(ari,f"{k}/{l}")
    included(ari,"111 (10.3)","425 (41.3)","71 (6.6)","14/334 (4.2)","44/355 (12.4)","10/334 (3.0)",
        "362 (35.2)","Recurrent ARIA-E 0 66 (8.7) 14 (3.6) 109 (10.6)",
        "109 of 1029 participants (10.6%)","had 1 or more ARIA-E events (109 of 362 [30.1%]",
        "9/355 (2.5)")

    results={"source_hashes":h,"US_trial_checks":trial,"FDA_Study301_Table15_verified":True,
        "primary_report_futility_and_PET_verified":True,"Chinese_consensus_pages_3_4_10_verified":True,
        "Chinese_2024_reference_16_verified":True,"ARIA_original_table_1_verified":True,
        "manual_visible_checks":list(src["manual_visible_checks"])}
    print(json.dumps(results,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
