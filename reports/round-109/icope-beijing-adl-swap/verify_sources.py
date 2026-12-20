#!/usr/bin/env python3
"""Validate public aggregate inputs against registry and publisher snapshots."""
import argparse
import hashlib
import json
import re
from pathlib import Path
from urllib.request import Request, urlopen

parser=argparse.ArgumentParser()
parser.add_argument("--cache-dir", type=Path, help="Directory holding the explicitly identified snapshots")
parser.add_argument("--registry-live", action="store_true", help="Validate the current official registry JSON only")
args=parser.parse_args()
here=Path(__file__).resolve().parent
meta=json.loads((here/"sources.json").read_text())
i=json.loads((here/"inputs.json").read_text())
w=i["wang2024"]
a=i["li_chinagp"]
if not args.registry_live and not args.cache_dir:
    parser.error("use --cache-dir or --registry-live")
if args.registry_live and args.cache_dir:
    parser.error("choose one verification mode")
out={}
def registry(raw):
    j=json.loads(raw)
    p=j["protocolSection"]; d=p["designModule"]; s=p["statusModule"]; reg=w["registration_public"]
    status={k:s[x]["date"] for k,x in [("start","startDateStruct"),("primary_completion","primaryCompletionDateStruct"),("end","completionDateStruct"),("posted","studyFirstPostDateStruct")]}
    status["submitted"]=s["studyFirstSubmitDate"]
    assert all(status[k]==reg[k] for k in status)
    assert p["identificationModule"]["nctId"]==reg["id"] and s["overallStatus"]=="COMPLETED"
    assert p["eligibilityModule"]["minimumAge"]==str(w["registry_age_note"]["registry_lower_age"])+" Years"
    assert d["designInfo"]["allocation"]=="RANDOMIZED" and d["enrollmentInfo"]["count"]==w["figure1"]["allocated"]
    outcomes=p["outcomesModule"]
    pri=[[x["measure"],x["timeFrame"]] for x in outcomes["primaryOutcomes"]]
    sec=[[x["measure"],x["timeFrame"]] for x in outcomes["secondaryOutcomes"]]
    assert pri==[["Feasibility of implementing the ICOPE program in China","12 months"]]
    assert sec==[[m,"6 months"] for m in ("Independence","Cognition","Vitality","Mobility","Psychological health")]
    return {"minimum_age_year":60,"allocation":"RANDOMIZED","actual_enrollment":d["enrollmentInfo"]["count"],
            "primary":pri,"secondary":sec,"dates":status,"registry_has_results":j["hasResults"],
            "sha256_bytes_read":hashlib.sha256(raw).hexdigest()}

if args.registry_live:
    request=Request(meta["links"]["registration"]["api"], headers={"User-Agent":"ICOPE-public-registry-source-check/1"})
    with urlopen(request,timeout=20) as h: raw=h.read()
    out["clinicaltrials_gov"]=registry(raw)
else:
    files={}
    for name,snap in meta["snapshots"].items():
        f=(args.cache_dir/name).read_bytes()
        digest=hashlib.sha256(f).hexdigest()
        assert digest==snap["sha256"],(name,digest)
        out.setdefault("cached_source_bytes_sha256",{})[name]=digest
        files[name]=f
    out["clinicaltrials_gov"]=registry(files["nct05933798.json"])
    pub=files["oup-tables.txt"].decode()
    t1_labels={"age":"Age (mean (SD))","ADL":"ADL^","MMSE":"MMSE^","BMI":"BMI^","MNA-SF":"MNA-SF^","SPPB":"SPPB^","GDS-5":"GDS-5*","IC decline":"IC Decline^"}
    t2_labels={"ADL":"Physical function (ADL)","MMSE":"Cognition (MMSE)","BMI":"Vitality (BMI)","MNA-SF":"Vitality (MNA-SF)","SPPB":"Mobility (SPPB)","GDS-5":"Psychological health (GDS-5)","IC decline":"IC Decline  |"}
    rows=[re.sub(r"^L\d+: ","",r) for r in pub.splitlines()]
    pairs=r"(\d+\.\d+) \((\d+\.\d+)\)"
    c1,c2,c3=0,0,0
    for label,key in t1_labels.items():
        row=next(s for s in rows if s.startswith(key))
        vals=re.findall(pairs,row); assert len(vals)==8
        for g,x in zip(("all_C","all_I","high_C","high_I"), (2,3,6,7)):
            assert list(vals[x])==w["baseline"][g][label],(g,label,vals)
            c1+=1
    for label,key in t2_labels.items():
        row=next(s for s in rows if s.startswith(key))
        vals=re.findall(pairs,row); assert len(vals)==8
        for g,x in zip(("all_I","all_C","high_I","high_C"), (0,2,4,6)):
            assert list(vals[x])==w["table2_baseline"][g][label]
            c2+=1
            if label in w["table2_followup"][g]:
                assert list(vals[x+1])==w["table2_followup"][g][label]
                c3+=1
    def parts(s):
        return [a.strip().replace("−","-") for a in s.split("|")]
    for k,values in w["adjusted"].items():
        g,lab=k.split("_",1)
        row=next(s for s in rows if s.startswith(t2_labels[lab]))
        lo=5 if g=="all" else 13
        assert parts(row)[lo:lo+4]==values,(k,parts(row))
    pdf=files["oup-pdf-extract.txt"].decode()
    assert "−0.40–0.02" in pdf and re.search(r"−0.44–\s+L41: 0.14",pdf)
    assert "L570: 84.1" in pdf and "L571: (6.15)" in pdf and "L574: 83.6" in pdf and "L575: (5.24)" in pdf
    assert "all primary outcomes" in pub
    out["original_table_pairs_checked"]={"Table 1 matched":c1,"Table 2 baseline":c2,"Table 2 followup":c3}
    out["original_signs_checked"]={"print_pdf_abstract":2,"table2_against_aggregates":len(w["adjusted"])}
    fig=files["oup-fig1.jpeg"]
    assert fig[:3]==b"\xff\xd8\xff"
    out["figure1"]={"verified_format":"JPEG","width":520,"height":488,"count_transcription":"visual / report and inputs; not inferred by hash"}
    raw=files["chinagp-tables.txt"].decode()
    rows=[re.sub(r"^L\d+: ","",x) for x in raw.splitlines()]
    labels={"overall":"内在能力下降","mobility":"运动功能下降","cognition":"认知功能下降","psychology":"心理功能下降","vitality":"活力功能下降"}
    for k, lab in labels.items():
        row=next(s for s in rows if s.startswith(lab+"  |") and len(s.split("|"))==8)
        v=parts(row)
        assert [int(re.match(r"\d+",x)[0]) for x in v[1:5]]==a["table3"][k]["cells"]
        assert v[5:]==a["table3"][k]["printed"]
    assert all(x+"%" in raw for x in a["abstract"])
    assert "378（49.2）" in raw and "72（9.4）" in raw and "608（79.1）" in raw and "497（64.6）" in raw
    out["chinese_journal_original_rows_checked"]=len(labels)
    wh=files["who-2020-and-2023.txt"].decode()
    assert all(x in wh for x in ("aged 80 years","2200 people","1, 3, 6 and 12 months","537 vs 1611"))
    downstream=files["agingmedicine-text.txt"].decode()
    assert all(x in downstream for x in ("33,504","1611 participants","enhancements in physical functions","†10"))
    out["independent_documents_checked"]=["WHO 2020 meeting table 5","WHO 2023 meeting report p26","Aging Medicine section 1 citation [10]"]
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
