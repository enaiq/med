#!/usr/bin/env python3
"""Re-extract evidence from public source bytes in --cache."""
import argparse, hashlib, json, re, subprocess
from pathlib import Path

HERE=Path(__file__).parent
p=argparse.ArgumentParser()
p.add_argument("--cache",type=Path,default=HERE/"../raw")
p.add_argument("--emit-inputs",action="store_true")
a=p.parse_args()
RA=a.cache
names=["npi_agitation","npi_total","aberrant_motor","irritability","npi4a","npi4d",
       "distress_agitation","distress_total","caregiver_strain","cornell_depression",
       "ADCS_CGIC","PGI_C","QOL_patient","QOL_caregiver","ADCS_ADL","MMSE","ADAS_Cog"]
patt=r'^(Stage [12]|10 wk)[af]?\s+(\d+)\s+(\d+)\s+(.+)$'
trip=r'(-?\d+\.\d+) \((-?\d+\.\d+) to (-?\d+\.\d+)\)'
src=subprocess.check_output(["pdftotext","-f","7","-l","8","-layout",str(RA/"jama-print.pdf"),"-"],text=True)
out=[]
for i,pg in enumerate(src.split("\f")[:2],7):
    for ln in pg.splitlines():
        ln=ln.strip().replace("−","-")
        if ln.startswith("Abbreviations:"):break
        m=re.match(patt,ln)
        if m: out.append({"page":i,"domain":names[len(out)//3],"window":m[1],"n":[int(m[2]),int(m[3])],
                           "trips":re.findall(trip,m[4])})
assert len(out)==51 and sum(bool(r["trips"]) for r in out)==49

N=json.loads((RA/"NCT01584440.json").read_text())
R=N["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
A=R[0]["analyses"]
assert R[0]["type"]=="PRIMARY" and "Agitation/Aggression" in R[0]["title"]
assert [(x["paramType"],x["paramValue"]) for x in A] == [
 ("Ordinary Least Squares (OLS) Z-statistic","-1.50"),
 ("ANCOVA Least Squares Mean Difference","-1.50"),("ANCOVA Least Squares Mean Difference","-1.59")]
F=lambda x:[int(t["value"]) for t in x["denoms"][0]["counts"]]
assert F(R[0])==[125,93] and F(R[1])==[152,127]
q=next(z for z in R if z["title"].startswith("Change in the Quality of Life"))
v=next(z["paramValue"] for z in q["analyses"] if z.get("estimateComment")=="Caregiver: Day 70")
assert v=="-1.06"
ref=N["protocolSection"]["statusModule"]["resultsFirstPostDateStruct"]["date"]
Z=[{"outcome_index":i,"analysis_index":k,"z":g["paramValue"],"p":g["pValue"]}
   for i,r in enumerate(R) for k,g in enumerate(r.get("analyses",[])) 
   if "Z-statistic" in g.get("paramType","") and g.get("pValue")]
raw=lambda page1,page2:subprocess.check_output(["pdftotext","-f",str(page1),"-l",str(page2),"-layout",str(RA/"jama-print.pdf"),"-"],text=True)
assert "−3.95" in raw(1,4)
S=json.loads((RA/"nrr-bioc.json").read_text())[0]["documents"][0]["passages"]
W=next(x["text"] for x in S if "NCT0158440)" in x["text"])
assert all(k in W for k in ("152 subjects","127 subjects","P < 0.001","8.6% vs. 3.9%"))
inputs={"jama_table_2_3_columns":out,"register_OLS_coefficients":Z,"registry_QOL_difference":v,
        "registry_result_posted":ref,"jama_SPCD_z":"-3.95","j_stage1_assigned_ap":[93,127],
        "j_stage1_efficacy_ap":[93,125],"j_stage2_rerandomized_ap":[59,60],
        "j_stage2_nonresponder_ap":[44,45],"j_stage2_responder_ap":[15,15],
        "j_stage1_treatment_continuing":83,"j_10_week_analysis_ap":[93,66],
        "j_ever_exposed_ap":[152,127],"j_ever_exposed_events_ap":{"TEAE":[93,55],"falls":[13,5],"serious":[12,6]},
        "j_discrete_counts":{"randomized":220,"mITT":218,"completed":194},
        "NRR_literal_record_id":"NCT0158440","NRR_efficacy_printed_group_sizes":[152,127]}
if a.emit_inputs:
    print(json.dumps(inputs,indent=2,ensure_ascii=False))
else:
    assert json.dumps(json.loads((HERE/"inputs.json").read_text()),sort_keys=True)==json.dumps(inputs,sort_keys=True)
    source=json.loads((HERE/"sources.json").read_text())["files"]
    for item in source:
        b=(RA/item["file"]).read_bytes()
        assert item["bytes"]==len(b) and hashlib.sha256(b).hexdigest()==item["sha256"],item
    print(json.dumps({"exact_hashes":len(source),"checks":["JAMA every numeric Table 2 interval reproduced from physical PDF pages 7/8",
          "NCT first analyses and all OLS z/p fields","NCT caregiver QoL day70−1.06","NRR exact ID and exposure counts"]},indent=2))
