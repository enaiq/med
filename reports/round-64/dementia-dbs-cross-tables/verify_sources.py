#!/usr/bin/env python3
"""读取下载的原件、核对证据快照并重建公开汇总输入。需要 Poppler pdftotext。"""
from xml.etree import ElementTree as E
from pathlib import Path
from hashlib import sha256
import argparse
import json
import re
import subprocess

here=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument("--source-dir",type=Path,required=True)
p.add_argument("--strict-bytes",action="store_true")
args=p.parse_args()
d=args.source_dir
manifest=json.loads((here/"sources.json").read_text())
status={}
for f in manifest["snapshots"]:
    z=sha256((d/f["filename"]).read_bytes()).hexdigest()
    status[f["filename"]]={"sha256":z,"snapshot_bytes_equal":z==f["sha256"]}
assert not args.strict_bytes or all(v["snapshot_bytes_equal"] for v in status.values())
a=E.parse(d/"lozano.xml")
b=E.parse(d/"xu.xml")
c=E.parse(d/"6518401.xml")
rg=json.loads((d/"nct01608061.json").read_text())
s=lambda e:' '.join(''.join(e.itertext()).split()) if e is not None else ""
r=lambda d,id:[[s(c).replace("–","-").replace("−","-") for c in t] for t in d.findall(f'.//table-wrap[@id="{id}"]//tr')]
means3=r(a,"jad-54-jad160017-t003")
means4=r(a,"jad-54-jad160017-t004")
pair=lambda o:[v.strip() for v in o.split('±')]
p3={q[0]:{"6":{"off":pair(q[3]),"on":pair(q[4]), "p":q[5]},"12":{"off":pair(q[6]),"on":pair(q[7]),"p":q[8]}} for q in means3[2:]}
p4={}
for row in means4[4:]:
 if row[0]: name=row[0]
 if row[1] not in ("% Change 6","% Change 12"):continue
 q={"y_off":[int(row[2]),*pair(row[3])],"y_on":[int(row[4]),*pair(row[5])],"y_p":row[6],
    "o_off":[int(row[7]),*pair(row[8])],"o_on":[int(row[9]),*pair(row[10])],"o_p":row[11]}
 p4.setdefault(name,{})[row[1].split()[-1]]=q
p4["Occipital Cortex (Cuneus)"]=p4.pop("Occipital (Cuneus)")
t2=r(b,"cns70285-tbl-0002");t3=r(b,"cns70285-tbl-0003");t4=r(b,"cns70285-tbl-0004");t5=r(b,"cns70285-tbl-0005")
xu3={}
for row in t3[2:]:
 if len(row)!=12: continue
 if row[0] in ("NBM‐DBS","f‐DBS"):
  k=row[0].split('‐')[0]
 else:
  k="all"
  name=row[0]
 xu3.setdefault(name,{})[k]={"base":pair(row[1]), "followup":{str(m):[pair(row[i]),row[i+1]] for i,m in zip(range(2,12,2),[1,3,6,9,12])}}
xu4={}
for row in t4[1:]:
 if len(row)!=8:continue
 if row[0] in ("NBM‐DBS","f‐DBS"):
  k=row[0].split('‐')[0]
  xu4.setdefault(name,{})[k]=[pair(q) for q in row[1:7]]
 else:
  name=row[0]
xu5={}
for row in t5[1:]:
 if len(row)==5 and re.fullmatch(r"[0-9]+ month",row[0]): row=["",*row]
 if len(row)!=6 or not re.fullmatch(r"[0-9]+ month",row[1]):continue
 if row[0]:name=row[0]
 xu5.setdefault(name,{})[row[1].split()[0]]={"NBM":pair(row[2]),"f":pair(row[3]),"f_minus_NBM":row[4].split()[0],"p":row[5]}
out={"lozano_table3_all":p3,"lozano_table4_strata":p4,
 "xu_sex":{"abstract":[12,8],"table2_f": [10,4],"table2_NBM":[1,5],"table2_total":[11,9]},
 "xu_table3_paired_followup":xu3,"xu_table4_arm_followup":xu4,"xu_table5_arm_deltas":xu5,
 "fitted_2year_table2":r(c,"T2"),
 "registry_outcomes":[{"role":k,"measures":[[t["measure"],t["timeFrame"]] for t in v]} for k,v in rg["protocolSection"]["outcomesModule"].items()],
 "registry_flow":rg["resultsSection"]["participantFlowModule"]["periods"]}
assert out==json.loads((here/"inputs.json").read_text())

def page(name,num):
    return subprocess.check_output(["pdftotext","-f",str(num),"-l",str(num),"-layout",
                                    str(d/name),"-"],stderr=subprocess.DEVNULL).decode().replace("−","-").replace("–","-")

lo6=page("lozano.pdf",6);lo8=page("lozano.pdf",8)
assert "Parietal Association Cortex" in lo6 and "-10.9" in lo6 and "12.7" in lo6
assert len(re.findall(r"-13\.70\s*±\s*7\.62\s+13\s+19\.87\s*±\s*12\.20\s+0\.(?:55|02)",lo8))==2
xb1=page("xu-original.pdf",1);xb6=page("xu-original.pdf",6)
assert "12 males and eight females" in " ".join(xb1.split())
assert "11 males and nine females" in " ".join(xb6.split())
xb7=page("xu-original.pdf",7)
assert re.search(r"Male\s+11\s+10\s+1",xb7) and re.search(r"Female\s+9\s+4\s+5",xb7)
xb9=page("xu-original.pdf",9);xb10=page("xu-original.pdf",10)
xb11=page("xu-original.pdf",11);xb12=page("xu-original.pdf",12);xb13=page("xu-original.pdf",13)
assert "7.29 ± 4.16" in xb9 and "7.29 ± 4.16" in xb11
assert re.search(r"3\s*month\s+3\.00\s*±\s*2\.61\s+1\.57\s*±\s*1\.09\s+-1\.00",xb13)
assert "49.50 ± 11.70" in xb10 and "50.05 ± 10.92" in xb10 and "50.05 ± 10.92" in xb12
assert "11.29 ± 1.38" in xb10 and "11.29 ± 1.68" in xb11
assert "not different from the baseline" in s(b.find(".//body"))
intro=s(c.find('.//sec[@id="S6"]'))
assert "At 6 months" in intro and "(1–5%) decreases" in intro
assert "post hoc" in s(c.find(".//body"))
assert "post-hoc" in s(a.find(".//body")) and "aged≥65" in s(a.find(".//body")).replace("aged ≥65","aged≥65")
dc=(d/"dxy.html").read_text(encoding="utf-8")
assert "逆转轻度" in dc and "认知功能下降减缓" in dc and "42 例轻度 AD 患者" in dc
assert "27567810" in s(a.find(".//article-meta"))
print(json.dumps({"sources":status,"readable_evidence":{
  "complete_inputs_recreated_from_publisher_xml_and_registration":True,
  "lozano_printed_table3_and_table4":True,"leoutsakos_6_month_quote_and_age_post_hoc":True,
  "xu_abstract_results_and_pdf_tables2_3_4_5":True,
  "dxy_date_and_cognition_claim_from_original":True}},ensure_ascii=False,indent=2))
