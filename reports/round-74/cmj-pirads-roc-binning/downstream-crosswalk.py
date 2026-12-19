#!/usr/bin/env python3
"""R74 companion: public aggregate source identity and 2x2 replay."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from json import dumps
from pathlib import Path
from urllib.request import urlopen
import xml.etree.ElementTree as E
from scipy.special import betaincinv

BASE="https://pmc-oa-opendata.s3.amazonaws.com/"
SRC=[
 ("PMC4910366.1","PMC4910366.1.xml",62334,"adc38d70ca0fce9f02def8e62df09be568fcd89fb5d5619688d00df65299334f"),
 ("PMC6929472.1","PMC6929472.1.xml",178230,"13f72ae26f21c865bdf926da83abb6847525fb6e4bb2e81a9bef73ea6d76eeea"),
 ("PMC4466371.1","PMC4466371.1.xml",81022,"c09551f2efffce3e2fdd44e8186ff068539d49afec482c832250fec8e333cb71"),
 ("PMC6929472.1","12885_2019_6434_Fig2_HTML.jpg",122525,"0ffc5f4b51fdd2b8d7a93e46774489bb61d304f429e4c7320b6abd129c1b202f")
]

def read(entry,p):
 ver,name,size,h=entry
 if p:
  a=(p/name).read_bytes()
 else:
  for i in range(3):
   try:
    with urlopen(BASE+ver+"/"+name,timeout=30) as f:a=f.read()
    break
   except OSError:
    if i==2:raise
 assert len(a)==size and sha256(a).hexdigest()==h
 return a

def text(e):
 return " ".join("".join(e.itertext()).split())

def table(doc,id):
 return doc.find(".//table-wrap[@id='"+id+"']")

def rowlist(e):
 return [[text(x) for x in r] for r in e.findall(".//tr")]

def ci(q,n):
 return [float(f"{betaincinv(q,n-q+1,.025):.12g}"),float(f"{betaincinv(q+1,n-q,.975):.12g}")]

def stats(tp,fn,fp,tn):
 n=tp+fn+fp+tn
 return {"TP_FN_FP_TN":[tp,fn,fp,tn],"n":n,"cancer_fraction":float(f"{(tp+fn)/n:.12g}"),
         "sensitivity":float(f"{tp/(tp+fn):.12g}"),"specificity":float(f"{tn/(tn+fp):.12g}"),
         "exact_CI_for_sensitivity":ci(tp,tp+fn),"exact_CI_for_specificity":ci(tn,tn+fp)}

def main():
 p=ArgumentParser(description=__doc__);p.add_argument("--source-dir",type=Path);z=p.parse_args()
 with ThreadPoolExecutor(max_workers=4) as pool:
  a,b,c,d=pool.map(lambda s:read(s,z.source_dir),SRC)
 A,B,C=map(E.fromstring,[a,b,c])
 t=table(B,"Tab1")
 w=next(r for r in t.findall(".//tr") if len(r) and text(r[0]).startswith("Wang(2016)"))
 fk=w.find(".//xref")
 assert fk.get("rid")=="CR23"
 ref=B.find(".//ref[@id='CR23']")
 dois=[x.text for x in ref.findall(".//pub-id") if x.get("pub-id-type")=="doi"]
 assert dois==["10.4103/0366-6999.183419"]
 assert dois[0] in [x.text for x in A.findall(".//article-id") if x.get("pub-id-type")=="doi"]
 assert "10.1371/journal.pone.0130207" in [x.text for x in C.findall(".//article-id") if x.get("pub-id-type")=="doi"]
 head=[text(v) for v in t.find(".//thead/tr")]
 vals=[text(v) for v in w]
 meta_identity=dict(zip(head,vals))
 assert vals[1:5]==["2002–2009","586","FB","70"] and vals[5]=="26–91" and vals[11]=="3"
 ct=text(A.find("body"));cp=text(C.find("body"))
 for p in ("December 2011 to January 2013","133 consecutive patients","798 regions","1.5T MRI System","range: 0.2–19.8 ng/ml"):
  assert p in ct
 for p in ("Between July 2002 and December 2009","586 patients had biopsy within three months",
           "1.5 T MR scanner","the analysis was based on the overall prostate as a unit",
           "score 1–2 of PI-RADS were considered negative findings and score 3–5 were considered positive findings",
           "11.11 ng/ml (range: 0.02–9474.00)"):
  assert p in cp
 p2015=table(C,"pone.0130207.t003")
 known_rows=[k for k in rowlist(p2015) if k[0] in ("1","2","3","4","5")]
 counts=[(int(k[0]),int(k[-2]),int(k[-1])) for k in known_rows]
 psa_known=[(int(k[0]),int(k[-2])-int(k[11]),int(k[-1])-int(k[12])) for k in known_rows]
 known_tp=sum(d for i,n,d in psa_known if i>=3)
 known_fp=sum(n-d for i,n,d in psa_known if i>=3)
 known_all_from_three_strata=stats(known_tp,sum(d for i,n,d in psa_known)-known_tp,known_fp,sum(n-d for i,n,d in psa_known)-known_fp)
 assert known_all_from_three_strata["TP_FN_FP_TN"]==[331,8,80,163]
 assert sum(n for _,n,c in counts)==586 and sum(c for _,n,c in counts)==340
 perf=next(a for a in rowlist(table(B,"Tab2")) if a[0]=="Wang(2015)")
 meta=stats(*[int(perf[i]) for i in (5,4,6,3)])
 scores={}
 for i in range(2,6):
  tp=sum(c for k,n,c in counts if k>=i)
  fp=sum(n-c for k,n,c in counts if k>=i)
  scores[i]=stats(tp,340-tp,fp,246-fp)
 assert meta["TP_FN_FP_TN"]==[332,8,53,200]
 assert scores[3]["TP_FN_FP_TN"]==[332,8,81,165]
 assert [i for i,z in scores.items() if z["TP_FN_FP_TN"][:2]==meta["TP_FN_FP_TN"][:2]]==[3]
 assert [round(x,2) for x in meta["exact_CI_for_sensitivity"]]==[.95,.99]
 assert [round(x,2) for x in meta["exact_CI_for_specificity"]]==[.74,.84]
 print(dumps({"meta_2019_table_1_label_and_reference":{"citation_target_DOI":dois[0],"extracted_row":meta_identity},
              "meta_2019_table_2_Wang2015_as_printed":perf,"meta_2019_calculated_from_2x2":meta,
              "PLOS_2015_table_3_score_total_patient_n_pathology_positive":counts,
              "PLOS_2015_all_plausible_intermediate_integer_cutoffs":scores,
              "PLOS_2015_PSA_known_only_cutoff_3_n582":known_all_from_three_strata,
              "Figure2_manual_readback":{"label":"Wang/2014","sensitivity_pct_CI":[98,95,99],"specificity_pct_CI":[79,74,84]},
              "both_2015_and_2016_original_MRI_strength_Tesla":1.5},sort_keys=True,indent=2,ensure_ascii=False))

if __name__=="__main__":
 main()
