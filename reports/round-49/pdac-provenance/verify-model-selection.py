#!/usr/bin/env python3
"""Recompute SEMet's published ranking after removing redundant benchmark views."""
import argparse,hashlib,io,json,re,zipfile
from pathlib import Path
import openpyxl
pa=argparse.ArgumentParser()
pa.add_argument("input")
pa.add_argument("provenance_json")
a=pa.parse_args()
d=Path(a.input)
f=d/"semet-supp-final.zip"
def sha(path):
    with path.open("rb") as g:return hashlib.file_digest(g,"sha256").hexdigest()
def inner(z,n):
    b=z.read(f"s1/Supplementary Table S{n}.xlsx")
    wb=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    return iter(wb.active.values),hashlib.sha256(b).hexdigest()
with zipfile.ZipFile(f) as z:
    c,hash2=inner(z,2)
    next(c);next(c)
    cohort=next(c)[1:12]
    count=[int(re.match(r"\d+",v)[0]) for v in next(c)[1:12]]
    t,hash12=inner(z,12)
    next(t);header=next(t)
    rows=list(t)
expected_names=("TCGA-PAAD","PACA-AU-Seq","PACA-CA-Seq","E-MTAB-6134","GSE62452","GSE28735",
                "GSE78229","GSE79668","GSE85916","CPTAC-PDAC")
assert tuple(header[1:-1])==expected_names
assert len(rows)==188 and len({x[0] for x in rows})==188
by_name={x[0]:dict(zip(header[1:-1],x[1:-1])) for x in rows}
batch=tuple(header[1:-1])
original=[]
for model,cidx in by_name.items():
    assert all(.3<=v<=.85 for v in cidx.values())
    original.append((model,sum(cidx.values())/len(cidx)))
old=dict(original)
assert max(abs(x[-1]-old[x[0]]) for x in rows)<1e-12
orig_top=max(original,key=lambda x:x[1])[0]
def rank(drop):
    keep=[x for x in batch if x not in drop]
    avg={mod:sum(pts[k] for k in keep)/len(keep) for mod,pts in by_name.items()}
    sorted_=sorted(avg,key=lambda k:(-avg[k],k))
    return {"retained":[k for k in keep],"dropped":list(drop),"n_model_rows":len(avg),
        "published_winner_reweighted":{"name":orig_top,"mean":avg[orig_top],
          "competition_rank":sum(x>avg[orig_top]+1e-14 for x in avg.values())+1},
        "top6":[{"method":k,"mean":avg[k],"published_mean":old[k]} for k in sorted_[:6]]}
decl={"all_10":rank([]),"drop_nci_child_series":rank(["GSE28735","GSE78229"]),
      "drop_brussels_child_only":rank(["GSE85916"]),
      "drop_three_redundant_views":rank(["GSE28735","GSE78229","GSE85916"])}
v=json.loads(Path(a.provenance_json).read_text())
cbc=dict(zip(cohort,count))
nci_total=sum(cbc[x] for x in ("GSE62452","GSE28735","GSE78229"))
nci_union=v["nci"]["known_survival_union_in_parent_GSM_namespace"]
brussels_n=v["brussels"]["survival_eligible_overlap"]
meta_n=1295
theor={"published_meta_n":meta_n,"sum_of_11_published_source_n":sum(count),"source_constituent_counts":cbc,
      "nci_finite_endpoint_roles_sum":nci_total,"nci_unique_finite_endpoint_parent_keys":nci_union,
      "maximum_unique_source_units_from_three_confirmed_overlaps":sum(count)-(nci_total-nci_union)-brussels_n,
      "minimum_repeated_patient_rows_remaining":meta_n-(sum(count)-(nci_total-nci_union)-brussels_n)}
jtm={"original_four_fig4_risk_rows":{"GSE28735":42,"GSE62452":65,"GSE78229":49,"GSE85916":79},
     "pooled_fig4E_risk_rows":[93,93],"pooled_fig4J_auc":[.690,.681,.760],
     "maximum_unique_source_units_under_four_fig4_cohorts":nci_union+79,
     "minimum_repeated_patient_rows_remaining_from_source_sizes":186-nci_union-79,
     "interpretation":"Conditional on published source cohort scopes and displayed risk units."}
res={"fig2_and_s12_algorithm_sensitivity":decl,"theranostics_semet_meta_cohort_bound":theor,
     "jtm_fig4_pooled_bound":jtm,
     "original_source_file_sha256":{"theranostics_supplement_zip":sha(f),"theranostics_S2_inside_zip":hash2,"theranostics_S12_inside_zip":hash12,"theranostics_Fig2":sha(d/"semet-fig2-final.jpg"),"jtm_Fig4":sha(d/"ch-fig4.jpg")}}
print(json.dumps(res,indent=2,sort_keys=True,allow_nan=False))
