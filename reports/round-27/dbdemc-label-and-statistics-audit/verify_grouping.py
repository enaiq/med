#!/usr/bin/env python3
"""Aggregate public GEO probe effects; no sample identifiers are emitted."""
import argparse,csv,gzip,hashlib,io,json,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata

def load(name,directory,sources):
    s=sources[name]
    if directory is None:
        req=urllib.request.Request(s["url"],headers={"User-Agent":"Public literature audit / dbDEMC source cohort"})
        with urllib.request.urlopen(req,timeout=120) as f:
            b=f.read()
    else:
        b=(directory/name).read_bytes()
    assert hashlib.sha256(b).hexdigest()==s["sha256"],name
    return b

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    args=p.parse_args()
    src=json.loads(Path(__file__).with_name("grouping-sources.json").read_text())
    def get(n): return load(n,args.source_dir,src)
    txt=gzip.decompress(get("GSE159959.matrix.gz")).decode().replace("\r\n","\n")
    head, data=txt.split("!series_matrix_table_begin\n")
    samples=list(csv.reader([next(ln for ln in head.splitlines() if ln.startswith('!Sample_characteristics_ch1\t"tissue:'))],delimiter="\t"))[0][1:]
    tab=pd.read_csv(io.StringIO(data.split("!series_matrix_table_end")[0]),sep="\t",dtype={"ID_REF":str}).set_index("ID_REF")
    plat=get("GPL29277.soft").decode().replace("\r\n","\n").split("!platform_table_begin\n")[1].split("!platform_table_end")[0]
    grid=pd.read_csv(io.StringIO(plat),sep="\t",dtype=str).set_index("ID")["miRNA_ID"]
    tab.index=grid.reindex(tab.index).values
    full=tab.loc[tab.index.fillna("").str.startswith("hsa-")]
    base=full.dropna()
    assert base.shape==(848,12)
    v=base.to_numpy()
    ref=np.sort(v,axis=0).mean(axis=1)
    ranks=range(1,len(ref)+1)
    qn=np.stack([np.interp(rankdata(v[:,j]),ranks,ref) for j in range(v.shape[1])],axis=1)
    table=pd.read_csv(io.BytesIO(get("MiRExpAll.tsv")),sep="\t")
    observed=table.query("ExperimentID=='EXP00588'").set_index("miRNA_ID").logFC
    source_raw=[]
    for k in observed.index:
        label=k if k in base.index else next(a for a in base.index if a.split("/")[0]==k)
        assert (base.index==label).sum()==1
        source_raw.append(label)
    case=np.array(["normal myometrium" not in a for a in samples])
    solo=np.array(["solitary" in a for a in samples])
    out={"published_effects":len(observed),"candidate_outputs":{},"all_human_probes":len(full),
         "complete_human_probes":len(base),"GEO_combined_probes":[a for a,b in zip(source_raw,observed.index) if a!=b]}
    for name,m in [("original_GEO_values",v),("quantile_normalized_over_all_12",qn)]:
        results={}
        for label,keep in [("all_6_pairs",np.ones(len(case),dtype=bool)),("three_solitary_pairs",solo),("three_multiple_pairs",~solo)]:
            lhs=m[:,case&keep].mean(axis=1)
            rhs=m[:,~case&keep].mean(axis=1)
            pred=pd.Series(lhs-rhs,index=base.index).loc[source_raw].to_numpy()
            delta=pred-observed.to_numpy()
            results[label]={"case":int((case&keep).sum()),"control":int((~case&keep).sum()),
                            "r":round(float(np.corrcoef(pred,observed)[0,1]),9),
                            "mae":round(float(np.mean(abs(delta))),9),
                            "max_abs_deviation":round(float(np.max(abs(delta))),9),
                            "direction_matches":int((pred*observed>0).sum())}
        out["candidate_outputs"][name]=results
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
