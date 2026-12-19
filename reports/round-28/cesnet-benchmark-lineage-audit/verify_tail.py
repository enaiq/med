#!/usr/bin/env python3
"""S25 conditional positive-control: binned normal range and one-cell BH sensitivity."""
import argparse,hashlib,io,json,urllib.request,zipfile
from pathlib import Path
import fitz
import numpy as np
import pandas as pd
from scipy.stats import norm

K="PIOGLITAZONE HYDROCHLORIDE"
PIN="330380a8fa9dd11cde04578e54d756d0837d9090"

def read(name,d,refs):
    src=refs[name]
    if d is not None:
        raw=(d/name).read_bytes()
    else:
        with urllib.request.urlopen(src["url"],timeout=180) as f:
            raw=f.read()
    assert hashlib.sha256(raw).hexdigest()==src["sha256"],name
    return raw

def bh_target(p,host_p,n_missing,fill):
    allp=np.r_[[p],host_p,np.full(n_missing,fill)]
    order=np.argsort(allp)
    pos=np.flatnonzero(order==0)[0]
    q=np.minimum(1.,np.minimum.accumulate((len(order)*allp[order]/np.arange(1,len(order)+1))[::-1])[::-1])
    return {"n":len(allp),"filled_p":fill,"adjusted_p":float(q[pos])}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--source-dir",type=Path)
    a=parser.parse_args()
    refs=json.loads(Path(__file__).with_name("tail-sources.json").read_text())
    with zipfile.ZipFile(io.BytesIO(read("supplement.zip",a.source_dir,refs))) as z:
        pdf=fitz.open(stream=z.read("Figure_S25.pdf"),filetype="pdf")
    with zipfile.ZipFile(io.BytesIO(read(f"authors-{PIN}.zip",a.source_dir,refs))) as z:
        base=f"CESnet-repurposing-{PIN}/result/drug_result/co-essentiality/"
        csv=lambda name:pd.read_csv(io.BytesIO(z.read(base+name)),usecols=["Drug","LUAD"]).set_index("Drug")["LUAD"].dropna()
        raw,q=csv("drug_tc_score_pvalue.csv"),csv("drug_tc_score_fdr.csv")
    ds=pdf[0].get_drawings()
    labels=[(int(v[4]),(v[1]+v[3])/2) for v in pdf[0].get_text("words") if v[4] in ("0","50","100","150","200","250")]
    ys=-np.polyfit(*zip(*labels),1)[0]
    bs=sorted([g["rect"] for g in ds if g.get("fill") and abs(g["fill"][0]-.49765)<.0001
                        and 3.67<=g["rect"].width<=3.69],key=lambda z:z.x0)
    x0=next(g["rect"].x0 for g in ds if g.get("color") and g["color"][0]>.5 and g["color"][1]<.4
            and g["color"][2]<.4 and g["rect"].width<.001)
    centers=np.array([(b.x0+b.x1)/2 for b in bs])
    counts=np.rint([b.height/ys for b in bs]).astype(int)
    mean=float(np.average(centers,weights=counts))
    sd=float(np.sqrt(np.average((centers-mean)**2,weights=counts)))
    h=max(b.width for b in bs)/2
    n=int(counts.sum())
    indices=np.array([b.x0>x0 for b in bs])
    j=int(counts[indices].sum())
    assert sum(n for b,n in zip(bs,counts) if b.x0<=x0<=b.x1)==0
    assert set(raw.index).issubset(q.index)
    missing=len(set(q.index)-set(raw.index))
    mid=float(norm.sf((x0-mean)/sd))
    p_lohi=list(map(float,norm.sf([(x0-mean+h)/(sd-h),(x0-mean-h)/(sd+h)])))
    assert p_lohi[0] < raw.at[K] < p_lohi[1]
    others=raw.drop(K).to_numpy()
    out={"histogram_n":n,"upper_count":j,"observed_archive_raw_p":float(raw.at[K]),
         "observed_archive_adjusted_p":float(q.at[K]),
         "bin_midpoint_normal_tail":mid,"whole_bin_conditional_normal_tail_bounds":p_lohi,
         "raw_luad_table_finite_P":len(raw),"adjustment_luad_table_finite_q":len(q),
         "finite_q_without_archived_raw_P":missing,"conditional_BH":{}}
    for m,p in (("plain_S25",j/n),("plus_one_S25",(j+1)/(n+1))):
        out["conditional_BH"][m]={"substituted_raw_P":p,
                                 "finite_raw_subset":bh_target(p,others,0,0.),
                                 "family_full_absolute_lower_bound":bh_target(p,others,missing,0.),
                                 "family_full_absolute_upper_bound":bh_target(p,others,missing,1.)}
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
