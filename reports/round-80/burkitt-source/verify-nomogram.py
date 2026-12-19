#!/usr/bin/env python3
"""Fit the paper's continuous 3-variable Cox model from the public archive."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from scipy.optimize import minimize

mod=importlib.util.spec_from_file_location("burkitt_audit",Path(__file__).with_name("verify-audit.py"))
audit=importlib.util.module_from_spec(mod)
mod.loader.exec_module(audit)
MATRIX="GSE69051.matrix.gz"
CX="ILMN_1791759"
IL_FIRST="ILMN_1683774"
IL_OTHER="ILMN_2108699"


def cox(t,e,values):
    scale=values.std(axis=0)
    x=(values-values.mean(axis=0))/scale
    event_masks=[]
    for tm in sorted(set(t[e==1])):
        at=t>=tm
        d=(t==tm)&(e==1)
        event_masks.append((at,d,int(d.sum())))
    def fun(beta):
        ex=np.exp(x@beta)
        val=0.
        grad=np.zeros(x.shape[1])
        for at,d,m in event_masks:
            xd=x[d].sum(axis=0)
            exsum,dxsum=ex[at].sum(),ex[d].sum()
            exx=(ex[at,None]*x[at]).sum(axis=0)
            dxx=(ex[d,None]*x[d]).sum(axis=0)
            val+=xd@beta
            grad+=xd
            # Efron treatment of tied failures.
            for j in range(m):
                f=j/m
                den=exsum-f*dxsum
                val-=np.log(den)
                grad-=(exx-f*dxx)/den
        return -val,-grad
    fit=minimize(fun,np.zeros(x.shape[1]),jac=True,method="BFGS",options={"gtol":1e-9})
    assert np.max(np.abs(fun(fit.x)[1]))<1e-6
    lp=x@fit.x
    q=((t[:,None]<t)|((t[:,None]==t)&(e==0))) & (e[:,None]==1)
    concord=((lp[:,None]>lp)&q).sum()
    ties=((lp[:,None]==lp)&q).sum()
    n=int(q.sum())
    return {"n":len(t),"events":int(e.sum()),"c_index":round(float((concord+ties/2)/n),10),
            "comparable_pairs":n,"concordant_pairs":int(concord),"equal_score_pairs":int(ties),
            "coefficients":[round(float(b),7) for b in fit.x/scale]}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--inputs",type=Path,help="optional directory of local raw public matrix")
    o=ap.parse_args()
    raw=(o.inputs/MATRIX).read_bytes() if o.inputs else urlopen(audit.SOURCES[MATRIX],timeout=100).read()
    rs,es=audit.matrix(raw,{CX,IL_FIRST,IL_OTHER})
    t=np.array([float(p.get("follow.up.years","nan")) for p in rs])
    e=np.array([int(p["follow.up.status"]) if "follow.up.status" in p else -1 for p in rs])
    age=np.array([float(p.get("age","nan")) for p in rs])
    path=np.array([p["clinic.diagnosis"].lower().startswith("burkitt lymphoma") for p in rs])
    v=path & np.isfinite(t) & (e>=0) & np.isfinite(age)
    configs={ "age":["Age"], "replicating_probe":["Age",CX,IL_FIRST],
              "alternate_probe":["Age",CX,IL_OTHER], "average_probe":["Age",CX,"IL2RA_probe_average"] }
    base={"Age":age, CX:es[CX],IL_FIRST:es[IL_FIRST],IL_OTHER:es[IL_OTHER],
          "IL2RA_probe_average":np.mean([es[IL_FIRST],es[IL_OTHER]],axis=0)}
    result={}
    for k,columns in configs.items():
        a=np.column_stack([base[c] for c in columns])
        result[k]={ "predictor_order":columns,
                    "negative_time_to_zero":cox(np.maximum(0,t[v]),e[v],a[v]),
                    "exclude_negative_time":cox(t[v&(t>=0)],e[v&(t>=0)],a[v&(t>=0)]) }
    return {"reported_c_index":0.84,"source_sha256":hashlib.sha256(raw).hexdigest(),"models":result}


if __name__=="__main__":
    print(json.dumps(main(),indent=2,sort_keys=True))
