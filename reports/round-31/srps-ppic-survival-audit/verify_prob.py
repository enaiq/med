"""Source-bound audit of published SRPS fold CSV probability encoding."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from urllib.request import Request, urlopen
import csv, io, json, re, tarfile, zipfile
import numpy as np

SOURCES=json.loads(Path(__file__).with_name("prob-sources.json").read_text())
MARKERS=np.array([10**6,10**4,10**2],dtype=int)

def load(name,p):
    s=SOURCES["frozen"][name]
    if p:
        raw=(p/name).read_bytes()
    else:
        with urlopen(Request(s["url"],headers={"User-Agent":"published-statistics-audit/1.0"}),timeout=90) as f:
            raw=f.read()
    if sha256(raw).hexdigest()!=s["sha256"]:
        raise ValueError(f"Frozen source changed: {name}")
    return raw

def archived(raw):
    d=defaultdict(dict)
    with tarfile.open(fileobj=io.BytesIO(raw),mode="r:") as H:
        for m in H.getmembers():
            z=re.fullmatch(r"data/model_explaination/models/seed(\d+)/([^/]+)/fold-(\d+)\.csv",m.name)
            if not z: continue
            seed,f,fold=z.groups()
            if f.startswith("SRPS_"): k="SRPS"
            elif f.startswith("SourceOnly_"): k="DNN"
            else: continue
            # No case identifier is retained or printed by this appendix.
            d[k,int(seed)][int(fold)]=[{k:r[k] for k in ("cohort","assignment","prob","OS",
                "DFS","status","recurrence")} for r in csv.DictReader(io.StringIO(H.extractfile(m).read().decode()))]
    return d

def digits(x):
    return np.array([x//10000,(x//100)%100,x%100]).T

def cpair(T,E,score):
    e=E==1
    ok=((T[:,None]<T[None,:])|((T[:,None]==T[None,:])&(~e[None,:])))&e[:,None]
    s=score[None,:]-score[:,None]
    n=int(ok.sum())
    good=int(((s>0)&ok).sum())
    ties=int(((s==0)&ok).sum())
    return {"concordance":(good+.5*ties)/n, "comparable_pairs":n,"tied_prediction_pairs":ties}

def checks(code):
    assert "prob_code = prob_code * 100 + np.floor(probs[:, subtype] * 100) / 100." in code
    assert "all_probs.append(prob_code*100)" in code
    assert "prob_codes[prob_codes == 100**subtype_num] = 100**subtype_num - 1" in code
    assert "concordance_index(" not in code
    naive=digits(MARKERS).tolist()
    assert naive==[[100,0,0],[1,0,0],[0,1,0]]
    assert digits(np.where(MARKERS==10**6,999999,MARKERS)).tolist()==[[99,99,99],[1,0,0],[0,1,0]]
    assert cpair(np.array([3.,4.]),np.array([1,0]),np.array([-40,40]))["concordance"]==1.
    assert cpair(np.array([3.,4.]),np.array([1,0]),np.array([0,0]))["concordance"]==.5
    assert cpair(np.array([3.,4.]),np.array([1,0]),np.array([40,-40]))["concordance"]==0.
    return {"boundary_codes":MARKERS.tolist(),
            "raw_decoded_digits":naive,
            "digits_after_source_first_sentinel_clamp":
                digits(np.where(MARKERS==10**6,999999,MARKERS)).tolist()}

def main():
    p=ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    a=p.parse_args()
    inputs={k:load(k,a.source_dir) for k in SOURCES["frozen"]}
    with zipfile.ZipFile(io.BytesIO(inputs["code.zip"])) as z:
        src=z.read(f"SRPS-{SOURCES['author_commit']}/scripts_py/evaluating.py").decode()
    toy=checks(src)
    allm=archived(inputs["author-data-download"])
    assert len(allm)==10 and sum(len(v) for v in allm.values())==50
    res=defaultdict(lambda:{"n":0,"overflow":0,"overflow_by_SI_SII_SIII":np.zeros(3,dtype=int),
                            "corrected":defaultdict(list),"clamp_then_regular_digits":defaultdict(list)})
    for (model,seed),folds in sorted(allm.items()):
        assert seed in range(5) and list(sorted(folds))==list(range(5))
        recs=[r for j in range(5) for r in folds[j]]
        for j,co in [(0,"Jiang"),(1,"Gao")]:
            cohort=[r for r in recs if int(float(r["cohort"]))==j]
            assign=np.array([int(r["assignment"]) for r in cohort])
            orig=np.array([float(r["prob"]) for r in cohort])
            c=np.rint(orig).astype(int)
            assert np.max(np.abs(c-orig)) < 0.5
            unpack=digits(c)
            # Three finite unit-sum probabilities give three quantized digits
            # with sum approximately 100 and each digit at most 99, except
            # when a digit of exactly 100 has carried into the previous digit.
            bad=(unpack.max(axis=1)>99)|(unpack.sum(axis=1)<97)
            assert np.all(c[bad]==MARKERS[assign[bad]])
            assert not (c[~bad]==MARKERS[assign[~bad]]).any()
            repaired=unpack.copy(); repaired[bad]=0
            repaired[np.flatnonzero(bad),assign[bad]]=100
            simple=digits(np.where(c==10**6,10**6-1,c))
            one=res[model,co];one["n"]+=len(c)
            one["overflow"]+=int(bad.sum())
            one["overflow_by_SI_SII_SIII"]+=np.bincount(assign[bad],minlength=3)
            for time, event in [("OS","status"),("RFS","recurrence")]:
                T=np.array([float(r["OS" if time=="OS" else "DFS"]) for r in cohort])
                E=np.array([int(float(r[event])) for r in cohort])
                one["corrected"][time].append(cpair(T,E,repaired[:,0]-repaired[:,2]))
                one["clamp_then_regular_digits"][time].append(cpair(T,E,simple[:,0]-simple[:,2]))

    out={}
    for (model,co),r in sorted(res.items()):
        u=out.setdefault(model,{})
        each={k:{"by_seed":v,"mean":float(np.mean([v1["concordance"] for v1 in v]))}
              for k,v in r["corrected"].items()}
        plain={k:{"by_seed":v,"mean":float(np.mean([v1["concordance"] for v1 in v]))}
               for k,v in r["clamp_then_regular_digits"].items()}
        u[co]={"repeated_heldout_records":r["n"],"overflow_count":r["overflow"],
               "overflow_counts_SI_SII_SIII":r["overflow_by_SI_SII_SIII"].tolist(),
               "C_index_after_boundary_recovery_in_quantized_archive":each,
               "C_index_after_source_first_boundary_clamp_then_regular_decode":plain}
    print(json.dumps({"models":out,"fold_files":sum(len(v) for v in allm.values()),
                      "synthetic_encoding":toy},sort_keys=True,indent=2))

if __name__=="__main__":
    main()
