"""R220: reproduce published cohort margins and candidate axis assignments."""
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path

D=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def trans(c):
    tp,fn,tn,fp=c
    return [tp,fp,tn,fn]

def evaluation(c):
    tp,fn,tn,fp=c
    n=sum(c); path=[tp+fn,tn+fp]; pred=[tp+fp,tn+fn]
    obs=F(tp+tn,n); exp=F(path[0]*pred[0]+path[1]*pred[1],n*n)
    return {"matrix_TP_FN_TN_FP":c,"path_pair":path,"assessment_pair":pred,
      "se":float(F(tp,path[0])),"sp":float(F(tn,path[1])),
      "ppv":float(F(tp,pred[0])),"npv":float(F(tn,pred[1])),
      "accuracy":float(obs),"kappa":float((obs-exp)/(1-exp))}

def gu(r):
    literal=[]
    old=[x["id"] for x in r["rows"]]
    for z in r["rows"]:
        tp,p=z["se"]
        tn,n=z["sp"]
        c=[tp,p-tp,tn,n-tn]
        assert sum(c)==p+n==z["n"]==z["acc"][1]
        assert tp+tn==z["acc"][0]
        literal.append(c)
    assert sum(literal[0])==r["n_full"]==sum(literal[1])+sum(literal[2])
    checked=[]
    for swapped in product([False,True],repeat=3):
        m=[trans(c) if swap else c for c,swap in zip(literal,swapped)]
        marg=[evaluation(c)["path_pair"] for c in m]
        sub=[a+b for a,b in zip(marg[1],marg[2])]
        checked.append({"swapped_in_source_row_order":swapped,"whole_path_margin":marg[0],
          "MRI_subgroups_path_margin":sub,"exhaustive_partition_margins_match":marg[0]==sub})
    success=[x for x in checked if x["exhaustive_partition_margins_match"]]
    assert len(success)==1 and success[0]["swapped_in_source_row_order"]==(True,True,True)
    out={}
    for label,c in zip(old,literal):
        l=evaluation(c); t=evaluation(trans(c))
        assert l["accuracy"]==t["accuracy"] and l["kappa"]==t["kappa"]
        assert l["se"]==t["ppv"] and l["sp"]==t["npv"]
        out[label]={"as_printed_metrics":l,"reference_and_assessment_axis_swapped":t}
    return {"variants":checked,"per_assessment":out,"unique_partition_compatible_axis_swap":success[0]}

def dalian(r):
    n=r["n_path_reference"]; e=F(1,20)
    targets=[F(r[key]) for key in ("se_print_percent","sp_print_percent","npv_print_percent")]
    hit=[]
    for p in range(1,n):
        b=n-p
        for tp,tn in product(range(p+1),range(b+1)):
            fn=p-tp; fp=b-tn
            if not tn+fn: continue
            vals=[100*F(tp,p),100*F(tn,b),100*F(tn,tn+fn)]
            if all(abs(x-y)<=e for x,y in zip(vals,targets)):
                hit.append([tp,fn,tn,fp])
    assert hit==[[5,3,61,4]]
    return {"path_reference_n":n,"matrix_candidates":hit,"metrics":evaluation(hit[0])}

if __name__=="__main__":
    print(json.dumps({"gu":gu(D["gu"]),"dalian":dalian(D["dalian"])},
      indent=2,ensure_ascii=False,sort_keys=True))
