"""Audit the published brain-meningioma aggregate values next to this script."""
import json
from fractions import Fraction as F
from functools import lru_cache
from math import exp, log, log1p
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))


def digits(s):
    return len(s.partition(".")[2])


def shown(x, ds):
    a = 10**ds
    g = x*a + F(1, 2)
    t = g.numerator // g.denominator
    return str(t) if not ds else f"{t//a}.{t%a:0{ds}d}"


def fit(x, s):
    return shown(x, digits(s)) == s


@lru_cache(None)
def possible(n, s, factor):
    """Selected numerator count for a fixed n via exact decimal bounds."""
    mid = F(s)/factor
    half = F(1, 2*(10**digits(s))*factor)
    l, u = (mid-half)*n, (mid+half)*n
    lo = max(0, -(-l.numerator//l.denominator))
    hi = min(n, -(-u.numerator//u.denominator)-1)
    return tuple(range(lo, hi+1))


def minimum(s, factor, cap=2000):
    for n in range(1, cap+1):
        z = possible(n, s, factor)
        if z:
            return [z[0], n]
    raise ValueError(s)


def calc(a, b, c, e):
    p, q = a+c, b+e
    return {"se": F(a,p), "sp": F(e,q), "accuracy": F(a+e,p+q),
            "ppv": F(a,a+b), "npv": F(e,c+e),
            "auc": (F(a,p)+F(e,q))/2, "or": F(a*e,b*c)}


def work(p, q, row, factor=1):
    a = possible(p, row["se"], factor)
    b = possible(q, row["sp"], factor)
    return {"tp":list(a), "tn":list(b),
            "correct_total":list(possible(p+q,row["accuracy"],factor)) if row.get("accuracy") else None,
            "matrices":[[tp,q-tn,p-tp,tn]
                        for tp in a for tn in b if not row.get("accuracy")
                        or fit(F(factor*(tp+tn),p+q),row["accuracy"])]}


lf=[0.]
for i in range(1,2000):
    lf.append(lf[-1]+log(i))


@lru_cache(None)
def cp(k,n):
    """Equal-tailed 95% Clopper–Pearson inversion of the binomial CDF."""
    def cdf(j,x):
        p,q=log(x),log1p(-x)
        return sum(exp(lf[n]-lf[i]-lf[n-i]+i*p+(n-i)*q) for i in range(j+1))

    def solve(j,a):
        low,high=0.,1.
        for _ in range(48):
            mid=(low+high)/2
            if cdf(j,mid)>a:
                low=mid
            else:
                high=mid
        return (low+high)/2

    return (solve(k-1,.975) if k else 0., solve(k,.025) if k<n else 1.)


def cp_round(k,n):
    return [format(100*x,".1f") for x in cp(k,n)]


out={}
for row in d["wang2022"]["rows"]:
    a,b=(minimum(row[field],100) for field in ("se_percent","sp_percent"))
    out[row["label"]]={"se_minimum":[*a], "sp_minimum":[*b],
                       "total_lower_bound":a[1]+b[1], "quoted_analysis_n":row["n"]}
assert out["training"]["total_lower_bound"]==186 and out["testing"]["total_lower_bound"]==49

yg=d["yang2024"]; gr=yg["groups"]
yt,yv,ye=(gr[x] for x in ("segmentation_training","segmentation_validation","test"))
yp,yq=yt["hg"]+yv["hg"],yt["lg"]+yv["lg"]
yout={"grading_training_merged": {"n":yp+yq,"hg":yp,"lg":yq},"rows":{},"table_1":{}}
for row in yg["performance"]:
    if row["training"]:
        from194=work(yt["hg"],yt["lg"],row)
        from260=work(yp,yq,row)
        assert not from194["matrices"] and len(from260["matrices"])==1
        yout["rows"][row["label"]]={"segmentation_training_margins":from194,
                                   "grading_merged_margins":from260}
    else:
        tmp=work(ye["hg"],ye["lg"],row)
        assert len(tmp["matrices"])==1
        n_pairs=ye["hg"]*ye["lg"]
        tmp["compatible_doubled_auc_rank_numerators"]=list(possible(2*n_pairs,row["auc"],1))
        tmp["rank_pair_denominator"]=n_pairs
        yout["rows"][row["label"]]=tmp
for role,group in gr.items():
    yout["table_1"][role]={}
    for pol in ("hg","lg"):
        v=shown(F(100*group[pol],group["n"]),1)
        yout["table_1"][role][pol]={"recomputed_percent":v, "printed_percent":group[pol+"_percent"],
                                    "matches":v==group[pol+"_percent"]}
assert sum(x["matches"] for g in yout["table_1"].values() for x in g.values())==7

pa=d["park"]
park={label:work(g["hg"],g["lg"],pa["reported_validation_percent"],100)
      for label,g in (("validation_according_to_original",pa["validation"]),
                      ("development_arithmetic_counterfactual_only",pa["development"]))}
assert park["validation_according_to_original"]["matrices"]==[[9,3,3,43]]
assert park["development_arithmetic_counterfactual_only"]["matrices"]==[[21,7,7,101]]

ur=d["upreti"]["rows"]
ed=ur[0]
controls=[]
for row in ur[1:]:
    raw=work(row["hg"],row["lg"],dict(row,accuracy=None),100)
    assert len(raw["matrices"])==1
    a,b,c,e=m=raw["matrices"][0]
    rr=calc(*m)
    agree={}
    for key,v in rr.items():
        if row[key] is None:
            continue
        z=v*(100 if key not in ("auc","or") else 1)
        agree[key]={"rounded":shown(z,digits(row[key])),"match":fit(z,row[key])}
    book={"se":cp_round(a,a+c),"sp":cp_round(e,e+b),"accuracy":cp_round(a+e,sum(m))}
    controls.append({"feature":row["label"],"matrix":m,"point_estimates":agree,
                     "cp95":{k:{"recomputed":v,"printed":row["ci"][k],"match":v==row["ci"][k]}
                             for k,v in book.items()}})
assert sum(x["point_estimates"]["or"]["match"] for x in controls)==15
assert sum(x["point_estimates"]["auc"]["match"] for x in controls)==14
assert sum(x["match"] for r in controls for x in r["cp95"].values())==42

ed_main=work(ed["hg"],ed["lg"],ed,100)
med_matches=[]
for p in range(1,ed["hg"]+1):
    for a in possible(p,ed["se"],100):
        for q in range(1,ed["lg"]+1):
            for e in possible(q,ed["sp"],100):
                v=[a,q-e,p-a,e]
                r=calc(*v)
                if all(fit(r[key]*100,ed[key]) for key in ("ppv","npv","accuracy")) and fit(r["auc"],ed["auc"]):
                    med_matches.append(v)
assert len(med_matches)==44 and ed_main["tp"]==[]
ed_cp=[]
for a,b,c,e in med_matches:
    w={"se":[a,a+c], "sp":[e,b+e], "accuracy":[a+e,a+b+c+e]}
    if all(cp_round(*idx)==ed["ci"][metric] for metric,idx in w.items()):
        ed_cp.append({"matrix":[a,b,c,e],"total":sum([a,b,c,e]),
                      "cp95_percent":{k:[format(100*x,".8f") for x in cp(*v)] for k,v in w.items()},
                      "diagnostic_odds_ratio":str(calc(a,b,c,e)["or"])})
assert [c["matrix"] for c in ed_cp]==[[108,236,46,301]]
lims=[(F(ed["se"])/100 + off*F(1,2000),F(ed["sp"])/100 + off*F(1,2000)) for off in (-1,1)]
or_win=[shown(x*y/((1-x)*(1-y)),9) for x,y in lims]

mass=next(x for x in controls if x["feature"]=="mass")
assert mass["matrix"]==[17,43,4,39]
return_value={"matrix_order":["TP","FP","FN","TN"],"wang_abstract":out,"yang_populations":yout,
  "park_role":park,"upreti":{
     "narrative":d["upreti"]["edema_narrative"],
     "edema_nominal_high_and_low":[ed["hg"],ed["lg"]],"edema_nominal_workpoint":ed_main,
     "edema_point_only_candidates":len(med_matches),"edema_cp_restricted_candidates":ed_cp,
     "edema_diagnostic_odds_ratio_window_from_se_sp":or_win,
     "controls_15":controls, "mass_effect_fpr_percent":shown(F(4300,82),5)}}
print(json.dumps(return_value,indent=2,sort_keys=True,ensure_ascii=False))
