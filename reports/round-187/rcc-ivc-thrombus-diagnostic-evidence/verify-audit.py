"""Offline verification with 3rd-party-free clinical aggregate inputs."""
import itertools
import json
import math
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache

D=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def rat(v):
    return F(str(v))

def window(v):
    r=rat(v)
    tol=F(1,2*10**len(str(v).partition(".")[2]))
    return r-tol,r+tol

def inside(needle,printed):
    lo,hi=window(printed)
    return lo <= needle <= hi

def present(x):
    return round(float(x),12)

def candidates(n,row, positive=None):
    for p in range(1,n):
        if positive is not None and positive != p:
            continue
        t=n-p
        for tp in range(p+1):
            if not inside(F(tp,p),row["se"]):
                continue
            for tn in range(t+1):
                if inside(F(tn,t),row["sp"]):
                    yield p,t,tp,tn

def mat(c):
    p,n,tp,tn=c
    return tp,p-tp,n-tn,tn

def accu(c):
    p,n,tp,tn=c
    return F(tp+tn,p+n)

def compact(c):
    return {"positive_negative_denominators":list(c[:2]),"TP_FN_FP_TN":list(mat(c)),
            "ACC":present(accu(c))}

def rank_compatible(auc,p,n):
    m=2*p*n
    return [k for k in range(m+1) if inside(F(k,m),auc)]

def monotone_solve(f):
    lo,hi=0.0,1.0
    for i in range(72):
        mid=(lo+hi)/2
        if f(mid) < 0.025:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2

@lru_cache(maxsize=None)
def cp(k,n):
    def mass(i, p):
        return math.comb(n,i)*(p**i)*((1-p)**(n-i))
    lo=0.0 if k==0 else monotone_solve(lambda p: math.fsum(mass(i,p) for i in range(k,n+1)))
    hi=1.0 if k==n else 1-monotone_solve(lambda p: math.fsum(mass(i,p) for i in range(n-k,n+1)))
    return (lo,hi)

def compare_ci(candidate, row):
    p,n,tp,tn=candidate
    def match(k,n,values):
        return all(inside(F(str(x)),v) for x,v in zip(cp(k,n),values))
    return match(tp,p,row["se_ci"]) and match(tn,n,row["sp_ci"])

def format_ci(k,n):
    return [present(x) for x in cp(k,n)]

sun=D["sun2022"]
sun_rows={}
for label, rows in sun["model_rows"].items():
    a=sun["table1"][label]
    p,n=a["invasion"],a["no_invasion"]
    nall=p+n
    sr={}
    for row in rows:
        cs=list(candidates(nall,row))
        ints=[c for c in cs if c[0]==p]
        ci=[c for c in cs if compare_ci(c,row)]
        na=[c for c in cs if inside(accu(c),row["acc"])]
        lr=min(window(row["se"])[0],window(row["sp"])[0])-window(row["acc"])[1]
        sr[str(row["m"])]={"ACC_minimum_gap_below_Se_Sp_pp":present(100*max(F(0),lr)),
            "candidates_Se_Sp_with_table1_labels":[compact(x) for x in ints],
            "candidates_Se_Sp_allowing_any_denominator_split":[compact(x) for x in cs],
            "subset_also_matching_printed_Acc":[compact(x) for x in na],
            "subset_also_matching_ordinary_exact_CI_for_both_Se_Sp":[compact(x) for x in ci],
            "auc_rank_lattice_compatible_at_Se_Sp_candidate_sizes":
                  [{"sizes":list(x[:2]),"compatible":bool(rank_compatible(row["auc"],*x[:2]))} for x in cs]}
    sun_rows[label]=sr
assert all(sun_rows["validation"][str(m)]["ACC_minimum_gap_below_Se_Sp_pp"]>0 for m in (1,2,5))
assert all(sun_rows["validation"][str(m)]["subset_also_matching_printed_Acc"] for m in (3,4))
assert all(not x["candidates_Se_Sp_with_table1_labels"] for x in sun_rows["training"].values())
assert [[x["positive_negative_denominators"] for x in sun_rows["training"][str(m)]["subset_also_matching_ordinary_exact_CI_for_both_Se_Sp"]] for m in (3,4)]==[[[30,34]],[[30,34]]]
assert list(candidates(27,sun["model_rows"]["validation"][1],13))==[(13,14,11,12)]
base=sun["table1_validation"]
table1={"validation_male_count_above_group_total":base["male_invasion_cell"]-sun["table1"]["validation"]["invasion"],
         "validation_no_invasion_occlusion_percent_from_printed_count":present(F(100*base["occlusion_no_invasion_count"],sun["table1"]["validation"]["no_invasion"])),
         "validation_no_invasion_right_kidney_control_percent":present(F(100*base["right_kidney_no_invasion_count"],sun["table1"]["validation"]["no_invasion"]))}
models_swapped={m:{"construction_text":v,"table4_footnote":sun["names_table4_footnote"][m]}
  for m,v in sun["names_methods"].items() if v!=sun["names_table4_footnote"][m]}
ci_examples={f"{k}/{n}":format_ci(k,n) for k,n in [(11,13),(12,14),(10,12),(12,15),(30,30),(29,29),(33,34),(34,35)]}

pei=D["pei2023"]
nexact=pei["total"]*pei["train_to_test"][1]//sum(pei["train_to_test"])
potential={s:[c for c in candidates(s,pei) if inside(accu(c),pei["acc"])]
           for s in range(2,pei["total"]+1)}
smallest=min(s for s,v in potential.items() if v)
sl=window(pei["se"])[0]
nl=window(pei["sp"])[0]
au=window(pei["acc"])[1]
needed=(nl-au)/(nl-sl)
assert nexact==33 and smallest==97 and not list(candidates(nexact,pei))
assert all(not potential[s] for s in pei["validation_range_sensitivity"])
pei_res={"if_exact_partition_test_n":nexact,
    "any_Se_Sp_matrices_if_exact_partition_test_n":[compact(c) for c in candidates(nexact,pei)],
    "three_rate_matrices_near_n":{str(n):[compact(c) for c in potential[n]] for n in pei["validation_range_sensitivity"]},
    "minimum_compatible_n_if_any_prevalence_allowed":smallest,
    "minimum_n_witnesses":[compact(c) for c in potential[smallest]],
    "necessary_positive_fraction_at_least":present(needed),
    "all_enrolled_composite_positive_fraction":present(F(pei["whole_composite_positive"],pei["total"]))}

ce=D["ceus_two_publications"]
def rates(m):
    tp,fn,fp,tn=m
    return [F(tp,tp+fn),F(tn,fp+tn),F(tp+tn,sum(m)),F(tp,tp+fp),F(tn,tn+fn)]
def assess(m,printed):
    r=rates(m)
    assert all(inside(100*x,b) for x,b in zip(r,printed))
    return {"TP_FN_FP_TN":list(m),"SE_SP_ACC_PPV_NPV_percent":[present(100*x) for x in r]}
cr={}
for name,v in ce["sources"].items():
    p=v["reference_condition_positive"]
    tp,fp=v["true_positive_closed_from_text_and_rates"],v["false_positive_described"]
    m=tp,p-tp,fp,v["n"]-p-fp
    cr[name]=assess(m,v["inwindow_reported_percent"])
    if "earlier_window_false_negatives" in v:
        fn=v["earlier_window_false_negatives"]
        cr["LI20_earlier_window_positive_control"]=assess((p-fn,fn,fp,v["n"]-p-fp),v["earlier_window_reported_percent"])
assert cr["LI19"]==cr["LI20"]
n=ce["sources"]["LI19"]["reference_condition_positive"]
cr["hypothetical_sensitivity_exact_95_CI"]={"one_aggregate":format_ci(n,n),"same_aggregate_counted_twice":format_ci(2*n,2*n)}

w=D["wen2026"]
assert w["train"]+w["temporal_validation"]==w["total"]
out={"sun_table4":sun_rows,"sun_validation_table1_cells":table1,
     "sun_name_mapping_changes":models_swapped,"sun_exact_binomial_CI_examples":ci_examples,
     "pei_composite_reference":pei_res,"two_CEUS_publications":cr,"wen_total_positive_control":w["total"]}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
