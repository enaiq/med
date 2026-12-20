"""Published aggregate-only reproducibility; Python 3 standard library."""
import itertools
import json
from fractions import Fraction as F
from math import comb, erfc, sqrt
from pathlib import Path

D=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def out(x):
    return round(float(x),12)

def rounded_percent(q, printed):
    e=F(1,2*10**len(str(printed).partition(".")[2]))
    return abs(100*q-F(printed))<=e  # both tie boundaries included

def metrics(cells):
    tp,fn,fp,tn=cells
    return {"SEN_percent":100*F(tp,tp+fn),"SPE_percent":100*F(tn,fp+tn),
            "ACC_percent":100*F(tp+tn,sum(cells)),"screen_pos_percent":100*F(tp+fp,sum(cells))}

def mcnemar(a_only,b_only):
    t=a_only+b_only
    if t==0:
        return F(1)
    return min(F(1),F(2*sum(comb(t,i) for i in range(min(a_only,b_only)+1)),2**t))

def paired(n,a,b):
    for both in range(max(0,a+b-n),min(a,b)+1):
        yield a-both,b-both

def possible_whole(pos,neg,reverse_neg):
    return {(x+(b if reverse_neg else a),y+(a if reverse_neg else b))
            for (x,y),(a,b) in itertools.product(pos,neg)}

def p_range(pairs):
    t=[mcnemar(a,b) for a,b in pairs]
    return list(map(out,(min(t),max(t))))

def asymptotic_pair_min(pairs):
    vals=[F((a-b)**2,a+b) if a+b else F(0) for a,b in pairs]
    return out(erfc(sqrt(float(max(vals))/2)))

def analyze(ct,mri):
    a,b,c,d=ct
    e,f,g,h=mri
    assert a+b==e+f and c+d==g+h
    p=list(paired(a+b,a,e))
    n=list(paired(c+d,d,h))
    acc=possible_whole(p,n,False)
    yield_=possible_whole(p,n,True)
    return {"public_derived_rates_percent":{mode:{k:out(v) for k,v in metrics(C).items()} for mode,C in [("CT",ct),("MRI",mri)]},
            "SEN_exact_two_sided_p_range":p_range(p),
            "SPE_exact_two_sided_p_range":p_range(n),
            "SPE_possible_all_CT_only_and_MRI_only_true_negative_counts_with_exact_p":
                [{"CT_only":x,"MRI_only":y,"p":out(mcnemar(x,y))} for x,y in n],
            "SPE_asymptotic_uncorrected_p_minimum":asymptotic_pair_min(n),
            "ACC_exact_two_sided_p_range":p_range(acc),
            "screen_pos_exact_two_sided_p_range":p_range(yield_)}

z=D["zhang2023"]
assert z["N"]==z["ref_pos"]+z["ref_neg"]
zc={}
for pat in ("CT","MRI"):
    r=z[pat]
    feasible=[]
    for tp in range(z["ref_pos"]+1):
        fn=z["ref_pos"]-tp
        fp=r["screen_positive"]-tp
        tn=z["ref_neg"]-fp
        if fp<0 or tn<0:
            continue
        c=(tp,fn,fp,tn)
        acc=F(tp+tn,z["N"])
        if rounded_percent(acc,r["ACC_percent"]):
            feasible.append(c)
    assert len(feasible)==1
    zc[pat]=feasible[0]
    for k,v in metrics(zc[pat]).items():
        if k in r:
            assert rounded_percent(v/100,r[k])
zs=analyze(zc["CT"],zc["MRI"])
assert zs["SPE_exact_two_sided_p_range"]==[0.5,0.7265625]

y=D["yao2021"]
ys={}
for key,c in y["denominators_and_confusion_cells_TP_FN_FP_TN"].items():
    assert all(sum(t)==y["N"] for t in c.values())
    ys[key]=analyze(c["CT"],c["MRI"])

li=D["li2020"]
yields={p:F(li[p+"_screen_positive"],li["N"]) for p in ["CT","MRI"]}
assert all(rounded_percent(r,li["printed_"+p+"pct"]) for p,r in yields.items())
age=li["age_printed_aggregate"]
ra=F(age["age_integer_rounding_halfwidth_years"])
l=F(age["minimum_years"])+ra
u=F(age["maximum_years"])-ra
a1=F(age["mean_years"])-ra
a2=F(age["mean_years"])+ra
mu=min(a2,max(a1,(l+u)/2))
# Retain only the guaranteed two extreme contributions to sample variance.
sd_lower=sqrt(float(((mu-l)**2+(u-mu)**2)/(li["N"]-1)))
# If the age endpoints are exact, use Popoviciu's variance upper bound.
sem_upper=(age["maximum_years"]-age["minimum_years"])/(2*sqrt(li["N"]-1))
spread_min=F(age["unspecified_plus_minus_years"])-F(1,200)
spread_max=F(age["unspecified_plus_minus_years"])+F(1,200)
assert sd_lower > float(spread_max) and sem_upper < float(spread_min)
age_checks={"ordinary_SD_lower_with_integer_year_rounding":out(sd_lower),
            "ordinary_mean_SE_upper_if_age_endpoints_exact":out(sem_upper),
            "printed_spread_rounding_interval_years":list(map(out,(spread_min,spread_max)))}
c=D["li2016_separate_positive_control"]
assert c["N"]==c["ref_pos"]+c["ref_neg"]
ctl={p:{k:out(100*F(*v)) for k,v in c[p].items()} for p in ["MRI","SPECT_CT","combined"]}
res={"Zhang_unique_per_modality_counts_TP_FN_FP_TN":zc,
     "Zhang_exact_pairs_stratified_on_fixed_reference_margins":zs,
     "Yao_two_separate_clinical_reference_endpoints":ys,
     "Li_2020_positive_detection_percent":{p:out(100*r) for p,r in yields.items()},
     "Li_2020_age_spread_definition_checks":age_checks,
     "Li_2020_invasion_ref_negative_n_if_positive_only_eligibility_applied_literally":0,
     "Li_2016_distinct_CT_negative_cohort_comparator_percent":ctl}
print(json.dumps(res,ensure_ascii=False,sort_keys=True,indent=2))
