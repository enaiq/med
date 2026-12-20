#!/usr/bin/env python3
"""Offline replay of the published population summaries and performance labels."""
import itertools as it
import json
from fractions import Fraction as F
from math import acos, ceil, cos, erfc, fsum, pi, sqrt

def rnd(x):
    return round(float(x), 10)

def pnum(p):
    return float(f'{p:.11g}')

def bounds(s):
    w=F(1,2*10**len(s.partition(".")[2]))
    v=F(s)
    return v-w,v+w

def matches(s,x):
    lo,hi=bounds(s)
    return lo<=x<hi

def pearson_p(r,n):
    # With df=n-2, t=r*sqrt(df/(1-r*r)). Substituting t=sqrt(df)*tan(theta)
    # in the symmetric Student density reduces the two-tail P to a ratio
    # of integrals of cos(theta)**(n-3). Fixed Simpson grid is ample here.
    def integ(end):
        grid=4096
        h=end/grid
        a=n-3
        # Substitute phi=pi/2-theta to integrate from 0 to acos(|r|).
        return h/3*fsum((1 if j in (0,grid) else 4 if j%2 else 2)
                        *cos(pi/2-j*h)**a for j in range(grid+1))
    return integ(acos(abs(r)))/integ(pi/2)

def yang_p():
    rows={}
    for key,r in (("SN_APTw_MoCA",.420),("SN_MSV_MoCA",-.536),("RN_MSV_MoCA",-.427),
                  ("SN_APTw_MMSE",.425),("RN_APTw_MMSE",.764)):
        lo,hi=abs(r)-.0005,abs(r)+.0005
        minimum_n=min(n for n in range(4,130) if pearson_p(hi,n)<.001)
        rows[key]={
            "printed_r":r,"printed_p":"<.001","pd_n":35,
            "ordinary_two_sided_p_at_n35_center":pnum(pearson_p(r,35)),
            "two_sided_p_range_n35":[pnum(pearson_p(hi,35)),pnum(pearson_p(lo,35))],
            "one_sided_p_range_n35":[pnum(pearson_p(hi,35)/2),pnum(pearson_p(lo,35)/2)],
            "within_label_at_n35_by_rounding":pearson_p(hi,35)<.001,
            "minimum_n_with_print_rounding":minimum_n,
            "p_if_pooled_59_center":pnum(pearson_p(r,59)),
            "p_if_pooled_60_center":pnum(pearson_p(r,60)),
        }
    return rows

def grid(s,p,n):
    den=2*p*n
    lo,hi=bounds(s)
    return [F(x,den) for x in range(max(0,ceil(lo*den)),min(den+1,ceil(hi*den)))]

def roc_grid(s,p,n):
    vals=grid(s,p,n)
    integers=[]; dyads=[]
    for x in vals:
        q=x*p*n
        (integers if q.denominator==1 else dyads).append(str(q))
    return {"published":s,"positive":p,"negative":n,"whole_concordant_count_candidates":integers,
            "half_concordant_count_candidates":dyads}

def zh_nearest_accuracy(s,n):
    return [k for k in range(n+1) if matches(s,F(k,n))]

HAO = {
    "train": {"n":68,"roc":[".97",".87",".97"],"macro":".93","micro":".94","accur":".84"},
    "internal": {"n":18,"roc":[".89",".90",".86"],"macro":".88","micro":".85","accur":".61"},
    "external": {"n":60,"roc":[".87",".73",".91"],"macro":".84","micro":".84","accur":".73"},
}
DEV = (26,35,25)
EXTERNAL = (18,22,20)

def macro_range(paper):
    a=[bounds(s) for s in paper["roc"]]
    m=tuple(sum(x)/3 for x in zip(*a))
    l,h=bounds(paper["macro"])
    return {"individual_rounding_macro_bounds":list(map(rnd,m)),
            "same_set_macro_possible_by_intervals":max(l,m[0])<min(h,m[1]),
            "fixed_person_accur_correct":zh_nearest_accuracy(paper["accur"],paper["n"])}

def eo(m):
    # Supports are unknown for internal folds; cover all positive integer
    # triples consistent with aggregate development totals and partition sizes.
    ia=HAO["internal"]; ta=HAO["train"]
    out=[]
    for i in range(1,17):
        for j in range(1,18-i):
            k=18-i-j
            if k<1: continue
            n=(i,j,k); t=tuple(a-b for a,b in zip(DEV,n))
            if m and not zh_nearest_accuracy(".90",t[0]):continue
            ag=[grid(s,c,18-c) for s,c in zip(ia["roc"],n)]
            if not any(matches(ia["macro"],sum(x)/3) for x in it.product(*ag)):continue
            tg=[grid(s,c,68-c) for s,c in zip(ta["roc"],t)]
            if not any(matches(ta["macro"],sum(x)/3) for x in it.product(*tg)):continue
            out.append((n,t,ag))
    return out

def education(n):
    lo,hi=bounds("5.45")
    limit=bounds(".56")[1]
    sums=[v for v in range(2*n,7*n+1) if lo<=F(v,n)<hi]
    values=[]
    for target in sums:
        free_count=n-2
        remain=target-2-7
        a,r=divmod(remain,free_count)
        sq_min=2**2+7**2+(free_count-r)*a*a+r*(a+1)**2
        var0=F(sq_min,n)-F(target**2,n*n)
        values.append((target,var0,var0*n/(n-1)))
    return {"n":n,"possible_sums":sums,
            "min_population_sd":rnd(sqrt(float(min(x[1] for x in values)))),
            "min_sample_sd":rnd(sqrt(float(min(x[2] for x in values)))),
            "upper_print_sd":float(limit)}

def delong_bound(a,b,m,n):
    # The difference of two placements is in [-1,1]. Its squared value
    # is <= the absolute difference, <= both the sum of placements and
    # 2 minus their sum. Average placements equal the two AUCs.
    a0,a1=bounds(a);b0,b1=bounds(b)
    d=a0-b1
    second_moment_max=min(a1+b1,2-a0-b0)
    v=(second_moment_max-d*d)*(F(1,m-1)+F(1,n-1))
    return {"class_counts":[m,n],"printed_auc":[a,b],"minimum_difference":rnd(d),
            "upper_se":rnd(sqrt(float(v))),"minimum_abs_z":rnd(float(d)/sqrt(float(v)))}

def z_tail(z):
    return rnd(erfc(abs(z)/sqrt(2)))

def toy_normalized_roc():
    # Three invented probability vectors. This toy has no clinical records.
    score=[(.60,.01,.39),(.33,.35,.32),(.38,.02,.60)]
    pos=[score[i][i] for i in range(3)]
    neg=[score[i][j] for i in range(3) for j in range(3) if j!=i]
    win=lambda x,y:sum(F(1) if a>b else F(1,2) if a==b else F(0) for a in x for b in y)
    ov=[win([score[i][i]],[score[j][i] for j in range(3) if j!=i])/2 for i in range(3)]
    return {"all_probs_sum_one":all(abs(sum(r)-1)<1e-12 for r in score),
            "one_vs_rest":[rnd(x) for x in ov],"flat_micro":rnd(win(pos,neg)/18)}

ranks=eo(False)
with_normal=eo(True)
lower_by_cont=F(16,18)*bounds(".86")[0]+F(1,18)*(bounds(".89")[0]+bounds(".90")[0])
def feasible_min_weighted(parts):
    return min(sum(F(c,18)*a for c,a in zip(cs,r))
               for cs,t,ag in parts for r in it.product(*ag) if matches(HAO["internal"]["macro"],sum(r)/3))
min_discrete=feasible_min_weighted(ranks)
min_discrete_with_normal=feasible_min_weighted(with_normal)
out={
 "hao":{
    "reported":HAO,"sample_roles":{"development":86,"train":68,"internal":18,"external":60,"development_class_counts":DEV,"external_class_counts":EXTERNAL},
    "point_controls":{k:macro_range(v) for k,v in HAO.items()},
    "support_weighted_micro_lower_bound_n18":rnd(lower_by_cont),
    "weighted_minimum_with_empirical_auc_lattice":rnd(min_discrete),
    "weighted_minimum_with_lattice_and_train_normal_90_percent":rnd(min_discrete_with_normal),
    "eligible_split_count_on_empirical_lattices":len(ranks),
    "eligible_split_count_plus_t90":len(with_normal),
    "training_normal_class_sizes_on_lattices_and_t90":sorted({t[0] for a,t,g in with_normal}),
    "printed_18_sample_micro_upper":float(bounds(".85")[1]),
    "toy_normalized_roc":toy_normalized_roc(),
    "school_year_bounds":[education(n) for n in (146,86,60)],
    "feature_units":{"per_reported_roi":1688,"number_of_named_nuclei":6,"nucleus_columns_if_disjoint":1688*6,"source_feature_count_printed_results":1688,"retained_count":21},
 },
 "yang":{
    "healthy_controls_zh_abstract_and_methods":24,"healthy_controls_en_abstract":25,
    "pd_groups":[22,13],
    "pearson":yang_p(),
    "early_vs_healthy_roc_lattices":{
        str(ctrl):[roc_grid(s,22,ctrl) for s in (".886",".792",".926")]
        for ctrl in (24,25)
    },
    "early_vs_advanced_roc_lattices":[roc_grid(s,22,13) for s in (".787",".885",".939")],
 },
 "wei":{
    "printed_z":.0385,"two_sided_from_printed_z":z_tail(.0385),
    "printed_z_neighbors_give_expected_thresholds":{str(z):z_tail(z) for z in
                                                    (2.0469,3.0447,2.8930,3.1619,1.3902,2.2599)},
    "if_printed_point_were_a_p_corresponding_z":rnd(__import__("statistics").NormalDist().inv_cdf(1-.0385/2)),
    "paired_bounds_same_partition":{
        "training":delong_bound(".817",".705",79,61),"test":delong_bound(".733",".708",34,27)
    },
 }
}
assert out["hao"]["support_weighted_micro_lower_bound_n18"] > out["hao"]["printed_18_sample_micro_upper"]
assert len(ranks)>0 and len(with_normal)>0
assert out["hao"]["toy_normalized_roc"]["flat_micro"]<min(out["hao"]["toy_normalized_roc"]["one_vs_rest"])
assert all(v["min_population_sd"] > v["upper_print_sd"] for v in out["hao"]["school_year_bounds"])
assert sum(v["within_label_at_n35_by_rounding"] for v in out["yang"]["pearson"].values())==2
assert all(v["whole_concordant_count_candidates"] for v in out["yang"]["early_vs_healthy_roc_lattices"]["24"])
assert all(v["half_concordant_count_candidates"] and not v["whole_concordant_count_candidates"]
           for v in out["yang"]["early_vs_healthy_roc_lattices"]["25"])
assert min(v["minimum_abs_z"] for v in out["wei"]["paired_bounds_same_partition"].values())>.03855
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
