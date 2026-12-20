#!/usr/bin/env python3
"""Offline checks of published group aggregates. Uses the standard library."""
from fractions import Fraction as Q
import itertools
import json
import math
from pathlib import Path

base = Path(__file__).resolve().parent
x = json.loads((base / "inputs.json").read_text(encoding="utf-8"))
h, va, lu = (x[k] for k in ("huang", "valente", "lu"))


def exact(v):
    return Q(str(v))


def rr(v):
    return float(f"{float(v):.12g}")


def integers(a,b):
    return range(math.ceil(a),math.floor(b)+1)


def pooled(n,m,s):
    N = sum(n)
    center = sum(ni*mi for ni,mi in zip(n,m))/N
    bw = sum(ni*(mi-center)**2 for ni,mi in zip(n,m))
    wi = sum((ni-1)*si**2 for ni,si in zip(n,s))
    return center,math.sqrt((bw+wi)/(N-1)), (bw/(len(n)-1))/(wi/(N-len(n)))


def qsets(ns, means, sds, pad, ceiling):
    """Necessary integer sums and sums of squares; no individual reconstruction."""
    sets = []
    for n, m, sd in zip(ns,means,sds):
        m,sd = exact(m),exact(sd)
        current = {}
        for S in integers(n*(m-pad),n*(m+pad)):
            a,b = divmod(S,n)
            lo_feasible = (n-b)*a*a+b*(a+1)**2
            a,b = divmod(S,ceiling)
            hi_feasible = a*ceiling**2 + b*b
            lower = max(lo_feasible,(n-1)*(sd-pad)**2 + Q(S*S,n))
            upper = min(hi_feasible,(n-1)*(sd+pad)**2 + Q(S*S,n))
            current[S] = {q for q in integers(lower,upper) if (q-S)%2 == 0}
        assert any(current.values())
        sets.append(current)
    return sets


def anova_from_total_q(Qv, NS, ss):
    centered_sum = sum(Q(s*s,n) for s,n in zip(ss,NS))
    N = sum(NS)
    return (centered_sum-Q(sum(ss)**2,N))/(len(NS)-1)/((Qv-centered_sum)/(N-len(NS)))


pad = exact(h["mean_and_sd_pad"])
fp = exact(h["f_print_pad"])
N = h["total"]["n"]
cap = h["total"]["items"]*h["total"]["max_item"]
tables = {}
rounding_boxes = {}
for row in h["table1"]:
    field, ns, m, sd = (row[k] for k in ("field","n","mean","sd"))
    M,S,F = pooled(ns,m,sd)
    label = {"n":sum(ns),"published_statistic":row["stat"],
             "nominal_weighted_mean":rr(M),"nominal_pooled_sample_sd":rr(S),
             "nominal_ordinary_anova_f":rr(F)}
    if row["kind"] != "F":
        tables[field] = label
        continue
    boxes = qsets(ns,m,sd,pad,cap)
    # For the printed F rows, each group mean selects one integer sum.
    assert all(len(d)==1 for d in boxes)
    ss = [next(iter(d)) for d in boxes]
    q = {0}
    for b,s in zip(boxes,ss):
        q={a+i for a in q for i in b[s]}
    ff={z:anova_from_total_q(z,ns,ss) for z in q}
    matched = {z for z,f in ff.items() if abs(f-exact(row["stat"]))<=fp}
    label.update({"exact_aggregate_score_sum":sum(ss),"number_of_square_sum_candidates":len(q),
                  "compatible_f_rounding_square_sums":sorted(matched),"integer_moment_f_range":
                  [rr(min(ff.values())),rr(max(ff.values()))]})
    rounding_boxes[field]=(q, matched, ff)
    tables[field] = label

full = [r["field"] for r in h["table1"] if sum(r["n"])==N and r["kind"]=="F"]
assert len(full)==5 and {tables[k]["exact_aggregate_score_sum"] for k in full}=={13412}
q_common=set.intersection(*(rounding_boxes[k][0] for k in full))
controls=[k for k in full if k!="dementia"]
common_matched=q_common.intersection(*(rounding_boxes[k][1] for k in controls))
assert common_matched == {813976}
q_star=next(iter(common_matched))
assert not rounding_boxes["dementia"][1]
assert rounding_boxes["selfcare"][1]
fs={k:rr(rounding_boxes[k][2][q_star]) for k in full}
gmean=13412/N
gsd=math.sqrt(float((q_star-Q(13412**2,N))/(N-1)))
assert abs(gmean-h["total"]["mean"])<=float(pad)
assert abs(gsd-h["total"]["sd"])<=float(pad)

# Bound a Kruskal–Wallis alternative without individual ranks.
dementia=next(a for a in h["table1"] if a["field"]=="dementia")
ns,m,sd=(dementia[k] for k in ("n","mean","sd"))
n0=ns[-1]
nr=sum(ns[:-1])
delta= sum(n*exact(u) for n,u in zip(ns[:-1],m[:-1]))/nr - exact(m[-1])-2*pad
max_sd=[exact(u)+pad for u in sd]
vrs=[]
for bits in itertools.product((-1,1),repeat=len(ns)-1):
    mm=[exact(z)+b*pad for z,b in zip(m[:-1],bits)]
    center=sum(n*u for n,u in zip(ns[:-1],mm))/nr
    vrs.append(sum((n-1)*s*s+n*(u-center)**2 for n,s,u in zip(ns[:-1],max_sd,mm))/nr)
v=sum((max(vrs),Q(n0-1,n0)*max_sd[-1]**2))
auc=delta**2/(v+delta**2)
rankdist=nr*(auc-Q(1,2))
Hlb=Q(12,N*(N+1))*(n0*rankdist**2+(n0*rankdist)**2/nr)
assert Hlb > exact(dementia["stat"]) + fp

reg={}
for row in h["table2"]:
    b,se,t = (exact(row[k]) for k in ("b","se","t"))
    pad_b = Q(1,2*10**len(row["b"].split(".")[1]))
    pad_se = Q(1,2*10**len(row["se"].split(".")[1]))
    pad_t = Q(1,2*10**len(row["t"].split(".")[1]))
    assert b>pad_b and se>pad_se
    lower,upper=(b-pad_b)/(se+pad_se),(b+pad_b)/(se-pad_se)
    assert upper<t-pad_t or lower>t+pad_t
    item={"b_over_se":rr(b/se),"b_over_se_range":[rr(lower),rr(upper)],
          "printed_t":float(t),"printed_p":row["p"]}
    if row["field"]=="cohabit":
        item["printed_t_two_sided_normal_tail_lower_at_rounding_max"]=math.erfc(float(t+pad_t)/math.sqrt(2))
        assert item["printed_t_two_sided_normal_tail_lower_at_rounding_max"] > float(row["p"])+.0005
    reg[row["field"]]=item
co1=tables["cohabit"]["published_statistic"]
co1_p_low=math.erfc((co1+float(fp))/math.sqrt(2))
assert co1_p_low>h["table1_cohabit_p_upper"]

vac = va["table3"]
vN, vm, vs = (vac[k] for k in ("n","mean","sd"))
cm,cs,_=pooled(vN,vm,vs)
d1,d2=(va["compatibility_example"][k] for k in ("all_means_delta","all_sample_sds_delta"))
m_sh, sd_sh, _=pooled(vN,[m+d1 for m in vm],[s+d2 for s in vs])
assert max(abs(d1),abs(d2))<va["one_decimal_mean_sd_pad"]
assert abs(m_sh-va["table4_total"]["mean"])<va["one_decimal_mean_sd_pad"]
assert abs(sd_sh-va["table4_total"]["sd"])<va["one_decimal_mean_sd_pad"]
assert sum(vN)==va["table4_total"]["n"]

vcs={}
for j,(e,p) in enumerate(zip(lu["exploratory_eigenvalues"],lu["exploratory_pct"]),1):
    e,p=exact(e),exact(p)
    possible=[d for d in range(18,24) if (e-fp)*100/d<=p+fp and (e+fp)*100/d>=p-fp]
    vcs[j]=possible
    assert possible==[21]
c=lu["cfa"]
rmsea=math.sqrt((c["chi2"]-c["df"])/(c["df"]*(lu["n"]-1)))
assert abs(rmsea-c["rmsea"])<=.0005
res = {
 "huang":{
  "table1":tables,
  "complete_n_partitions":full,
  "common_moment_only_square_sums":sorted(q_common),
  "common_control_compatible_square_sum":q_star,"common_score_sum":13412,
  "common_mean":rr(gmean),"common_sample_sd":rr(gsd),
  "ordinary_anova_f_from_control_compatible_square_sum":fs,
  "dementia_kruskal_wallis_lower_bound":{
     "n_other":n0,"n_remaining":nr,"mean_difference_lower":rr(delta),
     "independent_draw_difference_variance_upper":rr(v),"pairwise_superiority_probability_lower":rr(auc),
     "other_rank_mean_deviation_lower":rr(rankdist),"kw_h_min_without_tie_correction":rr(Hlb)
   },
   "cohabit_univariate_two_sided_normal_tail_lower_at_rounding_max":rr(co1_p_low),
   "regression":reg,"questionnaire_recovery_percent":rr(100*N/h["total"]["issued_questionnaires"])
 },
 "valente":{
   "table3_first_group":dict(n=vN[0],mean=vm[0],sd=vs[0]),
   "table4_published_total":va["table4_total"],"table3_nominal_pooled_mean_sd":[rr(cm),rr(cs)],
   "table3_published_rounding_witness_mean_sd":[rr(m_sh),rr(sd_sh)]
 },
 "lu":{
   "efa_item_denominator_candidates_by_component":vcs,
   "printed_item7_loading":lu["item7_loading"],"efa_cutoff":lu["retention_threshold"],
   "simple_20_item_5_correlated_factor_cfa_df":20*21//2-(2*20+10),
   "rmsea_at_printed_chisq_df_n":rr(rmsea)
 },
 "other_direct_references":x["inv_pub"]
}
print(json.dumps(res,ensure_ascii=False,indent=2,sort_keys=True))
