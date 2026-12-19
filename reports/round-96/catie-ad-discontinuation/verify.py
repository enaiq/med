#!/usr/bin/env python3
"""Published aggregates only. Exact integer, exact fixed margins, conservative rounding bounds."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, floor, comb, log1p, exp, sqrt
from pathlib import Path
import json

DATA = json.loads(Path(__file__).with_name("inputs.json").read_text())
ROUND2, ROUND3 = Q(1, 200), Q(1, 2000)

def q(x): return Q(str(x))
def r(x): return round(float(x), 9)
def round_interval(x, h=ROUND3): return q(x)-h, q(x)+h
def intersect(a, b): return max(a[0], b[0]) <= min(a[1], b[1])
def f_tail(x, d2): return exp(-d2 / 2 * log1p(2 * float(x) / d2))
def vec_minus(a, b): return [x-y for x, y in zip(a, b)]
def vec_sum(*a): return [sum(x) for x in zip(*a)]
def proportions(a, b): return [r(100*x/y) for x, y in zip(a, b)]

def ordinary_f(n, means, sd):
    nn = sum(n)
    sb = sum(n[i]*n[j]*(means[i]-means[j])**2 for i,j in combinations(range(3),2))/nn
    sw = sum((ni-1)*si*si for ni,si in zip(n,sd))
    return sb/2 / (sw / (nn-3))

def conservative_f_interval(n, means, sd):
    # Bound each squared pairwise difference; their extremes need not be joint.
    nn = sum(n)
    pair = [(n[i]*n[j], abs(means[i]-means[j])) for i,j in combinations(range(3),2)]
    sblo = sum(w*max(0,d-2*ROUND2)**2 for w,d in pair)/nn
    sbhi = sum(w*(d+2*ROUND2)**2 for w,d in pair)/nn
    swlo = sum((ni-1)*(s-ROUND2)**2 for ni,s in zip(n,sd))
    swhi = sum((ni-1)*(s+ROUND2)**2 for ni,s in zip(n,sd))
    return sblo/2/(swhi/(nn-3)), sbhi/2/(swlo/(nn-3))

def integer_groups(n, m, s):
    # Sum x and sum x^2 are integers of same parity. Enclosing test, not a claim
    # that every enumerated moment pair comes from a feasible bounded score list.
    for total in range(ceil(n*(m-ROUND2)), floor(n*(m+ROUND2))+1):
        center = Q(total*total, n)
        lo = ceil(center+(n-1)*(s-ROUND2)**2)
        hi = floor(center+(n-1)*(s+ROUND2)**2)
        for squares in range(lo,hi+1):
            if (squares-total)%2 == 0:
                yield total,squares

def integer_f(n,m,s,F):
    options = [list(integer_groups(*v)) for v in zip(n,m,s)]
    vals = []
    for c in product(*options):
        totals, squares = zip(*c)
        sum_q_group = sum(Q(t*t, ni) for t,ni in zip(totals,n))
        between = sum_q_group - Q(sum(totals)**2,sum(n))
        within = sum(squares) - sum_q_group
        vals.append((between/2)/(within/(sum(n)-3)))
    fp=round_interval(F)
    return {"group_moment_options": [len(o) for o in options],
            "F_interval": [r(min(vals)),r(max(vals))],
            "candidate_tables_printing_F": sum(fp[0]<=v<=fp[1] for v in vals),
            "all_enclosing_tables": len(vals)}

def fisher_probability_order(n, a):
    # Multivariate hypergeometric (Fisher/Freeman–Halton); probability ordering
    # two-sided, include exact integer-weight ties.
    N, k = sum(n), sum(a)
    w0=1
    for ni,ki in zip(n,a): w0*=comb(ni,ki)
    def wsum(i,remaining,w):
        if i==len(n)-1:
            if not 0 <= remaining <= n[i]: return 0
            z=w*comb(n[i],remaining)
            return z if z <= w0 else 0
        low=max(0, remaining-sum(n[i+1:]))
        return sum(wsum(i+1, remaining-t,w*comb(n[i],t))
                   for t in range(low,min(n[i],remaining)+1))
    return Q(wsum(0,k,1),comb(N,k))

A, C, S = [DATA["catie_"+k] for k in ("figure1","table2","table3")]
rand, unexposed, used, flow_stopped = (A["randomized"],A["never_started"],C["mITT"],A["discontinued_in_flow"])
lack, adverse = A["lack_of_efficacy"],A["intolerability_adverse_events_or_death"]
assert A["screened"]-sum(A["screening_exclusions"])==sum(rand)==421
assert vec_minus(rand,unexposed)==used
assert vec_minus(flow_stopped,unexposed)==C["any_stop"]
assert vec_sum(flow_stopped,A["completed_phase1"])==rand
assert vec_sum(lack,adverse,A["other"])==flow_stopped
assert vec_sum(A["entered_phase2"],A["discontinued_and_not_entered_phase2"])==flow_stopped
assert adverse==S["intolerability_adverse_events_or_death_same_events"]
assert rand==S["safety_header_n"]
x={"CATIE_AD":{
   "screened":A["screened"],"randomized":sum(rand),"ever_exposed_figure_and_table2_n":sum(used),
   "randomized_and_exposed_prose_n":DATA["catie_results_prose"]["randomized_and_received_at_least_one"],
   "prose_excess_n":DATA["catie_results_prose"]["randomized_and_received_at_least_one"]-sum(used),
   "all_stop_flow_n":sum(flow_stopped),"all_stop_table2_n":sum(C["any_stop"]),
   "all_stop_flow_percent":r(100*sum(flow_stopped)/sum(rand)),
   "all_stop_table2_percent":r(100*sum(C["any_stop"])/sum(used)),
   "other_reasons_after_exposure": vec_minus(A["other"],unexposed),
   "entered_second_stage_n":sum(A["entered_phase2"]),
   "finished_stage1_n":sum(A["completed_phase1"]),
   "followup_week12_composite_response_events": sum(C["week12_CGIC_response_with_continued_phase1"]),
   "followup_week12_observed_score_n":sum(C["week12_CGIC_score_observed"]),
   "percent_by_arm":{k: proportions(v,used) for k,v in {
      "any_stop":C["any_stop"],"efficacy_stop":lack,"adverse_stop":adverse,
      "CGIC_response_in_mITT":C["week12_CGIC_response_with_continued_phase1"]}.items()},
   "adverse_stop_table3_denominator_percent_alternative":proportions(adverse,rand),
   "raw_stop_risk_differences_vs_placebo_pp":{k:[r(100*(a/nn-v[-1]/used[-1])) for a,nn in zip(v[:-1],used[:-1])]
                                            for k,v in {"lack_efficacy":lack,"intolerability_composite":adverse}.items()},
   "HR_log_symmetric_95_percent_CI_rounding_controls":{}
   },"Tu_et_al_2018":{"three_arm_ANOVA_conditional_on_table_N_and_ordinary_model":{}}
}

for k,v in C.items():
    if k.endswith("HR_CI_vs_placebo"):
        checks=[]
        for h,l,u in v:
            allowed=(sqrt((l-.005)*(u-.005)),sqrt((l+.005)*(u+.005)))
            checks.append(intersect(allowed,(h-.005,h+.005)))
        assert all(checks)
        x["CATIE_AD"]["HR_log_symmetric_95_percent_CI_rounding_controls"][k]=checks

n=DATA["cn_n"]
d2=sum(n)-3
records=x["Tu_et_al_2018"]["three_arm_ANOVA_conditional_on_table_N_and_ordinary_model"]
for name,(m,s,h,p) in DATA["cn_anova"].items():
    m,s=list(map(q,m)),list(map(q,s))
    z=ordinary_f(n,m,s)
    ab=conservative_f_interval(n,m,s)
    fprint,pprint=round_interval(h),round_interval(p)
    p_from_printed_f_range=(f_tail(fprint[1],d2),f_tail(fprint[0],d2))
    records[name]={
        "printed_F_and_P":[h,p],"F_from_printed_central_moments":r(z),"P_from_central_moments":r(f_tail(z,d2)),
        "F_enclosing_interval_over_input_rounding":[r(v) for v in ab],
        "P_enclosing_interval_over_input_rounding":[r(f_tail(v,d2)) for v in reversed(ab)],
        "printed_F_compatible_with_conservative_interval":intersect(ab,fprint),
        "printed_P_compatible_with_conservative_interval":intersect((f_tail(ab[1],d2),f_tail(ab[0],d2)),pprint),
        "printed_F_and_P_mutually_compatible_at_reported_n":intersect(p_from_printed_f_range,pprint),
    }
    if name.startswith(("BPRS","MMSE")): records[name]["integer_total_moment_check"]=integer_f(n,m,s,h)

assert records["MMSE_baseline"]["integer_total_moment_check"]["candidate_tables_printing_F"]==0
assert not records["MMSE_baseline"]["printed_F_and_P_mutually_compatible_at_reported_n"]
assert not records["PR_baseline"]["printed_F_compatible_with_conservative_interval"]
assert {k for k,v in records.items() if not v["printed_F_and_P_mutually_compatible_at_reported_n"]}=={"MMSE_baseline"}
x["Tu_et_al_2018"]["residual_df_matching_printed_baseline_MMSE_F_and_P"]= [
     d for d in range(1,d2+1)
     if intersect((f_tail(round_interval(1.577)[1],d),f_tail(round_interval(1.577)[0],d)),round_interval(.214))]
pro=DATA["cn_qtc_prolonged"]
n2=n[0]+n[1]
a=pro["week4"]
qt=x["Tu_et_al_2018"]["QTc_prolongation_fixed_margins_probability_order_two_sided"] = {
    "baseline_three_arms":r(fisher_probability_order(n,pro["baseline"])),
    "week4_three_arms":r(fisher_probability_order(n,a)),
    "week4_pooled_drug_vs_control":r(fisher_probability_order([n2,n[2]],[a[0]+a[1],a[2]])),
    "week4_olanzapine_vs_control":r(fisher_probability_order([n[0],n[2]],[a[0],a[2]])),
    "week4_quetiapine_vs_control":r(fisher_probability_order([n[1],n[2]],[a[1],a[2]])),
}
assert round(qt["week4_three_arms"],3)==pro["P_printed_in_text_and_abstract"]
assert all(round(qt[k],3)!=pro["P_printed_in_text_and_abstract"] for k in qt if "_vs_" in k)
print(json.dumps(x,indent=2,ensure_ascii=False,sort_keys=True))
