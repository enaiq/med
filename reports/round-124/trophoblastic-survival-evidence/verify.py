#!/usr/bin/env python3
"""R124: offline public aggregate checks; emits ranges and counts only."""
from fractions import Fraction as F
from math import comb, erfc, exp, log, sqrt
import json


def round_matches(x, p, decimals):
    # x is a fraction on the 0–1 probability scale; p is in percentage points.
    center = F(str(p))/100
    half = F(1, 2 * 100 * 10**decimals)
    return center-half <= x < center+half


def invert_pct(p, mean_digits, max_n):
    return [(k,n) for n in range(1,max_n+1) for k in range(n+1)
            if round_matches(F(k,n),p,mean_digits)]


def split_support(n, d):
    # Supply size at entry and event count at the time point. Enumerate all KM
    # values over ordering of tied or untied deaths and right-censors; a distinct
    # group member remains after the last death for the positive branches.
    from functools import lru_cache

    @lru_cache(None)
    def state(available, events_left):
        if events_left == 0:
            return frozenset((F(1),))
        if available < events_left:
            return frozenset()
        ans = set(state(available-1, events_left))
        for x in range(1,min(events_left,available)+1):
            ans |= {F(available-x,available)*rest
                    for rest in state(available-x,events_left-x)}
        return frozenset(ans)

    return state(n,d)


def marginals():
    high10 = {d:[p for p in split_support(6,d) if round_matches(p,16.7,1)] for d in range(6)}
    high10_ds = [d for d, support in high10.items() if support]
    assert high10_ds == [5]
    # Positive S with five deaths among six at entry precludes a high-group
    # censor before the last death, hence only true fractions (6-d)/6 earlier.
    high5_ds = [d for d in range(6) if round_matches(F(6-d,6),33.3,1)]
    low10_risk = [n for n in range(1,26) if round_matches(F(n-1,n),90.9,1)]
    assert high5_ds == [4] and low10_risk == [11]
    return high5_ds[0], high10_ds[0], low10_risk[0]


def enumerate_configs(first_h_deaths, low_risk_at_death, five=84.0, ten=71.1, places=1):
    def norm(d,r):
        return F(r-d,r)

    def early(h, last_low, s, seq):
        if h == first_h_deaths:
            if round_matches(s, five, places):
                yield s,seq,last_low
            return
        for d in range(1,first_h_deaths-h+1):
            for r in range(low_risk_at_death,last_low+1):
                yield from early(h+d,r,s*norm(d,6-h+r),seq+((6-h,r,d,0),))

    early_entries = list(early(0,25,F(1),()))
    assert first_h_deaths == 4 and low_risk_at_death == 11
    out = []
    ln = low_risk_at_death
    for s,seq,last_low in early_entries:
        # High-group last death, then low-group only death, with or without
        # censoring of the remaining high-group participant before the latter.
        for low_risk in range(ln,last_low+1):
            for high_remaining in (0,1):
                st=s*norm(1,2+low_risk)*norm(1,high_remaining+ln)
                if round_matches(st,ten,places):
                    out.append((seq+((2,low_risk,1,0),(high_remaining,ln,0,1)),"high_before_low"))
        # Low group dies first. With its sole event spent, any decrease before
        # the later high-group death is a censor.
        for low_risk in range(ln):
            st=s*norm(1,2+ln)*norm(1,2+low_risk)
            if round_matches(st,ten,places):
                out.append((seq+((2,ln,0,1),(2,low_risk,1,0)),"low_before_high"))
        st=s*norm(2,2+ln)
        if round_matches(st,ten,places):
            out.append((seq+((2,ln,1,1),),"tied"))
    assert len(out)==len(set(out))
    return early_entries,out


def partial(A, beta, mode):
    h=exp(beta)
    u=0.0
    info=0.0
    for a,b,d1,d0 in A:
        d=d1+d0
        u+=d1
        for j in range(d):
            fraction=j/d if mode=="efron" else 0
            aa,bb=a-fraction*d1,b-fraction*d0
            p=aa*h/(aa*h+bb)
            u-=p
            info+=p*(1-p)
    return u,info


def cox(A,mode):
    l,r=-26,26
    if partial(A,l,mode)[0]<=0 or partial(A,r,mode)[0]>=0:
        return None
    for _ in range(78):
        z=(l+r)/2
        if partial(A,z,mode)[0]>0:
            l=z
        else:
            r=z
    b=(l+r)/2
    se=1/sqrt(partial(A,b,mode)[1])
    z95=1.959963984540054
    return (exp(b),exp(b-z95*se),exp(b+z95*se),erfc(abs(b/se)/sqrt(2)))


def logrank(A):
    score=0.
    var=0.
    for a,b,d1,d0 in A:
        d=d1+d0
        n=a+b
        score+=d1-d*a/n
        if n>1:
            var += d*(n-d)*a*b/(n*n*(n-1))
    if var>0:
        return erfc(abs(score)/sqrt(2*var))
    return 1.


def frontiers_checks():
    early_h, late_h, ln = marginals()
    early,configs=enumerate_configs(early_h,ln)
    assert len(early)==100 and len(configs)==240
    exactfit={}
    for mode in ("breslow","efron"):
        vals=[cox(A,mode) for A,_ in configs]
        vals=[a for a in vals if a]
        near=min(vals,key=lambda q: abs(q[0]-26.26))
        hit=[v for v in vals if 26.255<=v[0]<26.265]
        assert len(hit)==0
        exactfit[mode]={"finite_configurations":len(vals),
                        "all_hr_min_max":[round(min(x[0] for x in vals),8),round(max(x[0] for x in vals),8)],
                        "nearest_hr":round(near[0],8),"rounded_hr_26_26_matches":len(hit)}
    ps=[logrank(A) for A,_ in configs]
    p_wald_imp=erfc(log(26.26)/(log(233.0/2.96)/(2*1.959963984540054)*sqrt(2)))
    stage_deaths=[d for d in range(16) if any(round_matches(p,88.9,1) for p in split_support(15,d))]
    assert stage_deaths == [1]
    rfs_control=[p for p in split_support(15,2) if round_matches(p,83.1,1)]
    assert rfs_control==[F(54,65)]
    sensitivity = invert_pct(83.3,1,6)
    specificity = invert_pct(96.0,1,25)
    assert sensitivity==[(5,6)] and specificity==[(24,25)]
    # Exact two-sided Fisher, probability ordering, for the same last-status table.
    probs=[F(comb(6,k)*comb(25,6-k),comb(31,6)) for k in range(7)]
    fsum=sum(p for p in probs if p<=probs[5])
    return {
        "stage_i_table4_5_year_os_percent":88.9,"stage_i_baseline_n":15,
        "compatible_stage_i_deaths_by_5_before_joint_constraints":stage_deaths,
        "stage_i_table2_deaths_all_followup":1,
        "stage_i_rfs_83_1_percent_exact_control":str(rfs_control[0]),
        "stage_i_table2_deaths_in_group_with_table4_5_year_100_percent":1,
        "one_death_os_ceiling_full_n31_percent":round(100*30/31,7),
        "one_death_os_ceiling_chemo_only_n4_percent":75,
        "incidence_31_of_2259_percent":round(100*31/2259,7),
        "stage_partition_total":sum((15,2,11,3)),
        "pathology_after_excluding_mixed":34-(1+2),
        "roc_reported_target_months":120,"roc_reported_median_followup_months":46,
        "roc_independent_observed_outcomes_at_least_n_46_or_earlier_if_raw_median":16,
        "roc_max_possible_observed_120_month_controls_if_raw_median":15,
        "roc_integer_sensitivity_candidates":sensitivity,"roc_integer_specificity_candidates":specificity,
        "roc_minimum_ten_year_controls_without_observed_120_month_status_if_empirical":10,
        "observed_status_threshold_fisher_two_sided_control":round(float(fsum),10),
        "km_cox_compatibility":{
            "early_risk_configurations":len(early),"all_joint_configs":len(configs),
            "order_counts":{k:sum(label==k for _,label in configs) for k in ("high_before_low","low_before_high","tied")},
            "early_high_group_deaths":early_h,
            "high_group_deaths_by_ten_years":late_h,
            "low_group_risk_at_sole_death":ln,
            "only_untied_death_configurations":sum(all(d1+d0==1 for _,_,d1,d0 in A) for A,_ in configs),
            "cox_unadjusted_if_same_risk_set":exactfit,
            "ordinary_logrank_p_min_max":[float(f"{min(ps):.10g}"),float(f"{max(ps):.10g}")],
            "p_wald_using_printed_hr_and_ci_as_one_log_wald":round(p_wald_imp,10)}
    }


def external_checks():
    return {
        "yang21":{"baseline_n":21,"normal_marker_n":5,"5_to_1000_n":12,
                  "at_least_1000_n":4,"elevated_n_from_table":21-5,"elevated_n_stated_in_abstract":18,
                  "chemo_n_in_results":18,"stage_iv_n":4,"whole_cohort_os_events":4,
                  "stage_iv_os_events":4,"non_stage_iv_os_events":0,
                  "pathology_sample_flow_check":11+6+4},
        "li10":{"stage_partition_total":5+2+3,"treated_partition_total":2+8},
        "zhao108":{"pstt_among_all_gtn_pct":round(100*108/3581,8),
                   "stage_i_table_split_total":49+22,"os_events":7,"relapses":11},
        "frijstein54":{"pure_ett":45,"mixed":9,"aggregate":45+9,
                       "pure_fraction_pct":round(100*45/54,6)}
    }


if __name__=="__main__":
    print(json.dumps({"liu31":frontiers_checks(),"external":external_checks()},
                     ensure_ascii=False,indent=2,sort_keys=True))
