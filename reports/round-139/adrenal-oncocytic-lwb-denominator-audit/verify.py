#!/usr/bin/env python3
"""Exact checks of printed adrenal oncocytic neoplasm aggregates."""
from fractions import Fraction as F
from math import comb
import json


def pct(k,n):
    return round(float(F(100*k,n)),8)


def candidates(k, displayed, decimals=1):
    """All positive integer denominators allowing nearest printed percentage."""
    p = F(str(displayed))
    step = F(1,2*10**decimals)
    assert p > step
    upper_n = 100*k//(p-step)
    return [n for n in range(k, upper_n+1) if p-step <= F(100*k,n) < p+step]


def review():
    groups=[58,47,30]
    classified=[117,78,83]
    cols=[
        ('ao_local',2,'1.5',58),
        ('aonump_local',1,'0.7',47),
        ('aonump_metastasis',1,'0.7',47),
        ('aoc_local',7,'5.1',30),
        ('aoc_metastasis',5,'3.7',30)]
    out={}
    sets=[]
    for name,j,shown,group in cols:
        possible=candidates(j,shown)
        out[name]=dict(events=j, printed_pct=float(shown), using_pooled_n_135_pct=pct(j,135),
                       using_line_n_pct=pct(j,group), nearest_rounding_denominators=possible)
        sets.append(set(possible))
    both=sorted(set.intersection(*sets))
    satisfied_135=sum(135 in ds for ds in sets)
    assert both==[136] and satisfied_135==4
    death=[dict(events=k, printed_pct=float(p), using_135_pct=pct(k,135), group_n=n,
                group_pct=pct(k,n), nearest_rounding_denominators=candidates(k,p,d))
           for k,p,n,d in [(2,'4.2',47,1),(9,'30',30,0)]]
    assert death[0]['nearest_rounding_denominators']==[48]
    assert death[1]['nearest_rounding_denominators']==[30]
    text_tp=[41.3,34.8,32.5]
    # Bounds on a binary reported-event attribute, not Kaplan-Meier estimates.
    aoc_min,aoc_max=F(7,83),F(7+(83-30),83)
    ao_min,ao_max=F(2,117),F(2+(117-58),117)
    assert sum(groups)==135 and sum(classified)==278
    return dict(articles=136, literature_cases=287, classified=classified, followed=groups,
                unclassified=287-sum(classified), reported_followup_pct=47.1,
                all_followed_pct=pct(sum(groups),287), rate_columns=out, death_columns=death,
                common_nearest_rounding_denominator=both,
                denominators_consistent_with_all_displayed_event_cells={'local_recurrence_and_metastasis':136,'aonump_tumor_deaths':48,'aoc_tumor_deaths':30},
                number_of_5_event_cells_matching_denominator_135=satisfied_135,
                followup_numbers_in_both_text_mean_and_table_median_months=text_tp,
                followed_proportion_in_lwb_groups_pct=[pct(a,b) for a,b in zip(groups,classified)],
                aoc_reported_event_missingness_conditional_pct=[round(float(x*100),8) for x in (aoc_min,aoc_max)],
                aoc_recurrence_or_metastasis_n_possible=[max(7,5),min(7+5,30)],
                aoc_vs_ao_reported_event_risk_ratio_bounds_if_missing_completed=
                    [round(float(aoc_min/ao_max),8),round(float(aoc_max/ao_min),8)])


def wei():
    n,m=44,15
    chance=F(m*m+(n-m)**2,n*n)
    def summary(common_min):
        t_max=m
        dmax=2*(m-common_min)
        agreement_min=F(n-dmax,n)
        kappa=(agreement_min-chance)/(1-chance)
        return dict(joint_malignant_range=[common_min,t_max], discordant_n_range=[0,dmax],
                    minimum_agreement_pct=round(float(100*agreement_min),8),
                    maximum_agreement_pct=100.0, min_kappa=round(float(kappa),8), max_kappa=1.0)
    # Given the printed two margins, the two opposite discordant counts match
    # in all integer cross-tables. The conditional binomial test is centered.
    t_min=max(0,2*m-n)
    exact_p_when_testable=set()
    for t in range(t_min,m):
        b,c=m-t,m-t
        assert b==c and b+c>0
        weights=[comb(b+c,k) for k in range(b+c+1)]
        p=F(sum(w for w in weights if w<=weights[b]),2**(b+c))
        exact_p_when_testable.add(float(p))
    assert exact_p_when_testable=={1.0}
    narrow_min=m//2+1
    assert summary(t_min)['discordant_n_range']==[0,30]
    assert summary(narrow_min)['discordant_n_range']==[0,14]
    return dict(total=n, lwb_groups=[26,3,15], helsinki_groups=[29,15],
                abstract_no_significant_difference_p_reported='P>0.05',
                mathematical_marginals_only=summary(t_min),
                conditional_majority_Ki67_above_20_and_common_Helsinki_threshold=summary(narrow_min),
                exact_mcnemar_for_at_least_one_discordance=list(exact_p_when_testable),
                exact_mcnemar_with_no_discordance='no discordant pair',
                minimum_both_high_mitoses_and_necrosis_in_reported_lwb_malignancy=max(0,13+11-15),
                both_abstracts_left_count=27, computed_left_pct=pct(27,44))


if __name__=='__main__':
    print(json.dumps(dict(review_2023=review(), wei_2021=wei(),
                          controls=dict(lwb_original_groups=[2,4,4], earlier_review_2018_n=140,
                                        earlier_review_2018_malignant_five_year_os_pct=47,
                                        pumch_total_n=5,pumch_uncertain_n=2,
                                        pku_adenoma_n=4)),
                     ensure_ascii=False,sort_keys=True,indent=2))
