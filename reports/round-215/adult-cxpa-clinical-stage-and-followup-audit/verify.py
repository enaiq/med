"""Check published age-confirmed CXPA group summaries with exact arithmetic."""
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction as F
from functools import lru_cache
from json import dumps

def show_pct(k,n,prec=1):
    return str((D(100*k)/D(n)).quantize(D(1).scaleb(-prec),rounding=ROUND_HALF_UP))

def pband(tenth_of_pct):
    # A printed percentage at 0.1 pp yields a closed rounding interval.
    return F(2*tenth_of_pct-1,2000), F(2*tenth_of_pct+1,2000)

def local_skeletal_paths(n,target,dmax):
    lo,hi=pband(target)
    out=[]
    def recur(sequence,life,d):
        if lo<=life<=hi:
            out.append((sequence,d))
        r=n-len(sequence)
        if r==0 or life<lo:
            return
        recur(sequence+'C',life,d)
        if d<dmax:
            recur(sequence+'D',life*F(r-1,r),d+1)
    recur('',F(1),0)
    return out

def some_compatible_ordinary_KM():
    # Each ordinary KM record has one or more sequential risk-set
    # orderings; ties can be represented by consecutive deaths first.
    # C/D are generic aggregate censor/event roles with no timestamps or identities.
    # Return only existence, never a path.
    lo,hi=pband(719)
    for p,dp in local_skeletal_paths(16,889,5):
        for q,dq in local_skeletal_paths(6,267,5):
            if dp+dq>5:
                continue
            @lru_cache(None)
            def recur(i,j,s):
                if s<lo:
                    return False
                if i==len(p) and j==len(q):
                    return s<=hi
                r=22-i-j
                if i<len(p):
                    ns=s*F(r-1,r) if p[i]=='D' else s
                    if recur(i+1,j,ns):
                        return True
                if j<len(q):
                    ns=s*F(r-1,r) if q[j]=='D' else s
                    if recur(i,j+1,ns):
                        return True
                return False
            if recur(0,0,F(1)):
                return True
    return False

stages=(2,10,6,4)
r=(sum(stages[:2]),sum(stages[2:]))
discussion=(6,16)
site_counts=(6,16) # submandibular, parotid
assert sum(stages)==sum(discussion)==sum(site_counts)==22
assert r==(12,10) and discussion==site_counts
min_change=abs(r[0]-discussion[0])
compatible=some_compatible_ordinary_KM()
assert compatible
fail_before_union=20+14-7
assert fail_before_union==27

res={
 "chang_adult_cohort": {
   "age_range":[24,84],
   "n":22,
   "clinical_stage_I_to_IV_patients_section":list(stages),
   "early_late_from_patients_section":list(r),
   "early_late_printed_discussion":list(discussion),
   "site_submandibular_parotid_order": list(site_counts),
   "minimum_disagreement_if_same_binary_classification_of_all_22":min_change,
   "early_late_patients_pct":[show_pct(k,22) for k in r],
   "early_late_discussion_pct":[show_pct(k,22) for k in discussion],
   "observed_relapse_groups_distant_alone_and_combined":[4,4],
   "overall_distant_and_locoregional_pct_positive_control":[show_pct(8,22),show_pct(4,22)],
   "whole_and_subgroup_five_year_OS_stated_percentages":[71.9,88.9,26.7],
   "some_synthetic_coherent_KM_aggregate_state_exists_at_most_five_deaths":compatible
 },
 "zhao_adult_cohort": {
   "n_all_major_salivary_sites":51,"n_parotid_subset":27,"age_range":[23,86],
   "median_followup_months_abstract_and_results":[54,47],
   "printed_results_followup_range":[5,159],
   "absolute_median_difference_months":7,
   "minimum_same_field_gap_after_disclosed_precision_rounding_months":6,
   "all_cohort_loco_distant_both_counts":[20,14,7],
   "their_union":fail_before_union,
   "original_loco_and_distant_rates_pct":[show_pct(20,51),show_pct(14,51)],
   "chang_discussion_explicit_ref_8_loco_and_distant_rates_pct":["39.2","27.5"]
 }
}
print(dumps(res,indent=2,ensure_ascii=False))
