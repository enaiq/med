#!/usr/bin/env python3
"""Pure-Python reconstruction of published aggregate tables (not participant data)."""
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path
from statistics import NormalDist
import json
import math
import sys

ROOT = Path(__file__).resolve().parent
IN = json.loads((ROOT/'inputs.json').read_text())

def pct(n, den, dp=1):
    return str((D(n)*100/D(den)).quantize(D(1).scaleb(-dp), rounding=ROUND_HALF_UP))

def possible_denominators(row, cap):
    k, shown = row
    return [den for den in range(max(k,1),cap+1) if pct(k,den)==shown]

def pearson_2_by_3(positives, total):
    all_n, all_yes = sum(total), sum(positives)
    stat=0.0
    for y, n in zip(positives,total):
        ey=n*all_yes/all_n
        en=n-ey
        stat += (y-ey)**2/ey+(n-y-en)**2/en
    return round(math.exp(-stat/2),8)   # df=2

def rate_inversion(rows, cap):
    z=NormalDist().inv_cdf(.975)
    out={}
    for name,(printed,l,u) in rows.items():
        m,l,u=map(float,(printed,l,u))
        inv=(2*z/math.log(u/l))**2
        fits=[]
        endpoint_only=[]
        for cases in range(1,cap+1):
            g=math.exp(z/math.sqrt(cases))
            lo=max((l-.05)*g,(u-.05)/g)
            hi=min((l+.05)*g,(u+.05)/g)
            if lo<=hi:
                endpoint_only.append({'n':cases,'possible_unrounded_centres':[round(lo,6),round(hi,6)]})
                if max(lo,m-.05)<=min(hi,m+.05):
                    fits.append(cases)
        out[name]={'n_from_unrounded_endpoint_ratio':round(inv,5),'feasible_integer_n_with_all_three_rounded_values':fits,
                   'feasible_integer_n_with_endpoints_alone':endpoint_only,
                   'geometric_centre':round(math.sqrt(l*u),5),
                   'minimum_distance_point_to_log_ci_centre':round(max(0,math.sqrt((l-.05)*(u-.05))-(m+.05),
                              (m-.05)-math.sqrt((l+.05)*(u+.05))),5)}
    return out

def read_ordered_interval(values):
    rate, lo, hi = map(D, values)
    return {'printed_lower_above_upper':lo>hi,'bounds_order_difference':str(lo-hi),
            'point_above_both_printed_ends':rate>max(lo,hi),'min_gap_after_0_1_rounding':str(rate-max(lo,hi)-D('0.1'))}

def audit(data):
    x=data['xu_mci']
    header=x['table_2_header_n']; reverse=[header[0],header[2],header[1]]
    rows={}
    for k,v in x['table_2_n_percent_rows'].items():
        count=[p[0] for p in v]; shown=[p[1] for p in v]
        fixed=[pct(c,d) for c,d in zip(count,header)]
        swapped=[pct(c,d) for c,d in zip(count,reverse)]
        rows[k]={'integer_counts_sum':sum(count),'recalc_header_group_percent':fixed,'recalc_reversed_exposure_group_percent':swapped,
                 'printed_matches_header':[a==b for a,b in zip(shown,fixed)],
                 'printed_matches_reversed_exposure_groups':[a==b for a,b in zip(shown,swapped)],
                 'compatible_subset_n_under_printed_groups':[possible_denominators(p,d) for p,d in zip(v,header)]}
    med=x['median_time_and_printed_ci_years']
    r={}
    for k,(m,l,h) in med.items():
        m,l,h=map(D,(m,l,h))
        r[k]={'point_inside_displayed_ci':l<=m<=h,'displayed_lower_limit_minus_point_years':str(l-m),
              'minimum_gap_with_rounding_of_both_to_0_01_years':str(l-m-D('0.01'))}
    ac=data['accordion_mind']; ds=ac['cognitive_visit_completed']; mr=ac['mri_measured']
    k={'surviving_of_original':pct(ac['cognition_alive'],ac['cognition_baseline'],2),
       'consented_of_surviving':pct(ac['cognition_consented'],ac['cognition_alive'],2),
       'visited_of_original':pct(ds,ac['cognition_baseline'],2),
       'visited_of_surviving':pct(ds,ac['cognition_alive'],2),
       'visited_of_consented':pct(ds,ac['cognition_consented'],2),
       'visit_versus_measured_dsst_difference':ds-ac['cognitive_dsst_80m_measured'],
       'surviving_mri_of_original_mri':pct(ac['mri_alive'],ac['mri_baseline'],2),
       'consented_mri_of_surviving_mri':pct(ac['mri_consented'],ac['mri_alive'],2),
       'scanned_of_surviving_mri':pct(mr,ac['mri_alive'],2),
       'scanned_of_consented_mri':pct(mr,ac['mri_consented'],2)}
    ars=rate_inversion(x['table_4_age_sex_education_standardized_rate_all_dementia'],sum(header))
    ad=rate_inversion(x['table_4_age_sex_education_standardized_rate_alzheimer_dementia'],sum(header))
    ref=data["guideline_ref_dois"]
    return {'xu_table_2_rows':rows,'xu_median_ci':r,
            'xu_table_3_dementia_rate_ci':read_ordered_interval(x['table_3_cognitively_intact_diabetes_all_dementia_rate_with_printed_bounds']),
            'published_difference_of_medians_years':str(D(med['without_either'][0])-D(med['diabetes_or_prediabetes'][0])),
            'table_2_pearson_positive_controls':{'MCI_subtypes_pairwise_counts_keep_printed_pairs':pearson_2_by_3([113,2,5],reverse),
              'female':pearson_2_by_3([203,14,14],header),'education':pearson_2_by_3([118,6,4],header)},
            'xu_table_4_all_dementia_log_wald_inversion':ars,'xu_table_4_alzheimer_log_wald_inversion':ad,
            'accordion_mind_recalculated_percentages':k,
            'guideline_reference_identity':{'260_printed_duplicates_261':ref['260_printed']==ref['261_printed_and_metadata_doi'],
              '260_printed_links_to_metadata':ref['260_printed']==ref['260_metadata_doi'],
              '262_printed_links_to_folstein_mmse':ref['262_printed']==ref['folstein_mmse_doi'],
              '262_printed_links_to_borson_mini_cog':ref['262_printed']==ref['262_metadata_doi']}}

if __name__=='__main__':
    s=json.dumps(audit(IN),ensure_ascii=False,sort_keys=True,indent=2)+'\n'
    if '--check' in sys.argv:
        assert (ROOT/'results.json').read_text()==s
        print('results.json checks')
    else:
        sys.stdout.write(s)
