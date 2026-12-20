#!/usr/bin/env python3
"""Offline recomputation from printed aggregates and a synthetic design."""
from fractions import Fraction as F
from math import erfc, log, sqrt
from statistics import NormalDist
import json


def rank(rows):
    a = [[F(x) for x in row] for row in rows]
    h, w = len(a), len(a[0])
    pivots = 0
    for j in range(w):
        i = next((i for i in range(pivots,h) if a[i][j]), None)
        if i is None:
            continue
        a[pivots], a[i] = a[i], a[pivots]
        d = a[pivots][j]
        a[pivots] = [z/d for z in a[pivots]]
        for k in range(h):
            if k != pivots and a[k][j]:
                d = a[k][j]
                a[k] = [x-d*y for x,y in zip(a[k],a[pivots])]
        pivots += 1
        if pivots == h:
            break
    return pivots


def crossing(k):
    cells = [(x,y) for x in range(2) for y in range(k)]

    def design(cells2):
        m = [[1,x]+[int(y==j) for j in range(1,k)] for x,y in cells2]
        f = [row+[x*int(y==j) for j in range(1,k)]
             for row,(x,y) in zip(m,cells2)]
        r0,r1 = rank(m),rank(f)
        return dict(main_rank=r0, full_rank=r1, incremental_interaction_rank=r1-r0)

    full = design(cells)
    by_drop = [design([c for c in cells if c!=i]) for i in cells]
    assert full['full_rank'] == 2*k
    assert all(z['full_rank']==2*k-1 and z['incremental_interaction_rank']==k-2 for z in by_drop)
    result = dict(complete=full, groups_tried_for_deletion=len(cells),
                  each_deleted=by_drop[0])
    if k==2:
        depend = {(1,1):lambda x,y:0,(1,0):lambda x,y:x,
                  (0,1):lambda x,y:y,(0,0):lambda x,y:x+y-1}
        assert all(x*y==dep(x,y) for target,dep in depend.items()
                   for x,y in cells if (x,y)!=target)
        result['ordered_deleted_cell_then_product_column'] = \
            [['11','0'],['10','x'],['01','y'],['00','x+y-1']]
    return result


def wald(point, lo, hi):
    q = NormalDist().inv_cdf(.975)
    se = log(hi/lo)/(2*q)
    return round(erfc(abs(log(point))/se/sqrt(2)),10)


def or_transform(odds_ratio, p0):
    p1 = odds_ratio*p0/(1-p0+odds_ratio*p0)
    return dict(baseline_risk=float(p0), event_risk=float(p1),
                risk_ratio=round(float(p1/p0),8))


def main():
    org = F('5.4')
    dates_old, dates_new = (1996,2018),(2000,2022)
    white_new, hispanic_inside, non_hispanic_inside = 29,17,12
    white_old = 17
    assert white_new==hispanic_inside+non_hispanic_inside
    overlapping_years = 1+min(dates_old[1],dates_new[1])-max(dates_old[0],dates_new[0])
    assert overlapping_years == 19
    r = dict(
      synthetic_design_two_race_groups=crossing(2),
      synthetic_design_five_race_groups=crossing(5),
      original_OR_and_time_models=dict(
        haupt=dict(registries=18, years=list(dates_old), n=100, published_or=5.4,
                   published_ci=[1.09,26.9], published_p=.04,
                   wald_p_implied_approx=wald(5.4,1.09,26.9)),
        wang=dict(years=list(dates_new), n_identified=148, n_analysed=147,
                  published_cox_hr=1.17, cox_ci=[.71,1.93],
                  published_fine_gray_shr=1.01, fine_gray_ci=[.58,1.76],
                  published_dropped_cell_p=1.0),
        common_calendar_years=overlapping_years,
        purely_arithmetic_OR_to_RR_at_5_4=[or_transform(org,F(1,10)),or_transform(org,F(1,4)),
                                           or_transform(org,F(1,2)),or_transform(org,F(3,4))]),
      white_reclassification=dict(published_later_white_n=white_new,
                                  published_later_hispanic_white_n=hispanic_inside,
                                  published_later_nonhispanic_white_n=non_hispanic_inside,
                                  percent_hispanic_of_later_white=round(100*hispanic_inside/white_new,8),
                                  earlier_white_n=white_old,
                                  hypothetical_minimum_if_all_the_earlier_white_were_in_the_later_white=
                                      max(0,white_old-non_hispanic_inside)),
      pathology_public_comparison=dict(chinese_2025_case_series_n=3, gupta_comparator_total_n=52,
                                       ohe_rmc_n=33,ohe_CDC_n=38,ohe_FH_Rcc_n=29,
                                       ohe_total_n=33+38+29,sirohi_medullary_like_n=5,
                                       elwood_total_n=20, elwood_loss_n=3,
                                       elwood_loss_pct=100*3/20))
    assert round(r['original_OR_and_time_models']['haupt']['wald_p_implied_approx'],2)==.04
    assert r['original_OR_and_time_models']['purely_arithmetic_OR_to_RR_at_5_4'][2]['risk_ratio']==1.6875
    print(json.dumps(r,ensure_ascii=False,sort_keys=True,indent=2))


if __name__=='__main__':
    main()
