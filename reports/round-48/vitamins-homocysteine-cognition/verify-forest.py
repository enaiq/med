#!/usr/bin/env python3
"""Audit transcribed aggregate rows against the published forest plot scales."""
from argparse import ArgumentParser
from hashlib import sha256
from json import loads, dumps
from math import sqrt
from pathlib import Path
from statistics import NormalDist

def effect(row):
    a, sa, n, b, sb, m = row
    df = n+m-2
    sd = sqrt(((n-1)*sa*sa+(m-1)*sb*sb)/df)
    g = (1-3/(4*df-1))*(a-b)/sd
    return g, 1/n+1/m+g*g/(2*(n+m))

def fixed(rows):
    gv = [effect(r) for r in rows]
    w = [1/v for _, v in gv]
    total = sum(w)
    mean = sum(wi*g for wi,(g,_) in zip(w,gv))/total
    se = 1/sqrt(total)
    z = NormalDist().inv_cdf(0.975)
    return {
        'smd_ci95': [round(v,8) for v in [mean, mean-z*se,mean+z*se]],
        'z': round(mean/se,8),
        'weight_percent': [round(100*v/total,8) for v in w],
        'Q': round(sum(wi*(g-mean)**2 for wi,(g,_) in zip(w,gv)),8),
    }

def main():
    p=ArgumentParser()
    p.add_argument('--figures',type=Path,help='directory with wang.fig3.jpg, wang.fig4.jpg, wang.fig5.jpg')
    a=p.parse_args()
    d=loads(Path(__file__).with_name('forest-inputs.json').read_text())
    if a.figures:
        for i,h in d['figure_sha256'].items():
            assert sha256((a.figures/f'wang.fig{i}.jpg').read_bytes()).hexdigest()==h
    fs, ar = d['figure_3A'],d['figure_3B']
    ca = [int(sum(r[i] for r in fs)) for i in [2,5]]
    assert ca == [412,411]
    ma = sum(fs[j][2]+fs[j][5] for j in [2,3,4])
    cap = d['historical_parent_capacity']
    g, b = fixed(fs), fixed(ar)
    assert [round(y,2) for y in g['smd_ci95']]==d['printed_figures']['FSIQ']
    assert [round(y,2) for y in b['smd_ci95']]==d['printed_figures']['arithmetic']
    assert [round(y,1) for y in g['weight_percent']]==d['printed_3A_weight_percent']
    mt = d['ma_source_tables']
    assert fs[2]==fs[4]==mt['six_month_fsiq']
    assert ar[2]==ar[4]==mt['six_month_arithmetic']
    assert fs[3]==mt['same_source_six_month_z_fsiq']!=mt['same_source_twelve_month_z_fsiq']
    equal={k:sum(x==y for x,y in zip(u,v)) for k,(u,v) in d['two_labeled_Ma_rows'].items()}
    assert [k for k,v in equal.items() if v==6]==['3A','3B','4B','4C','5A']
    same_source={k:sum(x==y for x,y in zip(d['six_month_source_table3_raw'][k],d['two_labeled_Ma_rows'][k][1])) for k in equal}
    assert same_source==equal
    assert all(d['six_month_source_table3_raw'][k]==v[0] for k,v in d['two_labeled_Ma_rows'].items())
    print(dumps({
        'fig3A_fixed_from_printed_inputs':g, 'fig3B_fixed_from_printed_inputs':b,
        'fig3A_arm_rows':ca, 'fig3A_nominal_N':sum(ca),
        'fig3A_three_linked_report_rows_total':ma,
        'fig3A_linked_reports_excess_row_contributions_minimum':ma-cap,
        'fig3A_distinct_people_upper_bound_from_one_overlap_alone':sum(ca)-ma+cap,
        'fig3A_two_exact_rows_printed_weight_percent':round(sum(d['printed_3A_weight_percent'][j] for j in [2,4]),1),
        'fig3A_three_linked_rows_printed_weight_percent':round(sum(d['printed_3A_weight_percent'][j] for j in [2,3,4]),1),
        'Ma2015_vs_Ma2017_equal_published_input_cells_of_6':equal,
        'Ma2017_cells_equal_to_original_six_month_table3':same_source,
        'published_abstract_fields':d['printed_abstract'], 'published_figure_fields':d['printed_figures'],
        'published_figure_sha256':d['figure_sha256']
    },ensure_ascii=False,indent=2))
if __name__=='__main__':
    main()
