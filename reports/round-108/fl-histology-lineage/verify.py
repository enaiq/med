#!/usr/bin/env python3
"""Recompute the published aggregate checks; optionally match user-held originals."""
from argparse import ArgumentParser
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import comb, erfc, exp, gamma, sqrt
from pathlib import Path


def r8(x):
    return round(float(x), 8)


def pct(a, n):
    return float((Decimal(a) * 100 / n).quantize(Decimal('0.1'), rounding=ROUND_HALF_UP))


def tail(q, df):
    """Chi-square survival for integer degrees of freedom."""
    x = float(q) / 2
    k = 1 if df % 2 else 2
    u = erfc(sqrt(x)) if k == 1 else exp(-x)
    while k < df:
        a = k / 2
        u += exp(-x) * x**a / gamma(a + 1)
        k += 2
    return r8(u)


def pear(rows):
    """Ordinary Pearson without continuity correction; retain exact arithmetic."""
    margins = [sum(a) for a in rows]
    columns = list(map(sum, zip(*rows)))
    n = sum(margins)
    stat = Fraction(0)
    for cells, row_sum in zip(rows, margins):
        for v, col_sum in zip(cells, columns):
            e = Fraction(row_sum * col_sum, n)
            stat += (v-e)**2/e
    df = (len(rows)-1) * (len(columns)-1)
    return {'chi2': r8(stat), 'df': df, 'p': tail(stat, df)}


def binary(rows):
    """Two-sided Fisher, using the probability-ordering definition."""
    (a, b), (c, d) = rows
    first, col, n = a+b, a+c, a+b+c+d
    def w(k):
        return comb(col, k) * comb(n-col, first-k)
    observed = w(a)
    eligible = (w(k) for k in range(max(0, first+col-n), min(first, col)+1))
    return {**pear(rows), 'two_sided_Fisher_p':
            r8(Fraction(sum(x for x in eligible if x <= observed), comb(n, first)))}


def lin():
    # Lin, bilingual abstract and Table 1. Arrays in order 1–2, 3a, 3b, unknown.
    total, lo, hi = [12, 57, 54, 23], [6, 29, 31, 8], [3, 21, 18, 11]
    missing = [f-x-y for f, x, y in zip(total, lo, hi)]
    printed_chi, printed_p = 16.753, .010
    assert list(map(sum, [total, lo, hi, missing])) == [146, 74, 53, 19]
    assert [pct(sum(w[1:]), sum(w)) for w in (hi, lo)] == [94.3, 91.9]
    enc = [lo, hi, missing]
    known2 = [[w[1]+w[2], w[0]] for w in (lo, hi)]
    confirmed3 = [[sum(w[1:3]), w[0]+w[3]] for w in (lo, hi)]
    unknown_as3 = [[sum(w[1:]), w[0]] for w in (lo, hi)]
    assignments, probabilities = [], []
    for extra in product(*(range(v+1) for v in missing)):
        lo2 = [v+e for v, e in zip(lo, extra)]
        hi2 = [v+m-e for v, m, e in zip(hi, missing, extra)]
        assignments.append(pear([lo2, hi2]))
        probabilities.append(pear([[sum(w[1:3]), w[0]] for w in (lo2, hi2)])['p'])
    pet = [[22, 19], [8, 21]]
    ppet = pear(pet)
    assert (round(ppet['chi2'], 3), round(ppet['p'], 3)) == (4.715, .030)
    k67 = [[47, 23], [22, 31]]
    return {
        'cohort': {'domestic_FL_ages_min_and_centers': [18,11],
                   'case_ascertained_1845': '2000–2020',
                   'mixed_at_initial_diagnosis': 146,
                   'incomplete_fraction_19_breakdown': [16,3]},
        'grade_cats': ['1～2','3a','3b','未知'],
        'grade_counts_low_high_and_unstratified': enc,
        'grade3b_total_printed': total[2],
        'grade3_pct_known_among_whole_low_high': [pct(sum(w[1:3]), sum(w)) for w in (lo,hi)],
        'grade3_pct_known_among_knownlow_high': [pct(sum(w[1:3]), sum(w[:3])) for w in (lo,hi)],
        'abstract_rates_reproduced_if_all_unknown_counted_as3_low_high': [pct(sum(w[1:]), sum(w)) for w in (lo,hi)],
        'printed_grade_chi2_and_p': [printed_chi, printed_p],
        'chi2_at_printed_value_df6': tail(printed_chi, 6),
        'Pearson_labeled_groups_2x4': pear(enc[:2]),
        'Pearson_with_unstratified_3x4': pear(enc),
        'binary_if_confirmed3_vs_all_others': binary(confirmed3),
        'binary_if_confirmed3_and_complete_only': binary(known2),
        'binary_if_unknown_counted_as3': binary(unknown_as3),
        'missing_proportion_assignments': {
            'options': len(assignments),
            'max_2x4_ordinary_chi2': max(q['chi2'] for q in assignments),
            'min_2x4_ordinary_p': min(q['p'] for q in assignments),
            'min_binary_complete_grade_p': min(probabilities)},
        'PET_positive_control_counts_low_high': pet,
        'PET_positive_control': ppet,
        'Ki67_only_two_displayed_groups': pear(k67),
        'bilingual_P_sign_for_no_detected_difference': {'Chinese': '>', 'English': '<'}}


# Published Figure 1: native-chart risk table locations and manual aggregate transcription.
RISK = {
    'A': [[1824,481,99,11,4,0]],
    'B': [[1833,629,142,34,4,0]],
    'C': [[152,51,18,6,3,0],[912,207,29,2,2,0],[84,30,19,0,0,0],[436,178,43,16,0,0]],
    'D': [[145,41,15,5,0,0],[908,264,61,18,2,0],[70,43,13,2,0,0],[442,180,44,17,2,0]],
    'E': [[1708,596,136,33,11,0],[119,33,14,0,0,0]],
    'F': [[52,17,17,0],[67,24,7,0]]}
ROI = {
    'A': [55,347,507,427], 'B': [600,332,1048,417], 'C': [1137,286,1595,447],
    'D': [43,774,520,913], 'E': [614,782,1057,901], 'F': [1140,810,1595,913]}


def zha():
    ticks = [0,50,100,150,200,250]
    comparisons = [
        ('C_vs_A','C',RISK['A'][0]), ('D_vs_B','D',RISK['B'][0]),
        ('E_vs_B','E',RISK['B'][0]), ('F_vs_E_tFL','F',RISK['E'][1])]
    tests = {}
    for name, panel, total in comparisons:
        sums = list(map(sum, zip(*RISK[panel])))
        tests[name] = {'child_sum': sums, 'parent': total[:len(sums)],
                       'exceed': [[month,g,n] for month,g,n in zip(ticks,sums,total) if g>n]}
    assert tests['F_vs_E_tFL']['child_sum'][0] == tests['F_vs_E_tFL']['parent'][0] == 119
    assert tests['E_vs_B']['child_sum'][1] == tests['E_vs_B']['parent'][1] == 629
    assert sum(len(case['exceed']) for case in tests.values()) == 8
    return {'methods_screened_excluded_final': [2046,201,1845], 'enrolling_centers': 9,
            'transformed_body': 125, 'Fig1_panel_E_baseline_tFL':119,
            'Fig1_F_printed_logrank': .03, 'prose_Fig1_F_logrank': .040,
            'figure1_PDF_page': 3, 'figure1_native_size': [1595,913],
            'figure1_native_extracted_sha256': '336f8b2ad660011c34fb3c017278369b6d8997876d8679b5e644bbdf8a1b1df2',
            'figure1_ROI_xyxy': ROI, 'risk_read_by_panels': RISK, 'risk_ticks_months': ticks,
            'nested_risk_tests_assuming_same_person_risk_clock_censor': tests}


def lyu():
    # Lyu, Tables 1 and 3. Each grade entry is (positive, tested).
    arms = [110,49,24]
    data = [[17,83],[2,20],[10,39]]
    q = pear([[x,n-x] for x,n in data])
    assert (round(q['chi2'], 3), round(q['p'], 3)) == (1.991,.370)
    alt = [data[0],data[2],data[1]]
    k67 = [[32,62],[15,33],[5,10]]
    def effect(hr, low, high):
        return {'hr': hr, 'CI':[low,high], 'log_Wald_center': r8(sqrt(low*high))}
    chrom = effect(2.627,.895,7.714)
    adjacent = effect(1.032,.895,7.714)
    k67_effect = effect(1.500,.244,4.367)
    assert chrom['CI'] == adjacent['CI'] and abs(k67_effect['log_Wald_center']-adjacent['hr']) < .001
    return {'arm_participants': arms, 'grade3a_printed_positive_tested': data,
            'grade3a_tested_excess_if_patient_denominator': data[2][1]-arms[2],
            'grade3a_printed_three_arm_pearson': q,
            'grade3a_pair_swap_fits_sizes': [n<=m for (_,n),m in zip(alt,arms)],
            'Ki67_positive_tested_control': k67,
            'Ki67_OS_unadjusted_interval_check': k67_effect,
            'chromosome_OS_unadjusted_interval_control': chrom,
            'neighbor_OS_row_repeated_printed_interval': adjacent,
            'Ki67_no_multivariate_coefficient_as_stated': True}


def check_local_originals(pairs):
    sources = json.loads(Path(__file__).with_name('sources.json').read_text(encoding='utf-8'))
    expected = {x['role_for_optional_local_check']: x['sha256']
                for article in sources['publications'] for x in article.get('components', [])}
    known = set()
    for role, filename in pairs:
        if role not in expected:
            raise ValueError(f'unknown local role: {role}')
        if role in known:
            raise ValueError(f'duplicate local role: {role}')
        path = Path(filename)
        if not path.is_file():
            raise ValueError(f'{role}: provide a regular local file')
        h = sha256()
        with path.open('rb') as handle:
            for block in iter(lambda: handle.read(65536), b''):
                h.update(block)
        if h.hexdigest() != expected[role]:
            raise ValueError(f'{role}: local file fingerprint differs')
        known.add(role)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('--original', nargs=2, metavar=('ROLE','LOCAL_PATH'), action='append', default=[])
    args = p.parse_args()
    if args.original:
        try:
            check_local_originals(args.original)
        except (OSError, ValueError) as error:
            p.error(str(error))
    out = {'mixed_initial_histology': lin(), 'multicenter_figures': zha(), 'marrow_histology': lyu()}
    print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
