#!/usr/bin/env python3
"""Recompute documented arithmetic and validate optional primary-source bytes."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


def d(value):
    return Decimal(value)


def rounded(value, places):
    return value.quantize(d(places), rounding=ROUND_HALF_UP)


def percent(num, den):
    return d(num) * 100 / d(den)


def two_places(frac):
    return rounded(d(frac.numerator) / d(frac.denominator), '0.01')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source-dir', type=Path, help='directory of source files using evidence.json names')
    args = parser.parse_args()
    evidence = json.loads(Path(__file__).with_name('evidence.json').read_text())
    if args.source_dir:
        for source in evidence['sources']:
            if 'file' not in source:
                continue
            path = args.source_dir / source['file']
            assert sha256(path.read_bytes()).hexdigest() == source['sha256'], path
            print('SHA256 OK', path.name)
        registry = json.loads((args.source_dir / 'ct-NCT01696084.json').read_text())['protocolSection']
        assert registry['identificationModule']['nctId'] == evidence['study']['registry']
        assert registry['statusModule']['studyFirstPostDateStruct']['date'] == evidence['study']['first_posted']
        assert registry['designModule']['enrollmentInfo']['count'] == sum(evidence['study']['randomized'].values())
        assert registry['outcomesModule']['primaryOutcomes'][0]['measure'] == 'Overall Survival'
        assert 'randomization' in registry['outcomesModule']['primaryOutcomes'][0]['description']

    f = evidence['figure_1_C_D']
    old, new = f['original'], f['corrected']
    cn = evidence['chinese_ref21']
    assert cn['relapse'] == [old['C_relapse'][arm][2] for arm in ('CPX-351', '7+3')]
    assert cn['relapse_HR_CI'] == old['C_relapse']['HR'] != new['C_relapse']['HR']
    assert old['C_relapse']['CPX-351'][:3] == [16,53,'0.30']
    assert new['C_relapse']['CPX-351'][:3] == [15,52,'0.29']
    assert cn['NRM'] == [new['D_NRM'][arm][2] for arm in ('CPX-351', '7+3')]
    assert cn['NRM_HR_CI'] == new['D_NRM']['HR']
    print('Relapse version: CPX-351 16/53 and .30 -> 15/52 and .29; HR', old['C_relapse']['HR'], '->', new['C_relapse']['HR'])

    relapse, nrm = [new[p]['7+3'] for p in ('C_relapse','D_NRM')]
    sum_prob = d(relapse[2]) + d(nrm[2])
    lower = sum_prob - 2*d('0.005')
    assert sum_prob == d('1.10') and lower == d('1.09')
    print('7+3 joint reported incidences:', sum_prob, '; rounding lower bound:', lower)
    assert relapse[1] == nrm[1]
    upper_at_risk = relapse[1] - relapse[0] - nrm[0]
    risk = dict(zip(f['corrected_risk_times_months'],f['corrected_risk_both_panels']['7+3']))
    for panel, coords in f['corrected_blue_plateau_image_x_px'].items():
        mo_start = 70*(coords['left']-coords['x0'])/(coords['x70']-coords['x0'])
        mo_end = 70*(coords['right']-coords['x0'])/(coords['x70']-coords['x0'])
        assert mo_start < 29 and mo_end > 51
        print(panel, 'blue horizontal platform by x-scale approx. %.1f–%.1f months' % (mo_start,mo_end))
    assert upper_at_risk == 7 and all(risk[t] == 8 for t in (30,35,40,45,50))
    print('7+3 same first-event risk table, 30–50 months:', [risk[t] for t in (30,35,40,45,50)],
          '; max at risk after 32 distinct first events:', upper_at_risk)

    outcomes = evidence['origins_and_OS']
    for a, old_strata, new_strata in zip(outcomes['corrected_panel_A_OS_events_n'],
             outcomes['original_panel_B_age_OS_displayed_events_n'], outcomes['corrected_panel_B_age_OS_events_n']):
        assert [sum(s[j] for s in new_strata) for j in (0,1)] == a
        assert [y-x for (x,y) in old_strata] == [x for (x,y) in new_strata]
    print('Corrected Fig 1B age strata each reconcile to Fig 1A deaths and denominators.')
    for cause, rows in evidence['cause_counts_p4990'].items():
        for arm, (num, den, published) in zip(('CPX-351','7+3'),rows):
            p = percent(num, den)
            nearest = rounded(p,'1')
            assert (nearest != published) == (cause == 'sepsis' and arm == 'CPX-351')
            print(cause,arm,f'{num}/{den}: {p:.4f}% -> {nearest}%; printed {published}%')
    three_gap = d(outcomes['HCT_landmark_three_year_KM_OS'][0]) - d(outcomes['HCT_landmark_three_year_KM_OS'][1])
    five_gap = d(outcomes['randomized_five_year_KM_OS'][0]) - d(outcomes['randomized_five_year_KM_OS'][1])
    assert (three_gap, five_gap) == (d('.33'), d('.10'))
    print('Distinct origin/risk sets: HCT landmark 3-year gap:', three_gap, '; randomized 5-year gap:', five_gap)

    # Grouped no-tie-across-causes construction. AJ uses the same survivors
    # for both competing first events. The cause-specific KM sets relapse to censor.
    toy = evidence['toy_first_events']
    n = toy['initial_risk']
    s_all, s_nrm = Fraction(1), Fraction(1)
    cif = {'relapse': Fraction(0), 'NRM': Fraction(0)}
    for outcome, k in toy['steps']:
        cif[outcome] += s_all * Fraction(k, n)
        if outcome == 'NRM':
            s_nrm *= Fraction(n-k,n)
        s_all *= Fraction(n-k,n)
        n -= k
    assert cif['relapse'] == cif['NRM'] == Fraction(16,39)
    assert 1-s_nrm == Fraction(11,16)
    assert cif['relapse']+cif['NRM']+s_all == 1
    assert (two_places(cif['relapse']),two_places(1-s_nrm)) == (d('.41'),d('.69'))
    print('Synthetic: proper joint AJ =', cif, '; 1−KM for NRM with relapse censored =', float(1-s_nrm))


if __name__ == '__main__':
    main()
