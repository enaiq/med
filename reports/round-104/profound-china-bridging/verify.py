#!/usr/bin/env python3
"""Validate reported estimates, cohort arithmetic, and optional primary-source snapshots."""
from argparse import ArgumentParser
from decimal import Decimal as D, ROUND_HALF_UP
from hashlib import sha256
import json
from pathlib import Path
import re


def read_json(path):
    return json.loads(path.read_text())


def pct(num, denominator):
    return (D(num) * 100 / denominator).quantize(D('0.01'), rounding=ROUND_HALF_UP)


def nsum(a, b):
    return [x + y for x, y in zip(a, b)]


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def hci(x):
    return [x[k] for k in ('paramValue', 'ciLowerLimit', 'ciUpperLimit')]


def pvalue(op):
    return op['analyses'][0]['pValue']


def outcome(j, predicate):
    rows = j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
    matches = [x for x in rows if predicate(x['title'])]
    assert len(matches) == 1, [x['title'] for x in matches]
    return matches[0]


def measurements(row):
    return [m['value'] for m in row['classes'][0]['categories'][0]['measurements']]


def assay_n(row):
    denoms = row['denoms'][0]['counts']
    return [int(g['value']) for g in denoms]


def sponsor_results(src):
    m = re.search(r'<script id="__NEXT_DATA__" type="application/json">(.*?)</script>',
                  src, flags=re.DOTALL)
    assert m, 'public embedded outcome results'
    return json.loads(m.group(1))['props']['pageProps']['study']['value']['protocol_form']


def sponsor_med(row):
    vals = row['MeasureCategories'][0]['ReportedValues']
    return [int(x['ReportingGroup']['SubjectsAnalyzed']) for x in vals], [
        x['ReportedEntries'][0]['ParameterValue'] for x in vals]


def verify_sources(e, root):
    for source in e['sources']:
        path = root / source['name']
        assert sha256(path.read_bytes()).hexdigest() == source['sha256'], path.name
        print('SHA256 OK', path.name)

    g, c, p = (read_json(root / f'ct-{name}.json')
               for name in ('profound', 'profound-cn', 'propel'))
    trial = e['global']
    assert g['protocolSection']['identificationModule']['nctId'] == trial['nct']
    assert c['protocolSection']['designModule']['phases'] == ['PHASE4']
    assert c['protocolSection']['statusModule']['resultsFirstPostDateStruct']['date'] == e['bridge']['ct_results_first_posted']
    a = outcome(g, lambda t: 'Survival' in t and 'BICR' in t and t.endswith('Cohort A Only'))
    ab = outcome(g, lambda t: 'Survival' in t and t.endswith('Cohort A+B'))
    os_a = outcome(g, lambda t: t.startswith('Overall Survival'))
    for y, meta, sizes, kind in ((a, 'rPFS_A', 'n_A', 'PRIMARY'), (ab, 'rPFS_AplusB', 'n_AplusB', 'SECONDARY')):
        assert (measurements(y), hci(y['analyses'][0]), assay_n(y), y['type']) == (
            trial[meta]['median'], trial[meta]['hr_ci'], trial[sizes], kind)
    assert hci(os_a['analyses'][0]) == trial['OS_A']['hr_ci'] and pvalue(os_a) == trial['OS_A']['p']
    assert g['protocolSection']['statusModule']['primaryCompletionDateStruct']['date'] == trial['primary_dco']

    ctrial = e['bridge']
    a = outcome(c, lambda t: t.startswith('Radiological Progression-free Survival'))
    os_c = outcome(c, lambda t: t == 'Overall Survival')
    for y, meta in ((a, 'rPFS'), (os_c, 'first_OS')):
        assert measurements(y) == ctrial[meta]['median']
        assert hci(y['analyses'][0]) == ctrial[meta]['hr_ci']
        assert pvalue(y) == ctrial[meta]['nominal_p']
        assert assay_n(y) == ctrial['n']

    az = sponsor_results((root / 'az-profound-cn.html').read_text())
    assert az['modified_date'].startswith('11/09/2026')
    outcomes = az['result']['OutcomeMeasures']
    first = next(x for x in outcomes if x['Title'].startswith('Radiological progression-free survival'))
    final = next(x for x in outcomes if x['Title'] == 'Overall survival')
    assert '30Jul2025' in final['MeasureDescription']
    for y, meta in ((first, 'rPFS'), (final, 'final_OS')):
        n, values = sponsor_med(y)
        assert (n, values) == (ctrial['n'], ctrial[meta]['median'])
        row = y['OutcomeMeasureAnalyses'][0]
        assert [row[k] for k in ('ParameterValue', 'CiLowerLimit', 'CiUpperLimit', 'PValue')] == (
            ctrial[meta]['hr_ci'] + [ctrial[meta]['nominal_p']])
    assert 'nominal' in final['OutcomeMeasureAnalyses'][0]['PValueComment']
    causes = az['result']['ParticipantFlow']['Periods'][0]['DropWithdrawReasons']
    deaths = next(r for r in causes if r['ReasonType']=='Death')
    assert [int(x['SubjectsAffected']) for x in deaths['DropWithdrawReasonDetails']] == ctrial['final_OS']['deaths']

    year6k = (root / 'az-sec-6k.htm').read_text()
    assert all(s in year6k for s in ('Post Marketing Commitment not fulfilled', 'conditional approval lapse', 'remove PROfound indication'))
    ptarget = e['propel']
    px = outcome(p, lambda t: 'Investigator Assessment' in t and 'Progression Free Survival' in t)
    py = outcome(p, lambda t: 'Overall Survival' in t)
    for (y, meta, cutoff) in ((px,'rPFS','30Jul2021'),(py,'OS','12Oct2022')):
        assert hci(y['analyses'][0]) == ptarget[meta]['hr_ci']
        assert pvalue(y) == ptarget[meta]['p']
        assert [int(x) for x in measurements(y)] == ptarget[meta]['events']
        assert assay_n(y) == ptarget['global_FAS'] and cutoff in y['timeFrame']
    print('Verified registry endpoints, event counts and sponsor final OS as separate outcomes/cutoffs.')


def main():
    parser = ArgumentParser()
    parser.add_argument('--source-dir', type=Path)
    args = parser.parse_args()
    e = read_json(Path(__file__).with_name('evidence.json'))
    if args.source_dir:
        verify_sources(e, args.source_dir)
    t, gene, c, p = (e[k] for k in ('global','genes','bridge','propel'))
    actual_genes = set(gene['A'] + gene['B'])
    listed_genes = set(gene['guide_p947_profound'])
    assert len(actual_genes) == 15 and len(listed_genes) == 14
    assert listed_genes == set(gene['guide_p947_propel'])
    assert actual_genes - listed_genes == {'PPP2R2A'} and listed_genes <= actual_genes
    assert set(gene['prespecified_zero_actual']) <= listed_genes
    assert nsum(t['n_A'],t['n_B']) == t['n_AplusB']
    assert sum(t['n_AplusB']) == 387 and sum(t['safety_n']) == 386
    ev_B = sub(t['rPFS_AplusB_events'],t['rPFS_A_events'])
    print('Global randomized A, B, A+B and safety:', t['n_A'], t['n_B'], t['n_AplusB'], t['safety_n'])
    print('Derived B cohort rPFS event counts:', ev_B, '; this does not recompute a survival model.')
    assert ev_B == [74,31]
    pp = gene['PPP2R2A_only']
    assert sum(pp['n']) == 10
    n, ev = sub(t['n_AplusB'],pp['n']), sub(t['rPFS_AplusB_events'],pp['rPFS_events'])
    assert (n,ev)==([250,127],[175,97])
    print('Only removing ten PPP2R2A-only participants: n', n, 'observed events', ev, 'conditional arithmetic only.')
    shown = [D(v).quantize(D('0.1'), rounding=ROUND_HALF_UP) for v in t['rPFS_AplusB']['median']]
    assert shown == [D('5.8'),D('3.5')]
    print('Global reported rPFS A+B rounded:', shown, 'HR', t['rPFS_AplusB']['hr_ci'])

    flow = e['global_screen_flow']; num = flow['qualifying_alteration']
    vals = [pct(num,flow[key]) for key in ('reported_biomarker','with_tissue','consented_screening')]
    assert vals == [D('27.87'),D('19.22'),D('17.58')]
    print('Global biomarker positive as percentages of with result, with tissue, screened:', vals)

    design_marker = (D(1)+D(c['assumed_hr']))/2
    dpoint = D(c['rPFS']['hr_ci'][0])-design_marker
    assert design_marker == D(c['directional_design_marker_hr_strictly_less_than']) == D('.675')
    assert dpoint == D('.515') and D(c['rPFS']['hr_ci'][1]) < design_marker < 1 < D(c['rPFS']['hr_ci'][2])
    assert c['nominal_only'] and c['n'] == [29,14]
    assert pct(sum(c['rPFS_events']),sum(c['n'])) == D('46.51')
    assert pct(sum(c['final_OS']['deaths']),sum(c['n'])) == D('60.47')
    windows = [D(x)-D(y) for x,y in zip(c['rPFS']['median'], t['brca_posthoc']['rPFS_median'])]
    assert windows == [D('-.459'),D('5.878')]
    print('Bridge directional design marker:', design_marker, '; rPFS estimate above marker by', dpoint,
          '; Chinese minus global BRCA rPFS medians (separate trials):', windows)
    print('Bridge initial and final OS:', c['first_OS']['hr_ci'], c['final_OS']['hr_ci'])

    delta = D(p['OS']['p'])-D(p['OS']['prespecified_final_alpha_two_sided'])
    assert delta == D('.0167')
    assert p['FDA_exploratory_BRCA_both_tests_negative_n'] + p['FDA_exploratory_BRCA_undetermined_n'] + p['FDA_exploratory_confirmed_BRCA_n'] == sum(p['global_FAS'])
    assert e['publication_dates']['sec_public_reporting'] < e['publication_dates']['guide_received'][:7]
    print('PROpel final overall OS P minus prespecified threshold:', delta)


if __name__ == '__main__':
    main()
