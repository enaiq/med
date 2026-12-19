#!/usr/bin/env python3
"""Verify trial aggregate anchors against public downloadable originals."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

here = Path(__file__).resolve().parent
raw = Path(sys.argv[1])
manifest = json.loads((here / 'sources.json').read_text(encoding='utf-8'))
inputs = json.loads((here / 'inputs.json').read_text(encoding='utf-8'))
hashes = {}
for m in manifest['machine_verified_source_files']:
    filename = m['file']
    data = (raw / filename).read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    assert digest == m['sha256'], (filename, digest, m['sha256'])
    hashes[filename] = digest


def pdf(filename, page=None):
    selection = ['-f', str(page), '-l', str(page)] if page is not None else []
    return subprocess.check_output(
        ['pdftotext', '-raw', *selection, str(raw / filename), '-'], text=True
    )


def compact(x):
    return ''.join(x.split()).replace('‑', '-').replace('–', '-').replace('−', '-')


def check(haystack, needles):
    h = compact(haystack)
    for n in needles:
        assert compact(n) in h, n
    return len(needles)


checks = {}
checks['chinese_pdf_claim_and_bibliography'] = (
    check(pdf('pibb.pdf', 15),
          ['1524','55~85','NCT01739348、NCT01953601',
           '脑脊液中Aβ40和Aβ42含量降低81%','提高患者日常活动能力'])
    + check(pdf('pibb.pdf', 18),
            ['1527','[78] Egan M F','Further analyses of the safety of',
             'verubecestat in the phase 3 EPOCH trial'])
)
checks['domestic_reference_EPOCH_exact_joint_range'] = (
    check(pdf('safety.pdf', 2), ['63 to 81%', '78 weeks',
                                'ineffective at slowing the rate of cog-',
                                'nitive or functional decline', 'based on futility'])
)
checks['EPOCH_EU_part1_pre_assignment'] = check(
    (raw / 'epoch-eu.html').read_text(encoding='utf-8'),
    ['2011-003151-20', 'NCT01739348', '2211 participants were randomized in Part I',
     '2210 receiving treatment', '60 mg arm (Arm C) in the Main Cohort']
)
checks['protocol_title_date_and_multiplicity'] = (
    check(pdf('epoch-sap.pdf', 1), ['NCT01739348', '01-AUG-2016'])
    + check(pdf('epoch-sap.pdf', 63), ['97.51% CIs will be produced', 'initial 78-'])
    + check(pdf('apecs-sap.pdf', 1), ['NCT01953601', '11-DEC-2017'])
    + check(pdf('apecs-sap.pdf', 63), ['closed testing sequential approach',
                                  'tested sequentially at the α=0.02495 level'])
)
expect = {
 'epoch': {
  'doi': '10.1056/NEJMoa1706441',
  'prefix': '[Part I (Base Study)]',
  'sc': 'ADCS-ADL',
  'completion': [501,497,77,516],
  'contrast_p': ['0.4925','0.3221'],
  'fsa': [627,622,636],
  'pm_words': ['1958 patients underwent randomization', '7.9', '8.0', '7.7',
               '-8.4', '-8.2', '-8.9', '0.49', '0.32', 'futility'],
 },
 'apecs': {
  'doi': '10.1056/NEJMoa1812840',
  'prefix': 'Part 1 (Base Study).',
  'sc': 'ADCS-ADL-MCI',
  'completion': [234,231,239],
  'contrast_p': ['0.0960','0.0110'],
  'fsa': [469,462,472],
  'pm_words': ['1454 patients had been enrolled','234 patients, 231 patients, and 239 patients',
               '1.65', '2.02', '1.58', '24.5', '25.5', '19.3', '1.38', '1.07', '1.79'],
 },
}
for trial, e in expect.items():
    data = json.loads((raw / f'{trial}-reg.json').read_text(encoding='utf-8'))
    ref = inputs[trial]
    pro = data['protocolSection']
    assert pro['identificationModule']['nctId'] == ref['nct']
    assert [int(pro['eligibilityModule'][v].split()[0])
            for v in ('minimumAge','maximumAge')] == ref['age']
    assert pro['statusModule']['overallStatus'] == 'TERMINATED'
    part = data['resultsSection']['participantFlowModule']['periods'][0]
    arm_keys = (('partI_registry_arms_12_40_60_PBO', 'partI_registry_treated_12_40_60_PBO')
                if trial == 'epoch' else ('partI_registry_arms_12_40_PBO', 'partI_registry_treated_12_40_PBO'))
    status = {m['type']: [int(x['numSubjects']) for x in m['achievements']]
              for m in part['milestones']}
    assert status['STARTED'] == ref[arm_keys[0]], status
    assert status['Treated'] == ref[arm_keys[1]], status
    assert status['COMPLETED'] == e['completion'], status
    measures = data['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
    (m,) = [m for m in measures if m['title'].startswith(e['prefix'])
            and 'Activities of Daily Living' in m['title']]
    trans = ref['scale'][e['sc']]
    rawvalues = [float(m['value']) for m in m['classes'][0]['categories'][0]['measurements']]
    assert rawvalues == trans['arm_delta']
    group_ids = [m['groupId'] for m in m['classes'][0]['categories'][0]['measurements']]
    denom = [int(n['value']) for n in m['denoms'][0]['counts'] if n['groupId'] in group_ids]
    assert denom == e['fsa']
    assert [float(a['paramValue']) for a in m['analyses']] == trans['contrasts']
    assert [(float(a['ciLowerLimit']), float(a['ciUpperLimit'])) for a in m['analyses']] == [
        tuple(x) for x in trans['CI']]
    assert [a['pValue'] for a in m['analyses']] == e['contrast_p']
    assert [a['ciPctValue'] for a in m['analyses']] == ['97.51'] * 2
    result = {
        'last_update_date': pro['statusModule']['lastUpdatePostDateStruct']['date'],
        'nct': ref['nct'], 'eligibility_age': ref['age'],
        'started': status['STARTED'], 'treated': status['Treated'],
        'completed_part1': status['COMPLETED'],
        'ADL_arm_estimates': rawvalues, 'ADL_analysis_n': denom,
        'ADL_nominal_p': e['contrast_p'], 'nominal_interval_level_percent': 97.51,
    }
    if trial == 'apecs':
        (tau,) = [m for m in measures if 'Total Tau Concentration at Week 104' in m['title']]
        tau_n = [int(n['value']) for n in tau['denoms'][0]['counts']]
        tau_means = [float(v['value']) for v in tau['classes'][0]['categories'][0]['measurements']]
        assert (tau_n, tau_means, tau.get('analyses', [])) == ([5,6,6], [33.2,42.8,10.2], [])
        result['descriptive_week104_total_tau'] = {'n': tau_n, 'delta_percent': tau_means}
    pm = ET.parse(raw / f'{trial}-pm.xml')
    print_doi = [a.text for a in pm.findall('.//ArticleId') if a.attrib['IdType'] == 'doi']
    assert e['doi'] in print_doi
    (pm_result,) = [''.join(x.itertext()) for x in pm.findall('.//AbstractText')
                    if x.attrib.get('Label') == 'RESULTS']
    result['published_abstract_checks'] = check(pm_result, e['pm_words'])
    cr = json.loads((raw / f'{trial}-crossref.json').read_text(encoding='utf-8'))['message']
    assert cr['DOI'].lower() == e['doi'].lower()
    result['crossref_snapshot_has_update_link'] = bool(
        cr.get('update-to') or cr.get('updated-by') or cr.get('relation')
    )
    checks[f'{trial}_records'] = result

def cells(row):
    return [''.join(c.itertext()).strip() for c in row]


def numbers(s):
    return tuple(float(v) for v in re.findall(r'-?\d+(?:\.\d+)?', s.replace('−','-')))


ep = ET.parse(raw / 'epoch-pmc-efetch.xml')
epbody = ' '.join(''.join(node.itertext()) for node in ep.findall('.//body//p'))
checks['EPOCH_NIH_eligibility_and_biomarker_anchors'] = check(
    epbody, ['between 55 and 85 years of age', '71.1 to 80.6% in Aβ−40',
             '62.7 to 76.4% in Aβ−42', 'first 200 patients',
             'dementia that was probably due to Alzheimer’s disease'])
ep3 = ep.find(".//table-wrap[@id='T3']")
rows = []
for row in ep3.findall('.//tbody/tr'):
    cc = cells(row)
    if len(cc) != 6 or not cc[1]:
        continue
    events, denom = [], []
    for idx, value in enumerate(cc[1:4]):
        pair = tuple(int(x) for x in value.split()[0].split('/'))
        events.append(pair[0])
        denom.append(pair[1] if len(pair) == 2 else [652,652,653][idx])
    diffs = [numbers(x)[0] for x in cc[4:6]]
    cis = [numbers(x)[1:] for x in cc[4:6]]
    rows.append((cc[0], tuple(events), tuple(denom), tuple(diffs), tuple(cis)))
assert len(rows) == 19
assert Counter((a,b,c) for _,a,b,c,_ in rows) == Counter(
    (tuple(r['with_event']),tuple(r['N']),tuple(r['printed_risk_difference_pp']))
    for r in inputs['epoch']['table3'].values()
)
for ref in inputs['epoch']['table3'].values():
    if 'CI_pp' not in ref:
        continue
    (jr,) = [row for row in rows if row[1] == tuple(ref['with_event']) and row[2] == tuple(ref['N'])]
    assert jr[-1] == tuple(tuple(c) for c in ref['CI_pp'])
(edema,) = [row for row in rows if 'incident vasogenic edema' in row[0]]
checks['EPOCH_NIH_Table3'] = {'matched_rows': len(rows), 'counts': list(edema[1]),
                             'denominators': list(edema[2]),
                             'published_point_diff_pp': list(edema[3]),
                             'published_confidence_intervals_pp': edema[4]}

ap = ET.parse(raw / 'apecs-pmc-efetch.xml')
apbody = ' '.join(''.join(node.itertext()) for node in ap.findall('.//body//p'))
checks['APECS_NIH_eligibility'] = check(apbody, ['between 50 and 85 years of age',
                                               'did not meet criteria for dementia'])
ap2 = ap.find(".//table-wrap[@id='T2']")
(adl,) = [cells(r) for r in ap2.findall('.//tr') if cells(r) and
          'ADCS-ADL' in cells(r)[0]]
assert [numbers(c)[0] for c in adl[1:4]] == inputs['apecs']['scale']['ADCS-ADL-MCI']['arm_delta']
assert adl[5] == adl[7] == ''
assert [numbers(adl[k])[0] for k in (4,6)] == inputs['apecs']['scale']['ADCS-ADL-MCI']['contrasts']
check(''.join(ap2.find('.//table-wrap-foot').itertext()),
      ['For ADCS-ADLmci and MMSE, a higher negative mean change-from-baseline'])
checks['APECS_NIH_Table2_ADL_blank_nominal_p_columns'] = True

print(json.dumps({'sha256_verified': hashes, 'machine_checks': checks,
                  'manual_web_locator_count': len(manifest['manual_web_anchors'])},
                 indent=2, ensure_ascii=False))
