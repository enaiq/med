#!/usr/bin/env python3
"""Recalculate Gierada Table 2 and test complete-pair compatibility.

Default mode uses the transcribed published counts, with no third-party packages.
--source-dir validates original artifact hashes and exact citation/claim anchors.
The 21 rows in gierada-table2.csv are all threshold/phase combinations of Table 2.
"""
import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
import hashlib
import json
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
P = argparse.ArgumentParser()
P.add_argument('--source-dir', type=Path)
args = P.parse_args()

def pct(a, b):
    return Decimal(a) * 100 / Decimal(b)

def rnd(x, n):
    return str(x.quantize(Decimal(1).scaleb(-n), rounding=ROUND_HALF_UP))

seen = {}
display_differences = []
for row in csv.DictReader((HERE / 'gierada-table2.csv').open()):
    mm, phase = int(row['positive_mm']), row['phase']
    nd, dd = int(row['delayed_n']), int(row['delayed_denominator'])
    nf, df = int(row['false_positive_avoided_n']), int(row['false_positive_denominator'])
    cells = ((nd, dd), (nf, df))
    for (a, b), k in zip(cells, ('delayed_printed_pct','false_positive_printed_pct')):
        v = rnd(pct(a, b), 2)
        if Decimal(v) != Decimal(row[k]):
            display_differences.append([mm, phase, k, row[k], v])
    seen[mm, phase] = cells

phases = ('T0', 'T1-T2', 'T0-T2')
assert display_differences == [[10, 'T1-T2', 'delayed_printed_pct', '22.10', '22.09']]
assert set(seen) == {(m, g) for m in range(4, 11) for g in phases}
for i in range(4, 11):
    for j in range(2):
        assert tuple(a + b for a, b in zip(seen[i, 'T0'][j], seen[i, 'T1-T2'][j])) == seen[i, 'T0-T2'][j]

def formatted(t, digits):
    return [rnd(pct(a, b), digits) for a, b in t]

target = ['1.5', '36.8']
pairs = []
cell_matches = [[], []]
for (mm, phase), cells in seen.items():
    rates = formatted(cells, 1)
    if rates == target:
        pairs.append([mm, phase])
    for j in range(2):
        if rates[j] == target[j]:
            cell_matches[j].append([mm, phase, *cells[j]])
assert pairs == []
assert cell_matches == [[[5, 'T0', 4, 263]], [[6, 'T0-T2', 6461, 17543]]]
assert formatted(seen[5, 'T0'], 1) == ['1.5', '14.2']
assert formatted(seen[6, 'T0'], 1) == ['2.7', '35.5']
assert formatted(seen[6, 'T0-T2'], 1) == ['3.0', '36.8']

out = {
    'scope': {'table_rows_threshold_times_phase': len(seen), 'count_cells_checked': 2 * len(seen), 'cells_reproducing_printed_percent': 2 * len(seen)-len(display_differences)},
    'source_table_display_residuals': display_differences,
    'guideline_6_mm_claim_1_decimal': target,
    'full_pair_matching_rows': pairs,
    'individual_matching_cells': {'delayed': cell_matches[0], 'false_positive_avoided': cell_matches[1]},
    'correct_6_mm_same_phase_rows': {phase: {
        'n_and_denominator_delayed_then_false_positive': seen[6, phase],
        'pct': formatted(seen[6, phase], 2),
        'absolute_delayed_pct_point_gap_vs_reported_1_5': rnd(pct(*seen[6, phase][0]) - Decimal('1.5'), 4)
    } for phase in phases},
    'baseline_5_to_6_mm_increments': {
        'additional_delayed': seen[6, 'T0'][0][0] - seen[5, 'T0'][0][0],
        'additional_false_positive_avoided': seen[6, 'T0'][1][0] - seen[5, 'T0'][1][0]
    },
    'baseline_2025_chinese_comparison_rounded_pct': {str(mm):formatted(seen[mm, 'T0'], 1) for mm in (5, 6)},
    'NLST_crude_lung_death_per_100k_person_years': {
        'ldct': rnd(pct(356, 144103)*1000, 4),
        'radiograph': rnd(pct(443, 143368)*1000, 4),
        'crude_relative_reduction_pct': rnd(100*(1-(Decimal(356)/144103)/(Decimal(443)/143368)), 4),
        'published_primary_relative_reduction_pct': '20.0'
    },
    'matched_original_effects': {
        'NELSON_men_10y_ratio_CI_P': ['0.76','0.61','0.94','0.01'],
        'NELSON_women_10y_ratio_CI': ['0.67','0.38','1.14'],
        'China_nonrandomized_cohort_HR_CI_P': ['0.69','0.53','0.92','0.010'],
        'MILD_lung_cancer_adjusted_10y_HR_CI_P':['0.61','0.39','0.95','0.02'],
        'MILD_all_cause_adjusted_10y_HR_CI_P':['0.80','0.62','1.03','0.07'],
        'MILD_lung_cancer_crude_mortality_rate_per_100k_P':['173','247','0.12'],
        'UKLS_trial_own_rr_CI_P':['0.65','0.41','1.02','0.062']
    },
    'NHC_and_guideline_applicability': {
        'compared_attribution':'2025 section 2 references source 21 under a start age of 40/45',
        '2024_NHC_high_risk_minimum_age':50,
        '2024_NHC_routine_age_bounds':[50,74],
        '2025_guideline_principle_age_bounds':[50,80],
        '2025_guideline_clinical_age_also_requires_one_risk_factor':True
    }
}

if args.source_dir:
    src = json.loads((HERE / 'sources.json').read_text())['sources']
    for name, info in src.items():
        data = (args.source_dir / name).read_bytes()
        assert len(data) == info['size'] and hashlib.sha256(data).hexdigest() == info['sha256'], name
    def node(pmc):
        return ET.parse(args.source_dir / (pmc+'.1.xml'))
    def anchors(pmc, *texts):
        r = node(pmc)
        body = r.find('body')
        s = ' '.join(''.join(body.itertext()).split())
        for text in texts:
            assert text in s, (pmc, text)
        return r
    def ref(x, id, doi):
        a = [y for y in x.findall('.//ref') if y.findtext('label') == str(id)]
        assert len(a)==1
        assert doi.lower() in ''.join(a[0].itertext()).lower(), (id, doi)
    guide25=anchors('PMC12972581','1.5%的肺癌诊断延迟','36.8%的假阳性','起始年龄为40或45岁','年龄介于50-80岁','20%-31%')
    guide23=anchors('PMC9987116','均未达显著差异','31%的肺癌死亡率','女性肺癌死亡率')
    for ix,doi in [(5,'10.1056/NEJMoa1102873'),(6,'10.1056/NEJMoa1911793'),(21,'10.3760/cma.j.cn112152-20240828-00373'),(26,'10.1093/jnci/dju284')]:
        ref(guide25,ix,doi)
    ref(guide23,7,'10.1093/annonc/mdz169')
    ref(guide23,17,'10.1016/S2213-2600(21)00560-9')
    anchors('PMC6637372','0.61','0.39–0.95','P = 0.02','173/100','247/100','P = 0.12')
    anchors('PMC6857602','Figure 1 caption','10.1093/annonc/mdz117')
    anchors('PMC4356534','144,103','143,368','356 and 443 deaths','20.0%')
    anchors('PMC8589726','0.65','0.062')
    nhc=(args.source_dir / 'nhc.county.html').read_text()
    assert '年龄≥50岁，且符合以下任意一项者' in nhc and '50～74岁之间' in nhc
    for filename,expect in [('nelson.epmc.json',('0.76','0.61 to 0.94','0.67','0.38 to 1.14')),
                            ('china.epmc.json',('0·69','0·53-0·92','79 581','143 721'))]:
        txt = json.loads((args.source_dir / filename).read_text())['resultList']['result'][0]['abstractText']
        assert all(e in txt for e in expect), filename

print(json.dumps(out, ensure_ascii=False, indent=2))
