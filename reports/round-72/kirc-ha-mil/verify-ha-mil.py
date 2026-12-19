#!/usr/bin/env python3
"""Recompute the published HA-MIL audit from the journal and public archive counts."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from fractions import Fraction
from hashlib import sha256
from io import BytesIO, StringIO
import json
from math import sqrt
from pathlib import Path
import re
import subprocess
import tarfile
from urllib.parse import urlencode
from urllib.request import Request, urlopen

PROJECT = 'TCGA-KIRC'
JOURNAL = 'https://www.j-smu.com/CN/Y2026/V46/I5/1175'
JPDF = 'https://www.j-smu.com/CN/article/downloadArticleFile.do?attachType=PDF&id=19704'
JFIG = ('https://www.j-smu.com/fileup/1673-4254/FIGURE/2026-46-5/Images/'
        '1673-4254-2026-46-5-1175/5050787C-2233-44ea-985F-C576588EEF2A-F004.jpg')
BROAD = ('https://gdac.broadinstitute.org/runs/stddata__2016_01_28/data/KIRC/20160128/'
          'gdac.broadinstitute.org_KIRC.Clinical_Pick_Tier1.Level_4.2016012800.0.0.tar.gz')
GRADED = ('G1', 'G2', 'G3', 'G4')
GRADE_KEYS = (*GRADED, 'GX', 'NA')
STAGES = ('I', 'II', 'III', 'IV')


def gdc_url(endpoint, payload, fields):
    filt = {'op': 'and', 'content': [{'op': 'in', 'content': {'field': k, 'value': v}}
                                      for k, v in payload.items()]}
    return 'https://api.gdc.cancer.gov/' + endpoint + '?' + urlencode({
        'filters': json.dumps(filt, separators=(',', ':')), 'fields': fields, 'size': 5000})


URLS = {
    'ha.pdf': JPDF, 'ha-fig4.jpg': JFIG, 'kirc-firehose.tar.gz': BROAD,
    'gdc-cases.json': gdc_url('cases', {'project.project_id': [PROJECT]},
                             'submitter_id,project.project_id,diagnoses.tumor_grade,diagnoses.ajcc_pathologic_stage'),
    'gdc-slides.json': gdc_url('files', {'cases.project.project_id': [PROJECT], 'data_type': ['Slide Image']},
                               'file_name,cases.submitter_id,cases.project.project_id'),
}


def get_sources(cache):
    def get(it):
        name, url = it
        p = cache / name if cache else None
        if p and p.is_file():
            return name, p.read_bytes()
        req = Request(url, headers={'User-Agent': 'Mozilla/5.0 (X11; Linux x86_64) scientific replication',
                                    'Referer': JOURNAL} if url.startswith('https://www.j-smu.com/')
                      else {'User-Agent': 'Open statistical replication'})
        with urlopen(req, timeout=60) as r:
            blob = r.read(9_000_001)
        if len(blob) > 9_000_000 or not blob:
            raise ValueError(f'Unexpected input size for {name}')
        if p:
            p.write_bytes(blob)
        return name, blob
    if cache:
        cache.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=5) as pool:
        return dict(pool.map(get, URLS.items()))


def historic(blob):
    with tarfile.open(fileobj=BytesIO(blob), mode='r:gz') as tar:
        member = next(x for x in tar.getmembers() if x.name.endswith('/All_CDEs.txt'))
        with tar.extractfile(member) as f:
            reader = csv.reader(StringIO(f.read().decode('utf-8-sig')), delimiter='\t')
            want = {'bcr_patient_barcode', 'neoplasm_histologic_grade', 'pathologic_stage'}
            raw = {row[0]: row[1:] for row in reader if row[0] in want}
    owners = raw['bcr_patient_barcode']
    gg = raw['neoplasm_histologic_grade']
    st = raw['pathologic_stage']
    assert len(owners) == len(gg) == len(st) == len(set(owners))
    return {p.upper(): (v.upper(), s.upper().removeprefix('STAGE ')) for p, v, s in zip(owners, gg, st)}


def hits(raw):
    d = json.loads(raw)['data']
    assert len(d['hits']) == d['pagination']['total']
    return d['hits']


def cohort(case_blob, slide_blob, broad):
    now = {}
    for p in hits(case_blob):
        if p['project']['project_id'] != PROJECT:
            continue
        grades = {d['tumor_grade'] for d in p.get('diagnoses', []) if d.get('tumor_grade')}
        assert len(grades) <= 1 and grades <= set(GRADE_KEYS)
        now[p['submitter_id']] = next(iter(grades), 'NA')
    slide, dx = {}, {}
    for record in hits(slide_blob):
        cases = {p['submitter_id'] for p in record.get('cases', []) if p['project']['project_id'] == PROJECT}
        if not cases:
            continue
        assert len(cases) == 1
        p = next(iter(cases))
        assert p in now
        f = record['file_name'].upper()
        assert f not in slide
        slide[f] = p
        if re.search(r'-DX[0-9A-Z]+(?:\.|$)', f):
            dx[f] = p
    cohorts = {name: Counter(now[p] for p in people) for name, people in {
        'all_GDC_cases': now, 'all_GDC_Slide_Image_files': slide.values(),
        'all_GDC_Slide_Image_cases': set(slide.values()), 'DX_GDC_files': dx.values(),
        'DX_GDC_cases': set(dx.values())}.items()}
    by_grade = {}
    for name, c in cohorts.items():
        known = sum(c[g] for g in GRADED)
        by_grade[name] = {
            'total': known + c['GX'] + c['NA'], 'by_grade': {k: c[k] for k in GRADE_KEYS},
            'max_if_G1_plus_all_unresolved': c['G1'] + c['GX'] + c['NA'],
            'max_if_arbitrary_permutation_and_all_unresolved_assigned_to_largest_grade':
                max(c[g] for g in GRADED) + c['GX'] + c['NA'],
            'G1_gap_from_paper_259': 259 - c['G1'],
        }
    shared = set(now) & set(broad)
    return {
        'GDC_groups': by_grade,
        'historical_Broad_2016_n': len(broad),
        'historical_Broad_grade': dict(Counter(x[0] for x in broad.values())),
        'historical_Broad_AJCC_stage': dict(Counter(x[1] for x in broad.values())),
        'common_case_count': len(shared),
        'exact_grade_agreements_on_common_cases': sum(broad[p][0] == now[p] for p in shared),
        'historical_G1_and_GDC_G1_agreements': sum(broad[p][0] == 'G1' == now[p] for p in shared),
    }


def pub_text(pdf):
    raw = subprocess.run(['pdftotext', '-raw', '-', '-'], input=pdf,
                         capture_output=True, check=True).stdout.decode()
    compact = re.sub(r'\s+', '', raw)
    enroll = re.search(r'来自TCGA队列的(\d+)个WSI.*?分级：1级(\d+)例，2级(\d+)例，3级(\d+)例，4级(\d+)例；分期：1期(\d+)例，2期(\d+)例，3期(\d+)例，4期(\d+)例', compact)
    assert enroll
    n, *counts = map(int, enroll.groups())
    assert '测试集保留原始分布' in compact
    assert '配对t检验（5次重复实验）' in compact
    assert 'Grade-1样本的分类精度最高' in compact
    assert 'Grade-4样本被误分类为Grade-3' in compact
    assert '共获得184个增强后的WSI' in compact
    assert 'G4级补充49例、G2级补充35例、S2期补充50例、S4期补充50例' in compact
    t1 = raw.split('Tab.1 Comparative performance evaluation', 1)[1]
    acc = t1.split('Accuracy (%)', 1)[1].split('F1-score (%)', 1)[0]
    t1_acc = [(float(a), float(b)) for a, b in re.findall(r'(\d+\.\d+)±(\d+\.\d+)', acc)]
    assert len(t1_acc) == 8
    pp = re.search(r'准确率高于ABMIL（P=(0\.\d+)）与DSMIL（P=(0\.\d+)）。在分期任务中，HA-MIL也优于SVM（P=(0\.\d+)）与ABMIL（P=(0\.\d+)）', compact)
    assert pp
    raw_acc = re.search(r'特征增强前模型准确率约(\d+\.\d+)%', compact)
    ta = raw.split('Tab. 2 Ablation experiment of the feature enhancement', 1)[1]
    # Retain only the accuracy column, whose rows follow the strategy column.
    tas = re.findall(r'(\d+\.\d+)±(\d+\.\d+)', ta.split('Accuracy (%)', 1)[1].split('F1-score (%)', 1)[0])
    assert raw_acc and len(tas) == 6
    # Largest-remainder split for the published grading marginals, offered as a control.
    gg = counts[:4]
    test_n = round(sum(gg) / 5)
    fifth = [Fraction(test_n * g, sum(gg)) for g in gg]
    allocation = [int(x) for x in fifth]
    for i in sorted(range(len(gg)), key=lambda i: (-(fifth[i] - int(fifth[i])), i))[:test_n - sum(allocation)]:
        allocation[i] += 1
    return {
        'nominal_original_WSI': n, 'reported_grade_class_counts': gg, 'reported_stage_class_counts': counts[4:],
        'grade_class_sum': sum(gg), 'stage_class_sum': sum(counts[4:]),
        'baseline_features_accuracy_main_text_percent': float(raw_acc[1]),
        'baseline_features_accuracy_table_2_percent': float(tas[0][0]),
        'largest_remainder_20_percent_partition_from_printed_grade_labels': allocation,
        'comparison_means_sd': t1_acc, 'comparison_p_printed': list(map(float, pp.groups())),
    }


def tail_2_df4(t):
    u = t / sqrt(4.0 + t * t)
    return (1.0 - u)**2 * (1.0 + 0.5 * u)


def t_for_two_tail(target):
    a, b = 0.0, 100.0
    for _ in range(100):
        m = (a + b) / 2
        if tail_2_df4(m) > target:
            a = m
        else:
            b = m
    return (a + b) / 2


def p_range(a, b, p, n=5):
    m1, s1 = a
    m2, s2 = b
    d = m1 - m2
    sd_lo = max(0.0, abs(s1 - s2) - 0.01)
    sd_hi = s1 + s2 + 0.01
    t_lo, t_hi = max(0.0, d - 0.01) * sqrt(n) / sd_hi, (d + 0.01) * sqrt(n) / sd_lo
    # If the publication actually computes np.std (ddof=0), sample SD is larger.
    s = sqrt((n - 1) / n)
    rho = (s1 * s1 + s2 * s2 - (d * sqrt(n) / t_for_two_tail(p))**2) / (2.0 * s1 * s2)
    return {
        'printed_p': p, 'paired_n': n, 'mean_difference_percentage_points': d,
        'possible_t_after_rounding_sample_sd': [t_lo, t_hi],
        'two_sided_p_bounds_inclusive': [tail_2_df4(t_hi), tail_2_df4(t_lo)],
        'same_direction_one_sided_p_bounds_inclusive': [tail_2_df4(t_hi) / 2, tail_2_df4(t_lo) / 2],
        'two_sided_p_bounds_if_summary_uses_population_SD': [tail_2_df4(t_hi * s), tail_2_df4(t_lo * s)],
        'two_sided_nominal_p_implied_correlation': rho,
        'printed_p_rounding_intersects_two_sided':
            p - 0.0005 <= tail_2_df4(t_lo) and p + 0.0005 >= tail_2_df4(t_hi),
    }


# Fig. 4 publisher JPEG: bounding box [left, top, right, bottom], visible row-major digits.
MATS = {
    'A_grade': ((165, 44, 720, 600), [[40, 2, 9, 0], [0, 28, 0, 0], [3, 0, 48, 0], [0, 0, 0, 5]]),
    'A_stage': ((165, 751, 720, 1305), [[43, 2, 5, 1], [0, 11, 0, 0], [5, 0, 19, 0], [0, 0, 0, 15]]),
    'B_before': ((148, 1446, 706, 2005), [[35, 4, 13, 0], [7, 2, 5, 0], [12, 4, 14, 3], [1, 1, 0, 0]]),
    'B_after': ((148, 2157, 707, 2717), [[41, 3, 8, 0], [5, 22, 0, 0], [20, 1, 30, 1], [0, 0, 0, 4]]),
}


def summaries():
    out = {}
    for name, (bbox, m) in MATS.items():
        row = list(map(sum, m))
        col = list(map(sum, zip(*m)))
        diag = [m[i][i] for i in range(4)]
        micro = Fraction(sum(diag), sum(row))
        recall = [Fraction(d, r) for d, r in zip(diag, row)]
        precision = [Fraction(d, c) for d, c in zip(diag, col)]
        macro_f1 = sum(Fraction(2 * d, r + c) for d, r, c in zip(diag, row, col)) / 4
        out[name] = {'figure_grid_bounds_px': bbox, 'matrix': m, 'row_marginals': row,
                     'column_marginals': col, 'n': sum(row), 'diagonal': sum(diag),
                     'micro_accuracy': float(micro), 'precision_by_class': list(map(float, precision)),
                     'recall_by_class': list(map(float, recall)), 'macro_f1': float(macro_f1)}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cache', type=Path, help='Read/store the publisher originals and source records here')
    args = ap.parse_args()
    bb = get_sources(args.cache)
    broad = historic(bb['kirc-firehose.tar.gz'])
    observed = pub_text(bb['ha.pdf'])
    tab = observed['comparison_means_sd']
    p = observed['comparison_p_printed']
    tt = {label: p_range(tab[j], tab[k], p[i]) for i, (label, j, k) in
          enumerate((('grade_HA_vs_ABMIL', 3, 2), ('grade_HA_vs_DSMIL', 3, 1),
                     ('stage_HA_vs_SVM', 7, 4), ('stage_HA_vs_ABMIL', 7, 6)))}
    figs = summaries()
    diff = [b - a for a, b in zip(figs['B_before']['row_marginals'], figs['B_after']['row_marginals'])]
    max_grade_accuracy = (tab[3][0] + 0.005 + 2 * (tab[3][1] + 0.005)) / 100
    print(json.dumps({
        'source_urls': URLS,
        'source_sha256_stable_artifacts': {n: sha256(bb[n]).hexdigest()
                                           for n in ('ha.pdf', 'ha-fig4.jpg', 'kirc-firehose.tar.gz')},
        'paper': observed, 'public_cohort': cohort(bb['gdc-cases.json'], bb['gdc-slides.json'], broad),
        'paired_t': tt, 'figure_4': figs,
        'figure_B_after_minus_before_true_label_counts': diff,
        'largest_possible_grade_accuracy_of_one_of_same_five_rounds_population_sd_convention':
            max_grade_accuracy,
        'figure_4A_grade_accuracy_minus_that_upper_bound': figs['A_grade']['micro_accuracy'] - max_grade_accuracy,
    }, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
