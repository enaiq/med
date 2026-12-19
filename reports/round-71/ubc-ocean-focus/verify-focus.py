#!/usr/bin/env python3
"""Published UBC-OCEAN splits and metric path. Output counts only, never row keys."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from itertools import combinations
import json
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen

R = 'https://raw.githubusercontent.com/'
FOCUS = R + 'dddavid4real/FOCUS/66c4015d5ba09657f4c8183bc06947faecd5b01f/'
MSTAR = R + 'Innse/mSTAR/6cb5016a9a5e3bb2c6a9ac3cc6813d35b6c8b0b9/'
SMMILE = R + 'ZeyuGaoAi/SMMILe/4c4c79e364e77c16207f211775ef04dda40ff20a/'
GPFM = R + 'birkhoffkiki/GPFM/4f8be2b1f163f99ba35931f35abe60dc836f17da/'
PDF = ('https://openaccess.thecvf.com/content/CVPR2025/papers/'
       'Guo_FOCUS_Knowledge-enhanced_Adaptive_Visual_Compression_for_Few-shot_Whole_Slide_Image_CVPR_2025_paper.pdf')
ROLES = ('train', 'val', 'test')
SHOTS = (4, 8, 16)
FOLDS = tuple(range(10))
CLASSES = ('CC', 'EC', 'HGSC', 'LGSC', 'MC')
SOURCES = {
    'focus-paper.pdf': PDF,
    'focus-README.md': FOCUS + 'README.md',
    'focus-UBC-OCEAN.sh': FOCUS + 'UBC-OCEAN.sh',
    'focus-main.py': FOCUS + 'main.py',
    'focus-utils-core_utils.py': FOCUS + 'utils/core_utils.py',
    'focus-utils-utils.py': FOCUS + 'utils/utils.py',
    'focus-datasets-dataset_generic.py': FOCUS + 'datasets/dataset_generic.py',
    'split-source-0': MSTAR + 'downstream_task/diagnosis_preidction/dataset_csv/UBC-OCEAN.csv',
    'split-source-1': SMMILE + 'single/dataset_csv/ovarian_subtyping_npy.csv',
    'gpfm-label.csv': GPFM + 'dataset_csv/UBC-OCEAN.csv',
    'gpfm-split.csv': GPFM + 'splits712/UBC-OCEAN_100/splits_0.csv',
    **{f'focus-{k}-{i}.csv': FOCUS + f'splits/UBC-OCEAN_{k}shots_10folds/splits_{i}.csv'
       for k in SHOTS for i in FOLDS},
}


def sources(cache):
    def obtain(kv):
        name, url = kv
        p = cache / name if cache else None
        if p and p.is_file():
            return name, p.read_bytes()
        with urlopen(Request(url, headers={'User-Agent': 'Open statistical replication'}), timeout=45) as stream:
            raw = stream.read(5_000_001)
        if len(raw) > 5_000_000:
            raise ValueError('Source exceeds allowed size')
        if p:
            p.write_bytes(raw)
        return name, raw
    if cache:
        cache.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=8) as pool:
        return dict(pool.map(obtain, SOURCES.items()))


def rows(blob):
    return list(csv.DictReader(StringIO(blob.decode('utf-8-sig'))))


def labels(blob, slide, case):
    rr = rows(blob)
    index = {r[slide]: r['label'] for r in rr}
    return index, {'rows': len(rr), 'unique_images': len(index),
                   'same_case_and_slide_key_rows': sum(r[slide] == r[case] for r in rr),
                   'label_counts': dict(Counter(index.values()))}


def split(blob):
    rr = rows(blob)
    out = {}
    for role in ROLES:
        ids = [r[role].strip() for r in rr if (r[role] or '').strip()]
        assert len(ids) == len(set(ids)), 'repeated ID within a column'
        out[role] = set(ids)
    return out


def distribution(ids, label):
    c = Counter(label.get(i, 'unmatched') for i in ids)
    return {k: c[k] for k in (*CLASSES, 'unmatched')}


def test_repeat(folds, parent):
    key_counts = Counter(i for f in folds for i in f['test'])
    pairs = [len(a['test'] & b['test']) for a, b in combinations(folds, 2)]
    assert set(key_counts) <= parent
    return {'test_appearances': sum(key_counts.values()),
            'unique_test_images': len(key_counts),
            'parent_images_without_a_test_appearance': len(parent) - len(key_counts),
            'test_appearance_multiplicity': dict(Counter(key_counts.values())),
            'pair_count': len(pairs), 'overlapping_pairs': sum(n > 0 for n in pairs),
            'pairwise_overlap_range': [min(pairs), max(pairs)],
            'at_least_twice': sum(n >= 2 for n in key_counts.values())}


def source_line(source, fragment):
    matches = [i for i, row in enumerate(source.decode().splitlines(), 1) if fragment in row]
    assert len(matches) == 1, fragment
    return matches[0]


def pdf_page(pdf, page):
    return subprocess.run(['pdftotext', '-f', str(page), '-l', str(page), '-layout', '-', '-'],
                          input=pdf, check=True, capture_output=True).stdout.decode()


def publication(pdf, denominators):
    p6 = pdf_page(pdf, 6)
    p7 = pdf_page(pdf, 7)
    assert 'Balanced ACC' in p6 and 'Balanced ACC' in p7
    assert 'train/validation/test sets with a ratio of 6:2:2' in p6
    assert 'ten-fold cross-validation' in p7
    assert 'unique sampling of train/validation/test data' in p7
    in_table1 = p6.split('4. Experiments and Results')[0]
    line_regex = re.compile(r'^\s*(.*?)\s+(0\.\d{3}±0\.\d{3}(?:\s+0\.\d{3}±0\.\d{3}){8})\s*$', re.M)
    tbl = line_regex.findall(in_table1)
    assert len(tbl) == 30
    ovarian = tbl[-10:]
    audit_rows = {}
    method_vals = {}
    for name, entry in ovarian:
        values = [x.split('±') for x in entry.split()]
        method_vals[name] = {k: values[3 * i] for i, k in enumerate(SHOTS)}
        audit_rows[name] = {}
        for k in SHOTS:
            n = denominators[k] * len(FOLDS)
            p = Q(method_vals[name][k][0])
            audit_rows[name][k] = [t for t in range(n + 1)
                                   if p - Q(1, 2000) <= Q(t, n) < p + Q(1, 2000)]
    focus = method_vals['FOCUS (Ours)']
    p8, p16 = (Q(focus[k][0]) for k in (8, 16))
    return {'printed_ratio': '6:2:2', 'printed_split_term': 'ten-fold cross-validation',
            'table_1_balanced_acc_means_and_sd': method_vals,
            'table_1_rounding_compatible_with_micro_correct_counts_out_of':
                {k: denominators[k] * len(FOLDS) for k in SHOTS},
            'table_1_rounding_compatible_micro_correct_counts': audit_rows,
            'table_1_compatible_count': sum(bool(v) for r in audit_rows.values() for v in r.values()),
            'table_1_focus_difference_16_minus_8': float(p16 - p8),
            'page_index_1_based': {'table_1_and_ratio': 6, 'table_2_and_cross_validation': 7}}


def main():
    ap = ArgumentParser()
    ap.add_argument('--cache', type=Path, help='Directory for cached original files; absent = fetch to memory')
    args = ap.parse_args()
    bb = sources(args.cache)
    mstar, mstar_counts = labels(bb['split-source-0'], 'slide', 'case')
    smmile, smmile_counts = labels(bb['split-source-1'], 'slide_id', 'case_id')
    gpfm, gpfm_counts = labels(bb['gpfm-label.csv'], 'slide_id', 'case_id')
    assert mstar == gpfm and len(mstar) == 527
    assert len(smmile) == 513
    common = set(mstar) & set(smmile)
    assert all(mstar[i] == smmile[i] for i in common)
    gpfm_split = split(bb['gpfm-split.csv'])
    mstar_split = {r: {z['slide'] for z in rows(bb['split-source-0']) if z['fold'] == r} for r in ROLES}
    for d in (gpfm_split, mstar_split):
        assert set.union(*d.values()) == set(mstar)
        assert sum(map(len, d.values())) == len(mstar)
    ss = {k: [split(bb[f'focus-{k}-{i}.csv']) for i in FOLDS] for k in SHOTS}

    status, per_size, cross_size = {}, {}, []
    for k, ff in ss.items():
        status[k] = test_repeat(ff, set(mstar))
        status[k]['unique_images_in_any_role'] = len(set.union(*(ids for f in ff for ids in f.values())))
        status[k]['label_counts'] = {r: sorted({tuple(distribution(f[r], mstar).values()) for f in ff})
                                     for r in ROLES}
        by_fold = []
        for i, f in enumerate(ff):
            mu = {r: len(f[r]) for r in ROLES}
            assert distribution(f['train'], mstar) == {**dict.fromkeys(CLASSES, k), 'unmatched': 0}
            by_fold.append({
                'fold': i, 'counts': mu,
                'within_fold_overlap': {f'{r}/{s}': len(f[r] & f[s]) for r, s in combinations(ROLES, 2)},
                'test_labels_mSTAR': distribution(f['test'], mstar),
                'test_labels_GPFM': distribution(f['test'], gpfm),
                'test_outside_SMMILe_513': len(f['test'] - set(smmile)),
            })
        status[k]['by_fold'] = by_fold
        assert len({e['counts']['test'] for e in by_fold}) == 1
        per_size[k] = by_fold[0]['counts']['test']
    for i in FOLDS:
        a, b, c = (ss[k][i] for k in SHOTS)
        assert a['val'] == b['val'] and a['test'] == b['test']
        assert all(a[r] <= c[r] for r in ('val', 'test'))
        extra = {r: c[r] - a[r] for r in ('val', 'test')}
        row = {'fold': i, 'train_overlap_4_vs_8': len(a['train'] & b['train'])}
        row['cross_shot_evaluation'] = {r: {
            'common_4_8_16': len(a[r] & b[r] & c[r]),
            'added_16': len(extra[r]), 'added_16_labels': distribution(extra[r], mstar),
            'added_16_previously_8shot_train': len(extra[r] & b['train']),
        } for r in ('val', 'test')}
        cross_size.append(row)

    # The same five recall terms except CC, for the same predictions on shared slides.
    p0, p1 = Q(30, 100), Q(294, 390)
    other = Q(207, 220) + Q(108, 120) + Q(34, 40) + Q(35, 40)
    bound = Q(per_size[16] - per_size[8], 39 * len(CLASSES))
    code_checks = (
        ('focus-README.md', 'we\'ve provided the splits of three datasets'),
        ('focus-UBC-OCEAN.sh', '--split_dir $task'),
        ('focus-main.py', 'dataset.return_splits(from_id=False'),
        ('focus-datasets-dataset_generic.py', "self.slide_data['slide_id'].isin(split.tolist())"),
        ('focus-utils-utils.py', 'Y_hat.float().eq(Y.float()).float().mean().item()'),
        ('focus-utils-core_utils.py', 'test_error /= len(loader)'),
        ('focus-utils-core_utils.py', 'return results_dict, test_auc, val_auc, 1-test_error'),
        ('focus-main.py', 'test_acc, val_acc, _, test_f1 = train'),
        ('focus-main.py', "'test_acc': [np.mean(all_test_acc), np.std(all_test_acc)]"),
        ('focus-main.py', 'result_df.to_csv'),
    )
    report = {
        'sources': {name: {'url': SOURCES[name], 'sha256': sha256(raw).hexdigest()}
                    for name, raw in bb.items()},
        'control_cohorts': {
            'mSTAR': mstar_counts, 'GPFM': gpfm_counts, 'SMMILe': smmile_counts,
            'mSTAR_and_GPFM_exact_same_image_labels': len(mstar),
            'mSTAR_and_SMMILe_shared_images': len(common),
            'mSTAR_and_SMMILe_shared_label_disagreements': sum(mstar[i] != smmile[i] for i in common),
            'mSTAR_only_labels': distribution(set(mstar) - common, mstar),
            'SMMILe_only_labels': distribution(set(smmile) - common, smmile),
            'mSTAR_role_sizes': {r: len(mstar_split[r]) for r in ROLES},
            'GPFM_role_sizes': {r: len(gpfm_split[r]) for r in ROLES},
            'mSTAR_role_by_GPFM_role': {r: {q: len(mstar_split[r] & gpfm_split[q]) for q in ROLES}
                                        for r in ROLES},
        },
        'focus_split': status, 'paired_shot_comparison': cross_size,
        'code_lines': [{'source': name, 'line': source_line(bb[name], fragment)}
                       for name, fragment in code_checks],
        'pdf_comparison': publication(bb['focus-paper.pdf'], per_size),
        'fixed_prediction_sensitivity': {
            'max_absolute_balanced_acc_change': float(bound),
            'exact_balanced_acc_bound': str(bound),
            'max_absolute_micro_acc_change': float(Q(per_size[16] - per_size[8], per_size[16])),
            'synthetic_matched_mean_example': {
                'out_of': [100, 120, 220, 40, 40], 'correct': [30, 108, 207, 34, 35],
                'extra_CC_correct_and_n': [264, 290],
                'balanced_acc_unchanged_52': float((p0 + other) / 5),
                'balanced_acc_augmented_81': float((p1 + other) / 5),
            },
        },
    }
    print(json.dumps(report, indent=2, sort_keys=True, ensure_ascii=False))


if __name__ == '__main__':
    main()
