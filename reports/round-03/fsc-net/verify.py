#!/usr/bin/env python3
"""Compare the figure's unnormalised cells to the authors' abstract and official class counts.

Runs offline by default. Use --check-label-files to verify the official release counts by
reading two small public label files. Use --figure path.webp to verify the archived image.
"""
import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
import hashlib
import io
import json
from pathlib import Path
import urllib.request
import zipfile

def pct(a, b):
    return 100 * Decimal(a) / Decimal(b)

def display(x):
    return format(x.quantize(Decimal('0.000001'), rounding=ROUND_HALF_UP), 'f')

def check_bytes(raw, meta):
    assert len(raw) == meta['bytes'], 'unexpected byte count'
    assert hashlib.sha256(raw).hexdigest() == meta['sha256'], 'source bytes changed'

def check_release(meta):
    with urllib.request.urlopen(meta['url'], timeout=45) as r:
        raw = r.read()
    check_bytes(raw, meta)
    if 'archive_member' in meta:
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            raw = z.read(meta['archive_member'])
        assert hashlib.sha256(raw).hexdigest() == meta['member_sha256']
    counts = [0] * len(meta['label_columns'])
    for row in csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))):
        ys = [Decimal(row[key]) for key in meta['label_columns']]
        assert all(y in (0, 1) for y in ys) and sum(ys) == 1
        counts[ys.index(1)] += 1
    assert counts == meta['class_counts_in_figure_order'], counts

def evaluate(data):
    out = {}
    for item in data['datasets']:
        matrix = item['matrix']
        k = len(item['labels'])
        assert len(matrix) == k and all(len(row) == k for row in matrix)
        assert all(type(v) is int and v >= 0 for row in matrix for v in row)
        row_totals = list(map(sum, matrix))
        diag = [row[i] for i, row in enumerate(matrix)]
        n, correct = sum(row_totals), sum(diag)
        observed_pct = pct(correct, n)
        official_n = item['official_cohort']['class_counts_in_figure_order']
        target = [x//5 for x in official_n]
        deficits = [t-r for t,r in zip(target, row_totals)]
        append = sum(deficits)
        assert min(deficits) >= 0
        # Conditional upper bound: retain all printed cells, add cases to hit each floor.
        # Each added image can contribute at most one correct prediction.
        joined_n, joined_correct = n+append, correct+append
        paper = Decimal(item['abstract_accuracy_percent'])
        out[item['name']] = {
            'true_class_totals': row_totals, 'predicted_class_totals': list(map(sum, zip(*matrix))),
            'diagonal': diag, 'n': n, 'correct': correct,
            'accuracy_percent': display(observed_pct),
            'balanced_accuracy_percent': display(sum(pct(v,r) for v,r in zip(diag,row_totals)) / k),
            'abstract_accuracy_percent': str(paper),
            'difference_abstract_minus_matrix_points': display(paper-observed_pct),
            'official_class_counts': official_n,
            'floor_one_fifth_by_class': target,
            'difference_floor_minus_observed': deficits,
            'if_only_append_to_these_floors_and_all_added_are_correct':
                {'maximum_correct': joined_correct, 'total': joined_n, 'maximum_accuracy_percent': display(pct(joined_correct,joined_n))}
        }
    return out

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--figure', type=Path)
    ap.add_argument('--check-label-files', action='store_true')
    args = ap.parse_args()
    src = json.loads(Path(__file__).with_name('source-data.json').read_text(encoding='utf-8'))
    if args.figure:
        check_bytes(args.figure.read_bytes(), src['figure6'])
    if args.check_label_files:
        for item in src['datasets']:
            check_release(item['official_cohort'])
    print(json.dumps(evaluate(src), ensure_ascii=False, indent=2))
