#!/usr/bin/env python3
"""Audit FOCUS published slide splits against the GDC owner and CAMELYON17 group convention."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from hashlib import sha256
from io import BytesIO, StringIO
from itertools import combinations
import json
from pathlib import Path
import re
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from zipfile import ZipFile

PIN = '66c4015d5ba09657f4c8183bc06947faecd5b01f'
ARC = 'https://codeload.github.com/dddavid4real/FOCUS/zip/' + PIN
ROLES = ('train', 'val', 'test')
PAIRS = tuple(combinations(ROLES, 2))
SHOTS = (4, 8, 16)
PROJECTS = ('TCGA-LUAD', 'TCGA-LUSC')
CAM = re.compile(r'^(patient_\d+)_node_\d+$')
TCGA = re.compile(r'^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})-')
GDC_QUERY = 'https://api.gdc.cancer.gov/files?' + urlencode({
    'filters': json.dumps({'op': 'and', 'content': [
        {'op': 'in', 'content': {'field': 'cases.project.project_id', 'value': list(PROJECTS)}},
        {'op': 'in', 'content': {'field': 'data_type', 'value': ['Slide Image']}},
    ]}, separators=(',', ':')),
    'fields': 'file_name,cases.submitter_id,cases.project.project_id',
    'size': 5000, 'sort': 'file_name:asc',
})


def fetch(url, limit):
    with urlopen(Request(url, headers={'User-Agent': 'Public scientific reproducibility'}), timeout=60) as r:
        b = r.read(limit + 1)
    if not (0 < len(b) <= limit):
        raise ValueError('source size outside expected bounds')
    return b


def normalize(filename):
    return filename.upper().removesuffix('.SVS')


def gdc(blob):
    doc = json.loads(blob)['data']
    assert len(doc['hits']) == doc['pagination']['total']
    rel = defaultdict(set)
    for file in doc['hits']:
        for case in file['cases']:
            rel[normalize(file['file_name'])].add((case['submitter_id'], case['project']['project_id']))
    return rel


def columns(blob):
    tab = list(csv.DictReader(StringIO(blob.decode('utf-8-sig'))))
    values = {role: [r[role].strip() for r in tab if (r[role] or '').strip()] for role in ROLES}
    assert all(len(a) == len(set(a)) for a in values.values())
    return {r: set(a) for r, a in values.items()}


def select_lung(values, registry):
    owner = {}
    for raw in values:
        name = normalize(raw)
        match = TCGA.match(name)
        assert match is not None, 'invalid TCGA filename'
        links = registry.get(name, set())
        assert len(links) == 1, 'missing or ambiguous matching GDC filename'
        case, project = next(iter(links))
        assert match[1] == case and project in PROJECTS, 'barcode and public case/project do not agree'
        owner[raw] = (case, project)
    return owner


def summarize(folds, owners, lung):
    out = []
    all_tt = set()
    all_test = set()
    all_validation = set()
    clean_bound_micro, clean_bound_macro = Fraction(0), Fraction(0)
    for i, fold in enumerate(folds):
        g = {r: {owners[x][0] for x in fold[r] if x in owners} for r in ROLES}
        shared = g['train'] & g['test']
        tt = {x for x in fold['test'] if x in owners and owners[x][0] in shared}
        union = {x for x in fold['test'] if x in owners and owners[x][0] in g['train'] | g['val']}
        all_tt |= shared
        all_test |= fold['test']
        all_validation |= fold['val']
        size = len(fold['test'])
        clean_bound_micro += Fraction(len(tt), size * len(folds))
        row = {
            'fold': i, 'slide_count_by_role': {r: len(fold[r]) for r in ROLES},
            'source_owner_resolved_slide_count': {r: len(fold[r] & owners.keys()) for r in ROLES},
            'group_count_by_role': {r: len(g[r]) for r in ROLES},
            'within_fold_same_slide': {r + '/' + s: len(fold[r] & fold[s]) for r, s in PAIRS},
            'within_fold_same_group': {r + '/' + s: len(g[r] & g[s]) for r, s in PAIRS},
            'test_slides_from_training_groups': len(tt),
            'test_slides_from_training_or_validation_groups': len(union),
            'test_slides_after_group_purge_train_only': size - len(tt),
        }
        if lung:
            denom = Counter(owners[x][1] for x in fold['test'])
            affected = Counter(owners[x][1] for x in tt)
            row['test_class_denominators'] = dict(denom)
            row['train_linked_test_slides_by_class'] = {label: affected[label] for label in PROJECTS}
            assert all(denom[label] > affected[label] for label in PROJECTS)
            clean_bound_macro += sum(Fraction(affected[label], 2 * len(folds) * denom[label]) for label in PROJECTS)
        out.append(row)
    return {
        'folds': out, 'unique_train_and_test_groups_same_fold': len(all_tt),
        'train_and_test_group_fold_pairs': sum(r['within_fold_same_group']['train/test'] for r in out),
        'folds_with_train_and_test_group_overlap': sum(r['within_fold_same_group']['train/test'] > 0 for r in out),
        'test_slide_appearances': sum(r['slide_count_by_role']['test'] for r in out),
        'test_slide_appearances_linked_to_train': sum(r['test_slides_from_training_groups'] for r in out),
        'test_slide_appearances_linked_to_train_or_val':
            sum(r['test_slides_from_training_or_validation_groups'] for r in out),
        'unique_test_slides': len(all_test), 'unique_validation_slides': len(all_validation),
        'upper_bound_average_fixed_prediction_micro_accuracy_change_train_only': float(clean_bound_micro),
        'upper_bound_average_fixed_prediction_balanced_accuracy_change_train_only':
            float(clean_bound_macro) if lung else None,
    }


def main():
    cli = ArgumentParser()
    cli.add_argument('--cache', type=Path, help='Local directory containing or caching the official inputs')
    args = cli.parse_args()
    cache = args.cache
    if cache:
        cache.mkdir(parents=True, exist_ok=True)
    gdcp = cache / 'focus-gdc-slide-index.json' if cache else None
    if gdcp and gdcp.exists():
        gb = gdcp.read_bytes()
    else:
        gb = fetch(GDC_QUERY, 8_000_000)
        if gdcp:
            gdcp.write_bytes(gb)
    registry = gdc(gb)
    hashes, analysis = {}, {}
    arc = None
    for dd, ds_src in (('lung', 'LUAD_LUSC'), ('cam', 'camelyon')):
        foldsets = {}
        for n in SHOTS:
            foldsets[n] = []
            for i in range(10):
                filename = f'focus-{dd}-{n}-{i}.csv'
                p = cache / filename if cache else None
                src = f'splits/{ds_src}_{n}shots_10folds/splits_{i}.csv'
                if p and p.is_file():
                    blob = p.read_bytes()
                else:
                    if arc is None:
                        arc = ZipFile(BytesIO(fetch(ARC, 8_000_000)))
                    blob = arc.read(f'FOCUS-{PIN}/{src}')
                    if p:
                        p.write_bytes(blob)
                hashes[src] = sha256(blob).hexdigest()
                foldsets[n].append(columns(blob))
        universe = set.union(*(s for ff in foldsets.values() for fold in ff for s in fold.values()))
        owners = select_lung(universe, registry) if dd == 'lung' else {
            x: (m[1], None) for x in universe if (m := CAM.fullmatch(x))
        }
        analysis[dd] = {
            'unique_slides_in_all_folds': len(universe),
            'unique_slides_with_source_group': len(owners),
            'test_and_validation_held_fixed_across_all_three_shots_in_matched_folds':
                all(foldsets[4][f][role] == foldsets[n][f][role]
                    for f in range(10) for n in (8, 16) for role in ('test', 'val')),
            'settings': {s: summarize(foldsets[s], owners, dd == 'lung') for s in SHOTS},
        }
    print(json.dumps({
        'GDC_query': GDC_QUERY, 'GDC_source_registry_records': len(registry),
        'source_archive': ARC, 'published_split_sha256': hashes, 'datasets': analysis,
    }, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
