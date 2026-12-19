#!/usr/bin/env python3
"""Read-only reproduction of the lung adenocarcinoma validation provenance audit."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import time
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent


def source(spec):
    uri, size, digest = spec
    for attempt in range(3):
        try:
            with urllib.request.urlopen(uri, timeout=55) as r:
                b = r.read()
            break
        except OSError as error:
            if attempt == 2:
                raise RuntimeError(uri) from error
            time.sleep(1+attempt)
    assert len(b) == size and hashlib.sha256(b).hexdigest() == digest, uri
    return b


def read_matrix(z, probes=()):
    head, matrix = gzip.decompress(z).decode().split('!series_matrix_table_begin\n', 1)
    tag = {}
    for row in csv.reader(io.StringIO(head), delimiter='\t'):
        if len(row) > 1 and row[0].startswith('!Sample_'):
            tag.setdefault(row[0], []).append(row[1:])
    gsm = tag['!Sample_geo_accession'][0]
    annotated = {}
    for j, name in enumerate(gsm):
        a = {}
        for row in tag['!Sample_characteristics_ch1']:
            k, colon, v = row[j].partition(':')
            if colon:
                a[k.strip().lower()] = v.strip()
        if a.get('histology') == 'AD':
            id_ = a['annotation']
            assert id_ not in annotated
            a.update(column=j, gsm=name, title=tag['!Sample_title'][0][j])
            annotated[id_] = a
    measures = {}
    it = csv.reader(io.StringIO(matrix), delimiter='\t')
    assert next(it)[1:] == gsm
    if probes:
        for row in it:
            if row and row[0] in probes:
                assert len(row) == len(gsm) + 1
                measures[row[0]] = [float(x) for x in row[1:]]
    return annotated, measures, gsm


def clinical(b):
    s = io.StringIO(b.decode('utf-8'))
    table = {row['Annotation']: {k.strip().lower(): (v or '').strip() for k, v in row.items() if k}
             for row in csv.DictReader(s, delimiter='\t') if row['Annotation']}
    return {k: v for k, v in table.items() if v.get('histology') == 'AD'}


def auc(p, n):
    assert p and n
    wins = sum(1.0 if x > y else .5 if x == y else 0.0 for x in p for y in n)
    return {'brain_n': len(p), 'other_n': len(n), 'rank_wins': wins,
            'pairs': len(p) * len(n), 'auc': wins / (len(p) * len(n))}


def group(row):
    recurrence = row['evidence of relapse']
    if recurrence == 'N':
        return 'nonM'
    if recurrence == 'Y':
        return 'BM' if 'brain' in row['site of relapse'].lower() else 'otherM'
    assert recurrence == 'Unknown'
    return 'unknown'


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--sources', type=Path, default=HERE/'sources.json')
    ap.add_argument('--crosswalk', action='store_true', help='print only public GEO identifier crosswalk')
    ap.add_argument('--verify-publications', action='store_true')
    args = ap.parse_args()
    manifest = json.loads(args.sources.read_text(encoding='utf-8'))
    specs = manifest['geo_items']
    keys = ('gse11969_matrix','gse13213_matrix','gse11969_clinical','gse13213_clinical','gpl6480_annotation')
    with ThreadPoolExecutor(5) as ex:
        ba, bb, ca, cb, pl = ex.map(source, (specs[q] for q in keys))
    rows = gzip.decompress(pl).decode().splitlines()
    header = next(i for i, line in enumerate(rows) if line.startswith('ID\tGene title\tGene symbol\tGene ID\t'))
    anno = csv.DictReader(rows[header:], delimiter='\t')
    probes = sorted(row['ID'] for row in anno if row['Gene symbol']=='PSMD12' and row['Gene ID']=='5718')
    assert probes == ['A_23_P77876', 'A_32_P12639']
    a, _, ga = read_matrix(ba)
    b, p, gb = read_matrix(bb, probes)
    ta, tb = clinical(ca), clinical(cb)
    shared = set(a) & set(b)
    assert len(a) == 90 and len(b) == 117 and len(shared) == 87 and not set(ga) & set(gb)
    assert set(a) == set(ta) and set(b) == set(tb)
    assert shared == {k for k,r in b.items() if r['cohort'] == 'dataset I'}
    compare = [
        ('annotation','annotation'), ('age','age'), ('sex','sex'),
        ('histology','histology'), ('smoking (bi)','smoking (bi)'),
        ('ptnm','tnm (pathological)'), ('pstage','stage (pathological )'),
        ('status','status'), ('survival (days)','survival (days)'),
        ('evidence of relapse','evidence of relapse'),('site of relapse','site of relapse'),
        ('egfr status','egfr status'),('k-ras status','k-ras status'),('p53 status','p53 status')]
    compatible=[]
    for k in sorted(shared):
        li, ri = a[k], b[k]
        assert (li['title'] == ri['title']) and all(
            li[l] == ri[r] == ta[k][l] == tb[k][r] for l,r in compare
        )
        compatible.append((k, li['gsm'], ri['gsm']))
    if args.crosswalk:
        print('public_specimen_code,gse11969_gsm,gse13213_gsm')
        for k, la, rb in compatible:
            print(f'{k},{la},{rb}')
        return

    training = Counter(group(t) for t in a.values())
    test = Counter(group(t) for t in b.values())
    old = Counter(group(b[k]) for k in shared)
    new = Counter(group(b[k]) for k in set(b) - shared)
    assert (training['BM'], test['BM'], old['BM'], new['BM']) == (7,9,7,2)
    score = {k: sum(p[q][t['column']] for q in probes) / len(probes) for k,t in b.items()}
    scorevec = {q: {k:p[q][t['column']] for k,t in b.items()} for q in probes}
    cases = {k for k in b if group(b[k])=='BM'}
    controls = {k for k in b if group(b[k]) in ('nonM','otherM')}

    def subset_auc(ids, sc):
        return auc([sc[k] for k in sorted(cases & ids)], [sc[k] for k in sorted(controls & ids)])
    A = subset_auc(set(b), score)
    B = subset_auc(shared, score)
    C = subset_auc(set(b)-shared, score)
    ecase = [score[k] for k in sorted(cases - shared)]
    econtrol = [score[k] for k in sorted(controls - shared)]
    tmp = ecase + econtrol
    null = []
    for pp in itertools.combinations(range(len(tmp)), len(ecase)):
        pos = set(pp)
        null.append(auc([x for i,x in enumerate(tmp) if i in pos],
                        [x for i,x in enumerate(tmp) if i not in pos])['auc'])
    hits = sum(abs(x-.5)>=abs(C['auc']-.5)-1e-12 for x in null)
    early = {'IA','IB','IIA','IIB'}
    ja={k for k,r in a.items() if r['pstage'] in early}
    jb={k for k,r in b.items() if r['stage (pathological )'] in early}
    pair_count=len(ja&jb)
    assert (len(ja), len(jb), pair_count) == (65,92,62)
    summary = {
        'matched_subjects': len(shared), 'compared_fields_matching_all_subjects': len(compare),
        'identical_gsm_accessions': len(set(ga) & set(gb)), 'target_probe_ids': probes,
        'training_group_counts': dict(training), 'validation_group_counts': dict(test),
        'shared_validation_group_counts': dict(old), 'other_validation_group_counts': dict(new),
        'published_figure_benchmark_shown_to_three_places': .737,
        'public_data_validation_auc': A, 'repeat_subjects_only': B, 'new_subjects_only': C,
        'public_data_validation_AUC_pairwise_comparisons_with_at_least_one_reused_subject': A['pairs']-C['pairs'],
        'unmatched_exact_permutation': {'extreme':hits, 'partitions':len(null), 'p_two_sided':hits/len(null)},
        'unmatched_single_probe_sensitivity': {q:subset_auc(set(b)-shared,scorevec[q]) for q in probes},
        'jtd_source_early_stage': {'gse11969':len(ja),'gse13213':len(jb),'overlap':pair_count,
           'expected_crossing_pairs_if_all_retained_and_uniform_record_split':pair_count*2*1084*354/(1438*1437)}
    }
    if args.verify_publications:
        filekeys=('psmdfig','psmdxml','psmdpdf','hiffig','hifxml','hifpdf')
        with ThreadPoolExecutor(3) as ex:
            hashes = list(ex.map(source, (manifest['publication_bytes'][k] for k in filekeys)))
        summary['verified_publication_sha256'] = {k:hashlib.sha256(x).hexdigest() for k,x in zip(filekeys, hashes)}
    print(json.dumps(summary, sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
