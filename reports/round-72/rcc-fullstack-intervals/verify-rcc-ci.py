#!/usr/bin/env python3
"""RCC full-stack confidence interval provenance and rounded confusion-matrix constraints."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
import json
from math import ceil, floor
from pathlib import Path
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

BASE = 'art%3A10.1186%2Fs12916-026-05110-5/MediaObjects/'
SOURCES = {
    'bmc-rcc-supp.docx': 'https://static-content.springer.com/esm/' + BASE + '12916_2026_5110_MOESM1_ESM.docx',
    # Production asset uses internal Fig3; publisher article identifies it as the official Fig. 2.
    'bmc-rcc-fig3.png': 'https://media.springernature.com/lw1200/springer-static/image/' + BASE + '12916_2026_5110_Fig3_HTML.png',
}
NAMES = ('Normal', 'Tumor', 'Pseudocapsule', 'Necrosis', 'Sarcomatoid differentiation')
SCORES = ('Sensitivity', 'Specificity', 'F1')
MATS = {
    # Visible Fig. 2, panels E (internal) and F (external), in hundredths.
    'Internal': [[93, 2, 3, 0, 1], [2, 89, 2, 2, 6], [4, 4, 90, 1, 1],
                 [0, 6, 1, 91, 2], [0, 16, 1, 1, 82]],
    'External': [[94, 3, 3, 0, 0], [0, 95, 1, 1, 3], [3, 5, 92, 1, 0],
                 [0, 3, 1, 94, 2], [0, 47, 0, 2, 51]],
}


def load(cache, key):
    p = cache / key if cache else None
    if p and p.is_file():
        return p.read_bytes()
    with urlopen(Request(SOURCES[key], headers={'User-Agent': 'Mozilla/5.0 open statistical replication'}),
                 timeout=60) as reply:
        a = reply.read(10_000_001)
    assert len(a) <= 10_000_000
    if p:
        p.write_bytes(a)
    return a


def tables(docx):
    ns = {'w': 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    with ZipFile(BytesIO(docx)) as z:
        root = ET.fromstring(z.read('word/document.xml'))
    return [[[''.join(x.text or '' for x in cell.findall('.//w:t', ns)).strip()
               for cell in tr.findall('w:tc', ns)] for tr in table.findall('w:tr', ns)]
            for table in root.findall('.//w:body/w:tbl', ns)]


def metric(cell):
    patt = r'(\d+\.\d+)\s*\((\d+\.\d+)\s*[-–−]\s*(\d+\.\d+)\)'
    found = re.fullmatch(patt, cell)
    assert found, cell
    return tuple(map(F, found.groups()))


def data(table3, table4, table6):
    out = {}
    aliases = {'Tumor area1': 'Tumor', 'Normal tissue': 'Normal'}
    for i, cohort in enumerate(('Internal', 'External'), 2):
        count = {aliases.get(x[0], x[0]): int(x[i].split('/')[0])
                 for x in table3[1:] if x[0] in (*NAMES, *aliases)}
        beginning = re.search(r'(\d+)patches', table3[0][i])
        assert len(count) == len(NAMES) and sum(count.values()) == int(beginning[1])
        out[cohort] = (count, {})
    cohort = ''
    for row in table4[1:]:
        if len(row) != 5:
            continue
        if row[0]:
            cohort = row[0][:8]
        out[cohort][1][row[1]] = {k: metric(v) for k, v in zip(SCORES, row[2:5])}
    inverted = [(row[1], score, [float(x) for x in metric(value)])
                for row in table6[1:] if len(row) == 5
                for score, value in zip(SCORES, row[2:5]) if metric(value)[1] > metric(value)[2]]
    return out, inverted


def limits(row, n):
    low = [max(0, ceil(F((2*x - 1)*n, 200))) for x in row]
    high = [min(n, floor(F((2*x + 1)*n, 200))) for x in row]
    assert sum(low) <= n <= sum(high)
    lo = [max(v, n - (sum(high) - h)) for v, h in zip(low, high)]
    hi = [min(v, n - (sum(low) - l)) for v, l in zip(high, low)]
    return lo, hi


def summarize(raw, n):
    lower_upper = [limits(row, x) for row, x in zip(raw, n)]
    out = {}
    for k, name in enumerate(NAMES):
        x, y = [lower_upper[k][i][k] for i in (0, 1)]
        fl, fh = [sum(row[i][k] for j, row in enumerate(lower_upper) if j != k) for i in (0, 1)]
        tot_neg = sum(n) - n[k]
        out[name] = {'Sensitivity': (F(x, n[k]), F(y, n[k])),
                     'Specificity': (F(tot_neg - fh, tot_neg), F(tot_neg - fl, tot_neg)),
                     'F1': (F(2*x, n[k] + x + fh), F(2*y, n[k] + y + fl))}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cache', type=Path)
    a = ap.parse_args()
    if a.cache:
        a.cache.mkdir(parents=True, exist_ok=True)
    bb = {k: load(a.cache, k) for k in SOURCES}
    assert bb['bmc-rcc-fig3.png'].startswith(b'\x89PNG')
    ts = tables(bb['bmc-rcc-supp.docx'])
    vals, rev = data(ts[2], ts[3], ts[5])
    results, outliers = {}, {}
    for cohort, (sup, tab) in vals.items():
        ns = [sup[x] for x in NAMES]
        mat = MATS[cohort]
        prediction_bounds = summarize(mat, ns)
        results[cohort] = {'counts': sup, 'normalized_matrix_percent': mat, 'metrics': {}}
        outliers[cohort] = []
        for name in NAMES:
            results[cohort]['metrics'][name] = {}
            for k, (point, l, h) in tab[name].items():
                blo, bhi = prediction_bounds[name][k]
                dup = [f'{n}/{s}' for n in NAMES for s in SCORES if (n, s) != (name, k)
                       and tab[n][s][1:] == (l, h)]
                r = {'point_and_limits': list(map(float, (point, l, h))),
                     'confusion_point_bounds_inclusive': list(map(float, (blo, bhi))),
                     'point_rounding_compatible': point + F(1, 2000) >= blo and point - F(1, 2000) <= bhi,
                     'printed_interval_intersects_confusion_point_bounds':
                         h + F(1, 2000) >= blo and l - F(1, 2000) <= bhi,
                     'same_printed_endpoints_elsewhere_same_cohort': dup}
                if not l - F(1, 2000) <= point <= h + F(1, 2000):
                    outliers[cohort].append([name, k])
                results[cohort]['metrics'][name][k] = r
    print(json.dumps({
        'originals': {k: {'url': SOURCES[k], 'sha256': sha256(b).hexdigest()} for k, b in bb.items()},
        'table4_points_outside_own_CI': outliers, 'table6_inverted_interval': rev,
        'cohorts': results, 'matrix_class_order': NAMES,
    }, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
