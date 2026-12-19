#!/usr/bin/env python3
"""Recompute public chest CT lineage and archive count bounds; emit aggregates only."""
import collections
import concurrent.futures
import csv
import hashlib
from fractions import Fraction as F
import io
import json
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

TCIA = 'https://www.cancerimagingarchive.net/wp-content/uploads/'
NBIA = 'https://services.cancerimagingarchive.net/nbia-api/services/v1/getSeries?Collection='
URL = {
    'calibration': TCIA + 'CalibrationSet_NoduleData.xlsx',
    'test_v1': TCIA + 'TestSet_NoduleData.xlsx',
    'test_v2': TCIA + 'TestSet_NoduleData_PublicRelease_wTruth.xlsx',
    'lungx_ct': NBIA + 'SPIE-AAPM%20Lung%20CT%20Challenge&Modality=CT&format=json',
    'lidc_ct': NBIA + 'LIDC-IDRI&Modality=CT&format=json',
    'luna_candidates': 'https://huggingface.co/datasets/MedOtter/LUNA16/resolve/main/candidates.csv',
}
SHA256 = {
 'calibration':'c82757116b971fad170ba3d2dcbfd782651c292a576593917ae6fd0c87e330b8',
 'test_v1':'c7bdb902e9ebb618f053424c946887828a1de6a0ec723bfcefe01b4ea640aa89',
 'test_v2':'21270dca3c696e61d5e7ea2af8716d87018d226c14aaa179f2483df2c72ce27d',
 'luna_candidates':'f72af66d77b6d95d49d40745a371cecd91e758f467a83734b86521d627836649'
}
LUNA_ZENODO_MD5 = '2493fb3a766f71a7e1c6591d45191215'
NS = {'x': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def fetch(item):
    key, url = item
    request = urllib.request.Request(url, headers={'User-Agent':'Mozilla/5.0'})
    with urllib.request.urlopen(request, timeout=65) as response:
        raw = response.read()
    sha256 = hashlib.sha256(raw).hexdigest()
    if key in SHA256 and SHA256[key] != sha256:
        raise ValueError('Published file changed: ' + key)
    return key, (raw, {'size':len(raw), 'sha256':sha256})


def xlsx(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ss = [''.join(t.text or '' for t in si.iterfind('.//x:t', NS))
              for si in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        nodes = ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//x:row', NS)
        return [{re.sub(r'\d+', '', c.get('r')):
                 ss[int(c.findtext('x:v','0',NS))] if c.get('t') == 's' else c.findtext('x:v','',NS)
                 for c in row if c.get('r')} for row in nodes]


def study_summary(records):
    counts = collections.Counter(records.values())
    return {'series':len(records),'subjects':len(counts),
            'series_per_subject':dict(sorted(collections.Counter(counts.values()).items()))}


def select_bounds(by_scan, goal):
    # Dynamic program: count selected scan bounds among subsets with specified B/M totals.
    states = {(0,0): (0,0)}
    for group in by_scan.values():
        next_states = {}
        for (b,m),(lo,hi) in states.items():
            for x in range(group['benign']+1):
                for y in range(group['malignant']+1):
                    if b+x > goal[0] or m+y > goal[1]:
                        continue
                    k, c = (b+x,m+y), int(x+y>0)
                    v = next_states.get(k,(10**9,-1))
                    next_states[k] = (min(v[0],lo+c), max(v[1],hi+c))
        states = next_states
    return states.get(goal)



def recist_bound(n, mean, sd, smallest, largest):
    """Armato Table 1, one-decimal tolerance, entire population SD envelope."""
    m, d, xmin, xmax = map(F,(mean,sd,smallest,largest))
    error = F('0.05')
    mu_low, mu_high = m-error, m+error
    # For k above 30, count the known maximum once and the known minimum
    # separately. Cauchy gives the remaining sum-to-zero residual bound.
    top = xmax-error-mu_high
    threshold = F(30)-mu_high
    low_magnitude = mu_low-(xmin+error)
    most_negative_minimum = xmin-error-mu_high
    upper = n*(d+error)**2
    envelope = {}
    for k in range(1,n-1):
        positive_sum_lb = top+(k-1)*threshold
        leftover_abs_sum_lb = max(F(0), positive_sum_lb+most_negative_minimum)
        envelope[k] = top**2+(k-1)*threshold**2+low_magnitude**2+leftover_abs_sum_lb**2/(n-k-1)
    max_k = max(k for k,v in envelope.items() if v <= upper)
    return {'n':n, 'source_printed':{'mean':mean,'SD':sd,'minimum':smallest,'maximum':largest},
            'largest_possible_number_above_30_under_moment_bound':max_k,
            'minimum_within_3_to_30_inclusive':n-max_k,
            'smallest_impossible_number_above_30':max_k+1,
            'its_minimum_squared_deviation_sum':float(envelope[max_k+1]),
            'maximum_squared_deviation_sum':float(upper)}


def common_series_metadata(left,right):
    fields = ('Manufacturer','ManufacturerModelName','ImageCount','SoftwareVersions')
    canonical = lambda x: re.sub(r'\W+','',str(x or '').casefold())
    out = {}
    for k in (3,4):
        a = collections.Counter(tuple(canonical(v.get(f)) for f in fields[:k]) for v in left)
        b = collections.Counter(tuple(canonical(v.get(f)) for f in fields[:k]) for v in right)
        common = a.keys() & b.keys()
        out['+'.join(fields[:k])] = {'key_combinations':len(common),
                                    'series_possible_pairs':sum(a[v]*b[v] for v in common)}
    return out


def main():
    with concurrent.futures.ThreadPoolExecutor(max_workers=len(URL)) as ex:
        inp = dict(ex.map(fetch, URL.items()))
    cal = [r for r in xlsx(inp['calibration'][0]) if r.get('A','').startswith('CT-Training-')]
    v1 = [r for r in xlsx(inp['test_v1'][0]) if r.get('A','').startswith('LUNGx-')]
    v2 = [r for r in xlsx(inp['test_v2'][0]) if r.get('A','').startswith('LUNGx-')]
    key = lambda r: (r['A'],r['B'])
    j1 = {key(r):(r['C'],r['D']) for r in v1}
    j2 = {key(r):(r['C'],r['D']) for r in v2}
    assert len(j1) == len(v1) and len(j2) == len(v2) and j1 == j2
    raw_test_labels = collections.Counter(r['E'].strip().casefold() for r in v2)
    label = {'benign nodule':'benign','primary lung cancer':'malignant',
             'suspicious malignant nodule':'malignant'}
    groups = collections.defaultdict(collections.Counter)
    for r in v2:
        groups[r['A']][label[r['E'].strip().casefold()]] += 1
    tests = sum(groups.values(), collections.Counter())
    calibrations = collections.Counter(r['D'].strip().casefold() for r in cal)
    u1 = json.loads(inp['lidc_ct'][0]); u2 = json.loads(inp['lungx_ct'][0])
    lidc = {v['SeriesInstanceUID']:v['PatientID'] for v in u1}
    lungx = {v['SeriesInstanceUID']:v['PatientID'] for v in u2}
    lidc_studies = {row['StudyInstanceUID'] for row in u1}
    lungx_studies = {row['StudyInstanceUID'] for row in u2}
    # Case spelling used in the two official files agrees after case normalization.
    test_ids = {r['A'].casefold() for r in v2}
    cal_ids = {r['A'].casefold() for r in cal}
    test_ct = {u:p for u,p in lungx.items() if p.casefold() in test_ids}
    cal_ct = {u:p for u,p in lungx.items() if p.casefold() in cal_ids}
    assert not (test_ids & cal_ids)
    assert {p.casefold() for p in lungx.values()} == test_ids | cal_ids
    assert set(test_ct).isdisjoint(cal_ct)
    b, s = tests['benign'],raw_test_labels['suspicious malignant nodule']
    cb = calibrations['benign']
    raw = inp['luna_candidates'][0]
    assert hashlib.md5(raw).hexdigest() == LUNA_ZENODO_MD5
    candidate_rows = csv.DictReader(io.TextIOWrapper(io.BytesIO(raw), encoding='utf-8', newline=''))
    classes = collections.defaultdict(collections.Counter)
    for row in candidate_rows:
        classes[row['class']][row['seriesuid']] += 1
    found = set().union(*classes.values())
    groups_summary = lambda t: {f'{x}B+{y}M':n for (x,y),n in sorted(t.items())}
    assert set(classes) == {'0','1'} and len(test_ct) == 60 and len(cal_ct) == 10
    outcomes = {
        'file_checksums':{k:q[1] for k,q in inp.items()},
        'lungx': {
            'v1_test_rows':len(v1), 'v2_test_rows':len(v2), 'matched_same_key_and_location':len(j1),
            'v1_rows_with_diagnosis':sum(bool(r.get('E')) for r in v1),
            'v2_raw_label_counts':dict(raw_test_labels), 'official_test_binary_counts':dict(tests),
            'calibration_binary_counts':dict(calibrations), 'test_CT':study_summary(test_ct),
            'calibration_CT':study_summary(cal_ct),
            'same_scan_mixture':groups_summary(collections.Counter((g['benign'],g['malignant'])
                                                                for g in groups.values())),
            'paper_2021_31B_25M_possible_test_scans':select_bounds(groups,(31,25)),
            'paper_2021_30B_25M_possible_test_scans':select_bounds(groups,(30,25)),
            'paper_2026_45B_16M_possible_test_scans':select_bounds(groups,(45,16)),
            'paper_2026_B_caps':{
                'v2_official_test_B':b, 'v2_official_test_plus_calibration_B':b+cb,
                'v2_if_both_suspicious_are_benign_test_B':b+s,
                'v2_if_both_suspicious_are_benign_test_plus_calibration_B':b+cb+s,
                # Source paper Table 1 has at least one test B above 30 mm by RECIST.
                'if_source_RECIST_3_to_30_official_test_B_at_most':b-1,
                'if_source_RECIST_3_to_30_official_plus_unfiltered_calibration_B_at_most':b+cb-1,
            },
        },
        'LIDC_IDRI':study_summary(lidc),
        'armato_table1_RECIST_moment_bound':{
            'malignant':recist_bound(36,'18.6','6.7','5.7','45.0'),
            'benign':recist_bound(37,'15.8','8.2','4.6','34.6'),
        },
        'LIDC_vs_LUNGx_whole_series_metadata_screen':common_series_metadata(u1,u2),
        'LIDC_vs_LUNGx_exact_CT_series_UID_intersection':len(lidc.keys() & lungx.keys()),
        'LIDC_vs_LUNGx_exact_study_UID_intersection':len(lidc_studies & lungx_studies),
        'LUNA16_candidate_archive': {
            'zenodo_md5_match':hashlib.md5(raw).hexdigest(),
            'rows':sum(sum(v.values()) for v in classes.values()),
            'series':len(found), 'LIDC_series_exact_match':len(found & lidc.keys()),
            'LIDC_subjects_for_matched_series':len({lidc[v] for v in found & lidc.keys()}),
            'LUNGx_series_exact_match':len(found & lungx.keys()),
            'per_detection_flag':{
                t:{'rows':sum(v.values()), 'series':len(v),
                   'LIDC_series_exact_match':len(v.keys() & lidc.keys()),
                   'LIDC_subjects_for_matched_series':len({lidc[k] for k in v.keys() & lidc.keys()})}
                for t,v in sorted(classes.items())
            }
        }
    }
    print(json.dumps(outcomes, indent=2, sort_keys=True, ensure_ascii=False))


if __name__ == '__main__':
    main()
