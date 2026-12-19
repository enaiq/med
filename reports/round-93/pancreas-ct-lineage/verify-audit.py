#!/usr/bin/env python3
"""R93: public acquisition lineage, fixed score splits and journal figure check.
All returned objects are aggregate. Requires Pillow and Poppler for Figure 12.
"""
import argparse
import collections
import concurrent.futures
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import struct
import subprocess
import tempfile
import urllib.request
import zipfile
from decimal import Decimal

HERE = Path(__file__).resolve().parent
SOURCES = json.loads((HERE / 'source-links.json').read_text(encoding='utf-8'))
VALUES = json.loads((HERE / 'printed-values.json').read_text(encoding='utf-8'))
def sha(data):
    return hashlib.sha256(data).hexdigest()

def get(spec, cache, offline):
    name = spec['file']
    path = cache / name
    if not path.exists():
        if offline or spec.get('local_only'):
            locator = spec.get('locator', 'named public source')
            raise FileNotFoundError(f'Place this local input in --cache: {name} ({locator})')
        req = urllib.request.Request(spec['url'], headers={'User-Agent': 'med-public-audit/1.0'})
        with urllib.request.urlopen(req, timeout=35) as response:
            data = response.read()
        temp = path.with_suffix(path.suffix + '.part')
        temp.write_bytes(data)
        temp.replace(path)
    data = path.read_bytes()
    if 'sha256' in spec:
        assert sha(data) == spec['sha256'], name
    return data

def tcia_archive(b):
    from io import BytesIO
    out = {}
    with zipfile.ZipFile(BytesIO(b)) as z:
        for name in z.namelist():
            m = re.fullmatch(r'label(\d+)\.nii\.gz', name.split('/')[-1], flags=re.I)
            if not m:
                continue
            number = int(m[1])
            data = z.read(name)
            with gzip.GzipFile(fileobj=BytesIO(data)) as gz:
                hdr = gz.read(352)
            assert struct.unpack_from('<i', hdr)[0] == 348
            assert hdr[344:347] == b'n+1'
            dims = struct.unpack_from('<8h', hdr, 40)[1:4]
            spacing = struct.unpack_from('<8f', hdr, 76)[1:4]
            assert dims[:2] == (512, 512) and len(spacing) == 3
            assert number not in out
            out[number] = {'data_sha': sha(data), 'n': dims[2], 'spacing': spacing}
    return out

def phys(data):
    rows = list(data.values())
    spaces = [tuple(round(z, 5) for z in r['spacing']) for r in rows]
    return {
        'n': len(rows),
        'slice_count_range': [min(r['n'] for r in rows), max(r['n'] for r in rows)],
        'spacing_min_median_max_mm': [
            [min(s), round(statistics.median(s), 5), max(s)] for s in zip(*spaces)
        ],
        'z_spacing_counts_mm': {str(z): n for z,n in sorted(collections.Counter(s[2] for s in spaces).items())},
        'z_spacing_in_1p5_to_2p5mm': sum(1.5 <= s[2] <= 2.5 for s in spaces)
    }

def summarize_split(train, test, alias, labeled=None):
    u, v = set(train), set(test)
    assert len(u) == len(train) and len(v) == len(test)
    shared_group = bool(u & alias and v & alias)
    return {
        'train_rows': len(u), 'test_rows': len(v), 'literal_overlap_rows': len(u & v),
        'train_scan_groups': len(u) - max(0, len(u & alias) - 1),
        'test_scan_groups': len(v) - max(0, len(v & alias) - 1),
        'same_scan_groups_in_both': int(shared_group),
        'test_rows_same_scan_as_train': len(v & alias) if shared_group else 0,
        'cross_boundary_alias_pairs': len(u & alias) * len(v & alias),
        **({
            'overlap_training_aliases_in_labeled_pool': len(set(train[:labeled]) & alias) if shared_group else 0,
            'overlap_training_aliases_in_unlabeled_pool': len(set(train[labeled:]) & alias) if shared_group else 0
        } if labeled is not None else {})
    }

def read_list(data):
    rows = data.decode().split()
    ids = [re.fullmatch(r'PANCREAS_(\d+)\.h5', x, re.I) for x in rows]
    assert all(ids)
    return [int(x[1]) for x in ids]

def sum_test(rows):
    return {
        'test_rows': sum(r['test_rows'] for r in rows),
        'test_rows_same_scan_as_train': sum(r['test_rows_same_scan_as_train'] for r in rows),
        'cross_boundary_alias_pairs': sum(r['cross_boundary_alias_pairs'] for r in rows),
        'folds_with_cross_boundary_scan': sum(r['same_scan_groups_in_both'] for r in rows)
    }

def gprob(a, t, n, k):
    return round((math.comb(n,k)-math.comb(n-a,k)-math.comb(n-t,k)+math.comb(n-a-t,k))/math.comb(n,k), 9)

def tar_msd(b):
    i = 0
    while i + 512 <= len(b):
        h = b[i:i+512]
        fname = h[:100].split(b'\x00')[0].decode()
        n = int(h[124:136].strip(b' \x00') or b'0', 8)
        if fname == 'Task07_Pancreas/dataset.json':
            assert i + 512 + n <= len(b)
            d = json.loads(b[i+512:i+512+n])
            train_set = {r['image'].split('/')[-1] for r in d['training']}
            test_set = {r.split('/')[-1] for r in d['test']}
            label_set = {r['label'].split('/')[-1] for r in d['training']}
            return {'counts_json_fields': [d['numTraining'],d['numTest']],
                    'counts_actual_records': [len(d['training']),len(d['test'])],
                    'training_test_name_overlap': len(train_set & test_set),
                    'training_filename_label_match_count': len(train_set & label_set),
                    'labels_literal': d['labels'],
                    'total_records':len(d['training']) + len(d['test'])}
        i += 512 + 512 * ((n + 511) // 512)
    raise ValueError('dataset.json missing from archive prefix')

def sign(x):
    return (x > 0) - (x < 0)

def yd(x,y):
    return round(float(Decimal(str(x)) - Decimal(str(y))), 8)

def figure_check(pdf):
    from PIL import Image
    # Figure 12, issue p.3613, physical PDF p.12, 120 DPI render.
    # For each subplot: fixed y window and whisker column centers (No, Yes).
    crops = {
        'Dice':(845,977,191,257), 'Jaccard':(845,977,370,437),
        'Precision':(1024,1157,191,257), 'Recall':(1024,1157,370,437)
    }
    with tempfile.TemporaryDirectory(prefix='page-audit-', dir=pdf.parent) as d:
        out = Path(d) / 'p3613'
        subprocess.run(['pdftoppm','-f','12','-l','12','-r','120','-png','-singlefile',str(pdf),str(out)],check=True)
        im=Image.open(out.with_suffix('.png')).convert('RGB')
        assert im.size == (1021,1432)
        results={}
        for cutoff in (150,170,180,195):
            res={}
            for metric,(top,bot,*centers) in crops.items():
                ends=[]
                for center in centers:
                    yy=[y for y in range(top,bot) if sum(max(im.getpixel((x,y))) < cutoff for x in range(center-4,center+5))>=3]
                    assert yy
                    ends.append([min(yy),max(yy)])
                no,yes=ends
                res[metric]={'extent_y_no_yes':ends,
                             'direction_yes_minus_no_min_and_max':[sign(no[1]-yes[1]),sign(no[0]-yes[0])]}
            results[str(cutoff)]=res
    return results

def do_audit(cache,offline):
    cache=cache.resolve()
    if not offline:
        cache.mkdir(parents=True,exist_ok=True)
    c3_root = SOURCES['c3_raw_root']
    c3_specs = ([{'file':'c3-'+p+s+'.list', 'url':c3_root+'dataset/Pancreas/Flods/'+p+s+'.list'}
                  for p in ('train','test') for s in ('','0','1','2','3')]
                + [{'file':'c3-'+p, 'url':c3_root+p} for p in ('train_Pancreas.py','test.py')])
    specs = SOURCES['files'] + c3_specs
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        data = dict(zip((s['file'] for s in specs), ex.map(lambda s:get(s,cache,offline),specs)))
    tc = data['tcia.html'].decode()
    alias_text = re.search(r'Previously posted cases\s*#(\d+)\s+and\s+#(\d+).*?same scan as case\s*#(\d+)',tc,re.I)
    assert alias_text
    alias = {int(x) for x in alias_text.groups()}
    a=tcia_archive(data['nih-v1.zip']); b=tcia_archive(data['nih-v2.zip'])
    assert set(a) - set(b) == {int(alias_text[1]),int(alias_text[2])}
    assert len(alias & set(b))==1
    unchanged=sum(a[i]['data_sha']==b[i]['data_sha'] for i in set(a)&set(b))
    assert unchanged == len(b)
    txt = data['tvms-pinned.md'].decode()
    tests=[[int(f),list(range(int(lo),int(hi)+1))]
          for f,lo,hi in re.findall(r'Fold #([0-9]+)\*\*: testing on Cases (\d+), \d+, \.\.\., (\d+)[.;]',txt)]
    assert [f for f,_ in tests] == [0,1,2,3]
    assert collections.Counter(i for f,test in tests for i in test)==collections.Counter(set(a))
    tv = [summarize_split(sorted(set(a) - set(test)),test,alias) for f,test in tests]
    for i,summary in enumerate(tv):
        scores = re.findall(r'Fold #\d+\*\* \| [^\n]*?\|\s+(\d+\.\d+)%',txt)
        summary['score_in_author_readme_percent']=float(scores[i])
    c3=[]
    c3_all_test=[]
    traincode=data['c3-train_Pancreas.py'].decode()
    testcode=data['c3-test.py'].decode()
    default_train=re.search(r"^\s*train_flod='(train\d+\.list)'",traincode,re.M)[1]
    default_test=re.search(r"Flods/(test\d+\.list)",testcode)[1]
    assert default_train[5:-5] == default_test[4:-5]
    assert '/Flods/'+default_test in traincode
    labeled=int(re.search(r'^\s*labeled_idxs = list\(range\((\d+)\)\)',traincode,re.M)[1])
    cap=int(re.search(r'^\s*unlabeled_idxs = list\(range\(\d+, (\d+)\)\)',traincode,re.M)[1])
    for s in ('0','1','2','3'):
        tr=read_list(data['c3-train'+s+'.list'])
        te=read_list(data['c3-test'+s+'.list'])
        assert set(tr) | set(te) == set(a)
        c3_all_test+=te
        c3.append(summarize_split(tr,te,alias,labeled if s==default_test[4:-5] else None))
    assert collections.Counter(c3_all_test)==collections.Counter(set(a))
    default_lists=summarize_split(read_list(data['c3-train.list']), read_list(data['c3-test.list']),alias)
    yin=VALUES['yin_tables']
    f=figure_check(cache / 'yin.pdf')
    t=subprocess.check_output(['pdftotext','-f','12','-l','12','-layout',str(cache/'yin.pdf'),'-']).decode()
    assert all(str(x) in t for row in yin['table4'].values() for arr in row.values() for x in arr)
    assert all(k in t for k in ('添加','未添加','0. 49%','0. 71%','1. 83%'))
    raw_t4_di={}
    for metric in yin['table4']['yes']:
        y,n=yin['table4']['yes'][metric],yin['table4']['no'][metric]
        delta=[yd(a,b) for a,b in zip(y,n)]
        fd=f['180'][metric]['direction_yes_minus_no_min_and_max']
        assert all(d[metric]['direction_yes_minus_no_min_and_max']==fd for d in f.values())
        raw_t4_di[metric]={'printed_yes_minus_no_mean_sd_min_max_pp':delta,
                           'extremum_directions_same_as_table':sum(u==sign(v) for u,v in zip(fd,delta[2:])),
                           'extremum_directions_same_as_swapped_table':sum(u==-sign(v) for u,v in zip(fd,delta[2:]))}
    h=data['hunan.html'].decode()
    for token in VALUES['hunan']['verification_tokens']:
        assert token in h, token
    msd=tar_msd(data['msd-initial.bin'])
    assert msd['counts_actual_records']==msd['counts_json_fields']==[281,139]
    return {
        'tcia':{'old_v1':phys(a),'current_v2':phys(b),'removed_label_files':len(set(a)-set(b)),
                'retained_labels_exact_nii_gz_bytes':unchanged,'official_shared_scan_groups':1,
                'old_group_rows':len(alias)},
        'tvms':{'folds':tv,'total':sum_test(tv)},
        'c3s3':{'folds':c3,'total':sum_test(c3),'default_unnumbered_companion_lists':default_lists,
                 'code_default_fold':int(default_test[4:-5]),'code_labeled_samples':labeled,
                 'code_train_upper_index':cap,'code_fold_train_sizes':[x['train_rows'] for x in c3],
                 'folds_with_case_count_less_than_code_upper_index':sum(x['train_rows']<cap for x in c3),
                 'reported_figures':VALUES['c3s3']['scores'],
                 'single_pooled_patient_macro_dice_gap_after_drop3_pp_conservative':[
                    round((82*.02-3*100)/79,6),round((82*.04+3*100)/79,6)]},
        'chinese_journals':{'yin_table4':raw_t4_di,
                            'yin_figure12':f['180'],
                            'figure_thresholds_checked':list(f),
                            'yin_t2_downsample2_equal_to_t4_printed_yes_fields':sum(
                                x==y for k,arr in yin['table4']['yes'].items()
                                for x,y in zip(arr,yin['table2_downsample_2'][k])),
                            'yin_t1_vs_t2_4x_precision_sd_percent':yin['t1_and_t2_4x_precision_sd'],
                            'hypothetical_p_uniform_Yin_same_scan_in_train_and_test':gprob(57,17,82,3),
                            'hypothetical_p_uniform_Yin_same_scan_in_development_and_test':gprob(65,17,82,3),
                            'hypothetical_p_uniform_Yue_same_scan_in_train_and_test':gprob(62,20,82,3)},
        'msd_public_package':msd,
        'stable_source_sha256':{n:sha(b) for n,b in sorted(data.items()) if n not in ('hunan.html','tcia.html')}
    }

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--offline', action='store_true')
    a=p.parse_args()
    print(json.dumps(do_audit(a.cache,a.offline),ensure_ascii=False,indent=2,sort_keys=True))
