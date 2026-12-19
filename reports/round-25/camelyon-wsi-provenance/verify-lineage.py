#!/usr/bin/env python3
"""CAMELYON and Camelyon+ audit. Downloads public manifests and edits, not images."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
import json
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

AWS = 'https://camelyon-dataset.s3.amazonaws.com/'
SCIDB = 'https://china.scidb.cn/download?fileId='
PLOS = ('https://raw.githubusercontent.com/hamzaalmobayed/segmentation_Camelyon/'
        'e9f6d2772f1a1300ed3a4516a68c9854925b6e97/CAMELYON_PLOS_FULL_REPRO_CODE_ONLY_v2/'
        'data_manifests/study_manifest.csv')
PLUS_CODE = ('https://raw.githubusercontent.com/lingxitong/MIL_BASELINE/'
             'e1c5d9fcd771f30f94437e993ecf24c0535df991/'
             'split_by_case/split_datasets_k_fold_train_val_by_case.py')
URL = {
 'CAM16_reference': AWS+'CAMELYON16/evaluation/reference.csv',
 'CAM16_image_checksums': AWS+'CAMELYON16/checksums.md5',
 'CAM17_stages':AWS+'CAMELYON17/stages.csv',
 'CAM17_image_checksums':AWS+'CAMELYON17/checksums.md5',
 'plus_four':SCIDB+'ec876cb46d395a9f98b065f74ea86baa',
 'plus_two':SCIDB+'27a9c1a8432af08cbb2687da730cf38f',
 'plus_rename':SCIDB+'643c340e6467ffe84b4fb8c232e7b2a5',
 'PLOS_split':PLOS,
 'plus_current_case_code':PLUS_CODE,
}
EXPECTED = {
 'CAM16_reference':'12c526868219a5c54931ac052057c6e9ad05df3b67d2b5dadf22ec8aa764601c',
 'CAM16_image_checksums':'5e4a4efe198cd0427d32f000c7f556f52fbf7f8a422d5210a7c1e5a12ab4ce08',
 'CAM17_stages':'1bf47c5c3b205891210f25cdfd167fb53649f5ae807379e734a50a8ca654b247',
 'CAM17_image_checksums':'b2acf3cd5a3a75605cef99d3281cc1565bcc0ce8550fdf6cceb500d993e12008',
 'plus_four':'80731da0f08702ab14519becd887ac7e804f472ff01b5ff742a700ed2452a02e',
 'plus_two':'ce7fd55e693f43675284d267eced8625fe1433010bf43ed388c7725486ed7510',
 'plus_rename':'657119d2ec415f305ba712abf6832194cf16b3ac67d78adf04a56e7feab4c2b6',
 'PLOS_split':'8ff4c852b80031b1433f431c02e5fe93487ea0fea9a46eaf0431ca3ebf978251',
 'plus_current_case_code':'f7895d45c2966badccf754047a3cb863783c26196872c5f403ae545a341c3726',
}
CENTER = {'0':'CWZ','1':'RST','2':'UMCU','3':'RUMC','4':'LPON'}
NS = {'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def grab(x):
    key,url = x
    req = Request(url,headers={'User-Agent':'Mozilla/5.0'})
    with urlopen(req,timeout=35) as r:
        raw = r.read()
    sha256 = hashlib.sha256(raw).hexdigest()
    if sha256 != EXPECTED[key]:
        raise ValueError('Original bytes changed: '+key)
    return key, (raw,{'bytes':len(raw),'sha256':sha256})


def sheet(raw):
    with ZipFile(io.BytesIO(raw)) as z:
        ss = [''.join(t.text or '' for t in r.iterfind('.//s:t',NS))
              for r in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        rows = ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//s:row',NS)
        result = []
        for node in rows[1:]:
            row = {}
            for c in node.findall('s:c',NS):
                col = re.sub(r'\d+','',c.get('r',''))
                raw_val = c.findtext('s:v','',NS)
                row[col] = ss[int(raw_val)] if c.get('t')=='s' and raw_val else raw_val
            if row.get('A') and row.get('B'):
                result.append((row['A'],row['B']))
        return result


def records(raw):
    return list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))))


def norm(s):
    return re.sub(r'\.(tif|zip)$','',s.casefold().strip().split('/')[-1])


def group(s):
    m = re.fullmatch(r'(patient_\d{3})(?:_node_\d)?',s)
    return m.group(1) if m else None


def split17(s):
    return 'train' if int(group(s).split('_')[1]) < 100 else 'test'


def path_hashes(raw,folder,ext):
    pat = rf'^([0-9a-f]{{32}})\s+\*({folder}/.+\.{ext})\r?$'
    lines = re.findall(pat,raw.decode(),re.I|re.M)
    assert len(lines)==len({norm(path) for _,path in lines})
    return {norm(path):(md5,path) for md5,path in lines}


def digest_counts(d):
    return {'files':len(d),'unique_published_checksums':len({a for a,_ in d.values()})}


def csummary(c):
    return dict(sorted(c.items()))


def assignment_summary(assign):
    return {'synthetic_groups':len(assign),
            'groups_with_multiple_partitions':sum(len(x)>1 for x in assign.values()),
            'groups_per_section':csummary(Counter('+'.join(sorted(v)) for v in assign.values()))}


def phase(labels):
    c = Counter(labels)
    if not c['macro']:
        return 'pN1mi' if c['micro'] else 'pN0(i+)' if c['itc'] else 'pN0'
    return 'pN1' if c['macro']+c['micro']<=3 else 'pN2'


def gt_types(r, is17=False):
    return r['stage'] if is17 else r['class']


def changes(old,new):
    assert set(new).issubset(old)
    trans = Counter((original,new.get(wsi,'dropped')) for wsi,original in old.items())
    return {'before':len(old),'after':len(new),
            'rows':{f'{a} -> {b}':n for (a,b),n in sorted(trans.items())},
            'retained_binary_class_changed':sum(v for (a,b),v in trans.items()
                                                if b!='dropped' and (a=='negative')!=(b=='negative')),
            'retained_detailed_class_changed':sum(v for (a,b),v in trans.items()
                                                 if b!='dropped' and a!=b)}


def main():
    with ThreadPoolExecutor(max_workers=len(URL)) as pool:
        entries = dict(pool.map(grab,URL.items()))
    txt = lambda k: entries[k][0]
    imm16 = path_hashes(txt('CAM16_image_checksums'),'images','tif')
    imm17 = path_hashes(txt('CAM17_image_checksums'),'images','tif')
    ann16 = path_hashes(txt('CAM16_image_checksums'),'annotations','xml')
    ann17 = path_hashes(txt('CAM17_image_checksums'),'annotations','xml')
    # norm is for slide extensions; normalize annotation basename here.
    ann16 = {re.sub(r'\.xml$','',k):v for k,v in ann16.items()}
    ann17 = {re.sub(r'\.xml$','',k):v for k,v in ann17.items()}
    r16 = {norm(r['image']):r for r in records(txt('CAM16_reference'))}
    old16 = {key:gt_types(v) for key,v in r16.items()}
    a17 = records(txt('CAM17_stages'))
    r17 = {norm(r['patient']):r for r in a17 if r['patient'].endswith('.tif')}
    groups = {norm(r['patient']):r['stage'] for r in a17 if r['patient'].endswith('.zip')}
    old17 = {key:gt_types(v,True) for key,v in r17.items()}
    old_groups = defaultdict(list)
    for k,v in old17.items():
        old_groups[group(k)].append(v)
    assert set(imm16)==set(r16) and set(r17).issubset(imm17)
    assert set(ann16).issubset(imm16) and set(ann17).issubset(r17)
    assert all(len(values)==5 and phase(values)==groups[g] for g,values in old_groups.items())
    current_alias = {norm(b):norm(a) for a,b in sheet(txt('plus_rename'))}
    revised4 = {current_alias.get(norm(a),norm(a)):b for a,b in sheet(txt('plus_four'))}
    revised2 = {current_alias.get(norm(a),norm(a)):b for a,b in sheet(txt('plus_two'))}
    assert len(revised4)==len(revised2)==1350 and len(current_alias)==260
    assert set(revised4)==set(revised2) and revised4.keys()<=imm16.keys()|imm17.keys()
    assert all((v=='negative')==(revised2[k]=='negative') for k,v in revised4.items())
    refined_groups = defaultdict(list)
    for k,v in revised4.items():
        if group(k):
            refined_groups[group(k)].append(v)
    labmix = lambda xs: sum(len(set(v))>1 for v in xs)
    old_new17 = changes(old17,{k:v for k,v in revised4.items() if k in old17})
    # Same predictions in both evaluations, with arbitrary correctness on removed and
    # relabelled slides. Source m-correctness on retained unchanged rows is bounded.
    binary_delta = (old_new17['before']-old_new17['after']+
                    old_new17['retained_binary_class_changed'])/old_new17['before']
    four_delta = (old_new17['before']-old_new17['after']+
                    old_new17['retained_detailed_class_changed'])/old_new17['before']
    edited_stages = [(groups[g],phase(v)) for g,v in refined_groups.items()
                     if g in groups and len(v)==5]
    by_center = defaultdict(Counter)
    for row in r17.values():
        by_center[CENTER[row['center']]][row['stage']]+=1
    cam16_split = {'train':{k:v for k,v in old16.items() if not k.startswith('test')},
                   'test':{k:v for k,v in old16.items() if k.startswith('test')}}
    plo = records(txt('PLOS_split'))
    assert len({norm(r['slide_id']) for r in plo})==len(plo)
    plo17 = defaultdict(set)
    ploc16 = Counter()
    for row in plo:
        k = norm(row['slide_id'])
        if row['dataset']=='CAMELYON17':
            assert k in r17
            plo17[group(k)].add(row['split'])
        else:
            assert k in r16
            assert (row['label'].casefold()=='normal')==(old16[k]=='negative')
            ploc16[(row['split'],'challenge_test' if k.startswith('test') else 'challenge_train')]+=1
    scode = txt('plus_current_case_code').decode()
    assert "df.groupby('case_id')['label'].nunique()" in scode and "have multiple different labels" in scode
    official_center_control = {k:{CENTER[r17[f'{k}_node_0']['center']]} for k in groups}
    # Historic GigaScience (2018) Table 4: printed cells only; data used
    # here are the later Radboud AWS deposit and align with Bandi Table V.
    early = {'CWZ':{'negative':64,'itc':11,'macro':15,'micro':10},
             'LPON':{'negative':64,'itc':7,'macro':25,'micro':4},
             'RST':{'negative':60,'itc':7,'macro':11,'micro':22},
             'RUMC':{'negative':60,'itc':8,'macro':19,'micro':13},
             'UMCU':{'negative':75,'itc':2,'macro':15,'micro':8}}
    site_two = by_center['RUMC']+by_center['UMCU']
    return {
      'input':{k:v[1] for k,v in entries.items()},
      'RADBOUD_AWS': {
        'CAM16':digest_counts(imm16), 'CAM17':digest_counts(imm17),
        'cross_prefix_equal_published_WSI_checksum_count':
            len({a for a,_ in imm16.values()} & {a for a,_ in imm17.values()}),
        'C16_original_phase_binary':{p:{'negative':sum(l=='negative' for l in dd.values()),
                                         'positive':sum(l!='negative' for l in dd.values())}
                                      for p,dd in cam16_split.items()},
        'C16_lesion_XML_files':len(ann16), 'C17_lesion_XML_files':len(ann17),
        'C17_number_lesion_XML_by_center':csummary(Counter(CENTER[r17[k]['center']] for k in ann17)),
        'CAM17_training_label_counts':{k:csummary(c) for k,c in sorted(by_center.items())},
        'CAM17_training_RUMC_UMCU_only':dict(site_two),
        'CAM17_train_authored_stage_reproduced_count':len(groups),
        'CAM17_train_official_synthetic_group_per_center_control':assignment_summary(official_center_control),
        'CAM17_early_Table_4_absolute_changes_by_center':
            {k:sum(abs(v-by_center[k][label]) for label,v in c.items()) for k,c in early.items()},
      },
      'Camelyon_plus':{
        'all_binary_names_match_four_class_when_collapsed':True,
        'canonical_join_counts':{'CAM16':sum(k in imm16 for k in revised4),
                                  'CAM17':sum(k in imm17 for k in revised4),
                                  'CAM17_released_test':sum(k in imm17 and k not in r17 for k in revised4)},
        'CAM16_train_transition':changes(cam16_split['train'],
                                       {k:v for k,v in revised4.items() if k in cam16_split['train']}),
        'CAM16_test_transition':changes(cam16_split['test'],
                                       {k:v for k,v in revised4.items() if k in cam16_split['test']}),
        'CAM17_train_transition':old_new17,
        'CAM17_training_acc_fixed_predictions_change_envelope_pct_points':
            {'binary':100*binary_delta,'four_class':100*four_delta},
        'complete_CAM17_train_five_node_groups_stage_transition':
            {f'{a} -> {b}':n for (a,b),n in sorted(Counter(edited_stages).items())},
        'scope_strict_group_split_current_author_code':
            {p:{'groups':len(vals),'four_class_mixed':labmix(vals),
                'binary_mixed':labmix([['negative' if x=='negative' else 'tumor' for x in v] for v in vals])}
             for p in ('all','train','test')
             for vals in [[v for k,v in refined_groups.items() if p=='all' or split17(k)==p]]},
      },
      'PLOS_public_manifest_negative_control': {
          'WSIs':len(plo),'C17_synthetic_groups':assignment_summary(plo17),
          'C16_official_origin_roles':
              {a+'/'+b:v for (a,b),v in sorted(ploc16.items())}},
    }


if __name__=='__main__':
    print(json.dumps(main(),indent=2,sort_keys=True))
