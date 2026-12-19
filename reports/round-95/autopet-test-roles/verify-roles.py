#!/usr/bin/env python3
"""Compare only local public release manifests and notebook AST/code; emit aggregates."""
import argparse
import ast
from collections import Counter
import csv
import hashlib
from pathlib import Path
import json
import re

def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def pid(case):
    m=re.match(r'^fdg_([0-9a-f]+)',case,re.I)
    assert m
    return m[1].lower()

def code_locations(code):
    tree=ast.parse(code)
    node_types=['test_return','population','repeat_interval','test_iter','test_label','test_Dice_call','Dice_used_for_selection','checkpoint_branch','checkpoint_write']
    out={}
    for node in ast.walk(tree):
        if isinstance(node,ast.Assign):
            target=ast.unparse(node.targets[0])
            if target=='test_subjects' and ast.unparse(node.value)=='single_scan_subjects[:200]': out['population']=node.lineno
            if target=='val_interval' and isinstance(node.value,ast.Constant):out['repeat_interval']=node.value.value
            if target=='(val_inputs, val_labels)' and 'val_data' in ast.unparse(node.value) and 'label' in ast.unparse(node.value):out['test_label']=node.lineno
            if target=='pbar_test' and 'test_loader' in ast.unparse(node.value):out['test_iter']=node.lineno
            if target=='mean_dice' and ast.unparse(node.value)=='dice_metric.aggregate().item()':out['Dice_used_for_selection']=node.lineno
        if isinstance(node,ast.Call) and ast.unparse(node)=='dice_metric(y_pred=val_outputs, y=val_labels)':
            out['test_Dice_call']=node.lineno
        if isinstance(node,ast.Return) and node.value and ast.unparse(node.value)=='(train_loader, test_loader)':
            out['test_return']=node.lineno
        if isinstance(node,ast.If) and ast.unparse(node.test)=='mean_dice > best_metric':
            out['checkpoint_branch']=node.lineno
            for child in ast.walk(node):
                if isinstance(child,ast.Call) and ast.unparse(child.func)=='torch.save' and len(child.args)>=2 and ast.unparse(child.args[1])=='best_ckpt_path':
                    out['checkpoint_write']=child.lineno
    assert set(out)==set(node_types), sorted(out)
    return out

def body(cache):
    result={}
    groups={}
    result['local_sha256']={}
    tests=[]
    for fraction in (10,30,100):
        p=cache/f'liu-foundation-{fraction}.csv'
        result['local_sha256'][p.name]=sha(p)
        with p.open(newline='',encoding='utf-8-sig') as f:
            sets=Counter()
            byrole={}
            tester=set(); validator=set()
            for row in csv.DictReader(f):
                key=row['scan_rel_path']
                assert key not in byrole
                sets[row['split']]+=1
                byrole[key]=row['split']
                if row['is_test']=='yes': tester.add(key)
                if row['is_val']=='yes': validator.add(key)
        assert len(tester)==len(validator)==len(tester&validator)==200
        tests.append(tester)
        groups[fraction]=byrole
        result[f'segmentation_{fraction}pct']={'role_counts':dict(sets),'test':len(tester),'val':len(validator),
                'val_and_test':len(tester&validator),'test_donors':len({pid(k) for k in tester})}
    result['shared_tests_across_three_manifests']=len(set.intersection(*tests))
    ds={}
    for part in ('train','val','test'):
        p=cache/f'liu-{part}.txt'
        result['local_sha256'][p.name]=sha(p)
        lines=p.read_text().splitlines()
        ds[part]=set(lines)
        assert len(lines)==len(ds[part])
    result['detection_roles_cross_segmentation_100pct_roles']={
        k:dict(Counter(groups[100][p] for p in v)) for k,v in ds.items()
    }
    result['detection_role_donor_counts']={k:len({pid(x) for x in a}) for k,a in ds.items()}
    k=('train','val','test')
    result['detection_roles_donor_intersection']={a+'_'+b:len({pid(x) for x in ds[a]}&{pid(x) for x in ds[b]})
                for i,a in enumerate(k) for b in k[i+1:]}
    paths=[
        f'fm-nnunetv2-{n}%training{suf}.ipynb' for n in (10,30,100) for suf in ('','-mae')
    ]+[f'fm-{p}-{n}%training.ipynb' for p in ('swinv2base','swinv2large','swinv2small') for n in (10,30,100)]+[
        'fm-swinv2large-100%training-mae.ipynb'
    ]
    summary={}
    for loc in paths:
        p=cache/loc
        result['local_sha256'][p.name]=sha(p)
        cells=json.loads(p.read_text())['cells']
        summary[loc]=[{'code_cell_1_based':i+1,**code_locations(s)} for i,c in enumerate(cells)
                      if c['cell_type']=='code' and 'for val_data in pbar_test' in
                      (s:=''.join(c['source']))]
        assert summary[loc]
    result['notebooks']=len(summary)
    result['checkpoint_selection_code_branches']=sum(map(len,summary.values()))
    result['all_checked_eval_intervals_epochs']=sorted({x['repeat_interval'] for q in summary.values() for x in q})
    result['notebook_static_locations']=summary
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,required=True)
    a=p.parse_args()
    print(json.dumps(body(a.cache),sort_keys=True,indent=2))
