#!/usr/bin/env python3
"""Audit the static public release, not an attempt to rebuild unavailable weights."""
import argparse
import ast
import hashlib
import json
import re
import urllib.request
from collections import Counter
from fractions import Fraction
from pathlib import Path
from decimal import Decimal as D
from concurrent.futures import ThreadPoolExecutor

MA='1aab1f1b87f2997b6d3add44fc304a3936dacc77'
UX='14ea46b7b4c4980b46aba066aaaa24b1d9c1bb0d'
g='https://raw.githubusercontent.com/Lincen811/MA3DSeg/'+MA+'/'
api='https://api.github.com/repos/'
p=argparse.ArgumentParser()
p.add_argument('--cache',type=Path,help='optional local copies, specified by names in SOURCES')
a=p.parse_args()
SOURCES={
    'ma3tree':api+'Lincen811/MA3DSeg/git/trees/'+MA+'?recursive=1',
    'uxtree':api+'MASILab/3DUX-Net/git/trees/'+UX+'?recursive=1',
    'ma3tree-README.md':g+'README.md',
    'ma3tree-TRAINING.md':g+'TRAINING.md',
    'ma3tree-load_datasets_transforms.py':g+'load_datasets_transforms.py',
    'ma3tree-main_train.py':g+'main_train.py',
    'ma3tree-main_finetune.py':g+'main_finetune.py',
    'ma3tree-test_seg.py':g+'test_seg.py',
    'ma3tree-dataset_LBT.json':g+'dataset_LBT.json',
}
def read(name,url):
    if a.cache is not None and (a.cache/name).exists():
        return name,(a.cache/name).read_bytes()
    req=urllib.request.Request(url,headers={'User-Agent':'Academic-public-reproducibility/1'})
    return name,urllib.request.urlopen(req,timeout=30).read()
with ThreadPoolExecutor(7) as pool:
    b=dict(pool.map(lambda kv: read(*kv), SOURCES.items()))

def tree(filename, sha):
    j=json.loads(b[filename]); assert j['sha']==sha and not j['truncated']
    return {x['path']:(x['sha'],x['size']) for x in j['tree'] if x['type']=='blob'}
ma=tree('ma3tree',MA); ux=tree('uxtree',UX)
img_re=r'LBT2024/(imagesTr|imagesVal|imagesTs)/images(\d+)\.nii\.gz'
images={k:{} for k in ['imagesTr','imagesVal','imagesTs']}
for path,obj in ma.items():
    if m:=re.fullmatch(img_re,path):
        images[m[1]][m[2]]=obj
def matching(k1,k2):
    return set(images[k1].values()) & set(images[k2].values())
valcross={k for k,v in images['imagesTs'].items() if images['imagesVal'].get(k)==v}
label=lambda k:f'LBT2024/labelsVal/labels{k}.nii.gz' in ma
prediction=lambda k:f'LBT2024_output/images{k}/images{k}_seg.nii.gz' in ma
assert len(valcross)==len(images['imagesTs'])==5
assert all(label(k) and prediction(k) for k in valcross)
assert not matching('imagesTr','imagesVal') and not matching('imagesTr','imagesTs')

def recognized(text,arg):
    out=set()
    for n in ast.walk(ast.parse(text)):
        if not isinstance(n,ast.Compare) or len(n.ops)!=1 or not isinstance(n.ops[0],ast.Eq):
            continue
        if ast.unparse(n.left)==arg and isinstance(n.comparators[0],ast.Constant):
            out.add(n.comparators[0].value)
    return sorted(out)
def byte_text(n): return b['ma3tree-'+n].decode('utf-8')
docs=byte_text('TRAINING.md')
mains=['main_train.py','main_finetune.py','test_seg.py']
opts={path:recognized(byte_text(path),'args.network') for path in mains}
loader_ast=ast.parse(byte_text('load_datasets_transforms.py'))
loader=next(x for x in loader_ast.body if isinstance(x,ast.FunctionDef) and x.name=='data_loader')
accepted_datasets=recognized(ast.unparse(loader),'dataset')
def doc_args(txt):
    return dict(Counter(re.findall(r'--dataset\s+(\w+)\s+--network\s+(\w+)',txt)))
assert accepted_datasets==['lbt']
assert all('MA3DSeg' not in opts[f] for f in mains)
assert all('best_metric_model.pth' in byte_text(f) for f in mains)
assert all('dice_metric.aggregate().item()' in byte_text(f)
           and 'np.mean(dice_vals)' in byte_text(f) and 'include_background=True' in byte_text(f)
           for f in mains[:2])
assert 'arxiv.org/abs/2209.15076' in byte_text('README.md')
assert 'test_samples[\'images\']' in byte_text('test_seg.py')
assert 'dice_metric' not in byte_text('test_seg.py')
config=json.loads(b['ma3tree-dataset_LBT.json'])
same_as_ux={k:ma[k]==ux.get(k) for k in ['dataset_AMOS.json','dataset_FLARE.json','dataset_FeTA.json',
                                         'screenshots/Figure_1.png','screenshots/Figure_2.png',
                                         'screenshots/Figure1.png','screenshots/Figure2.png']}
def prefix_mean(s):
    return sum((sum(s[:i])/Fraction(i) for i in range(1,len(s)+1)),Fraction())/len(s)
n=len(images['imagesVal'])
w=[sum((Fraction(1,i) for i in range(k,n+1)),Fraction())/n for k in range(1,n+1)]
assert sum(w)==1
witness=[1,1,1,1,1]+[0]*(n-5)
paper_auto_rank={'VNet':'0.678','nnUNet':'0.682','AttnUNet':'0.669','UNETR':'0.695',
                 'Swin-UNETR':'0.714','3D UX-Net':'0.708','ISA-Net':'0.711','MEFN':'0.708','ours':'0.723'}
j={
 'archives':{'MA3DSeg_commit':MA,'3DUX-Net_commit':UX,'same_relative_path_and_blob_count':
           sum(v==ux.get(k) for k,v in ma.items()),'specific_same_blobs':same_as_ux},
 'raw_text_source_sha256':{k:hashlib.sha256(v).hexdigest() for k,v in b.items() if k not in ('ma3tree','uxtree')},
 'canonical_tree_metadata_sha256':{k:hashlib.sha256(json.dumps(v,sort_keys=True).encode()).hexdigest()
       for k,v in [('MA3DSeg',ma),('3DUX-Net',ux)]},
 'replacement_demo_LBT2024':{
   'files_by_directory':{k:len(v) for k,v in images.items()},
   'train_val_blob_overlap':len(matching('imagesTr','imagesVal')),
   'train_test_blob_overlap':len(matching('imagesTr','imagesTs')),
   'val_test_blob_overlap':len(matching('imagesVal','imagesTs')),
   'test_same_stem_and_blob_in_validation':len(valcross),
   'test_same_stem_with_val_label_and_output':sum(label(k) and prediction(k) for k in valcross),
   'dataset_LBT_json_name':config['name'],'dataset_LBT_json_modality':config['modality'],
   'dataset_LBT_json_declared_training_test':[config['numTraining'],config['numTest']]},
 'static_arguments':{
   'documented_training_dataset_network':[list(x) for x in doc_args(docs)],
   'documented_inference_dataset_network':[list(x) for x in doc_args(byte_text('README.md'))],
   'data_loader_dataset_branches':accepted_datasets,'entrypoint_model_branches':opts},
 'model_selection_aggregation':{
   'N_equal_batch_synthetic':n,'first_batch_weight':float(w[0]),'last_batch_weight':float(w[-1]),
   'first_over_last':float(w[0]/w[-1]),'all_batch_equal_mean':sum(witness)/n,
   'same_scores_early_ones':float(prefix_mean(witness)), 'same_scores_late_ones':float(prefix_mean(witness[::-1]))},
 'published_tables':{
   'table1_train_validation_slices':{'ECPC-IDS':[953,240],'HECKTOR2022':[1408,515],'AutoPET':[2263,437]},
   'table2_HECKTOR_ours_minus_MEFN_Dice':str(D('.812')-D('.810')),
   'table2_HECKTOR_ours_minus_3DUX_Dice':str(D('.812')-D('.807')),
   'table3_AutoPET_Dice_high_to_low':sorted(paper_auto_rank.items(), key=lambda x:-D(x[1])),
   'table3_AutoPET_ours_minus_best_competitor_Dice':str(D('.723')-D('.714')),
   'table3_AutoPET_ours_minus_claimed_runner_up_Dice':str(D('.723')-D('.708')),
   'table3_AutoPET_ours_minus_best_competitor_RVD':str(D('.328')-D('.316'))}
}
print(json.dumps(j,indent=2,sort_keys=True,ensure_ascii=False))
