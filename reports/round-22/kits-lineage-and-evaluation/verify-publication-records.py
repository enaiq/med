#!/usr/bin/env python3
"""Compute source registry lineage, published metrics constraints and split bounds."""
from urllib.request import Request,urlopen
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from decimal import Decimal
from statistics import mean,stdev
from pathlib import Path
import argparse,collections,html,io,json,re,subprocess
import numpy as np
A='https://html.rhhz.net/ZZDXXBLXB/html/20260109.htm?view=1'
AF='https://html.rhhz.net/ZZDXXBLXB/html/PIC/zzdxxblxb-58-1-65-3.jpg'
B='https://link.springer.com/content/pdf/10.1186/s12880-024-01359-5.pdf'
C='https://inass.org/wp-content/uploads/2025/12/2026063012-2.pdf'
HF='https://huggingface.co/api/datasets/neheller/KiTS-Challenge-Imaging/revision/65f1f295873a326230153c7e1de0c7dba10f0b29?blobs=true'
M='https://raw.githubusercontent.com/neheller/'
DOWNLOADERS={
 '19':M+'kits19/456b293435b25303bbc7995f094f83a0afdff0eb/starter_code/get_imaging.py',
 '21':M+'kits21/04728e4b3026922303b0de46de32c890434e157c/kits21/starter_code/get_imaging.py',
 '23':M+'kits23/c1088353084c17b8882a11db71429e7c022b7785/kits23/download.py',
}
def get(u):
    for _ in range(3):
        try:
            req=Request(u,headers={'User-Agent':'Mozilla/5.0 replication-audit','Referer':A})
            with urlopen(req,timeout=25) as r:
                b=r.read()
            return b,dict(url=u,bytes=len(b),sha256=sha256(b).hexdigest())
        except OSError as e:last=e
    raise last
def pages(b):
    assert b.startswith(b'%PDF')
    p=subprocess.run(['pdftotext','-layout','-','-'],input=b,stdout=subprocess.PIPE,check=True)
    return p.stdout.decode().split('\f')
def metrics_stc(ps):
    pgs=ps[8:11]; rows=[]
    for ti,px in enumerate(pgs,1):
        t=px.splitlines()
        s=next(i for i,l in enumerate(t) if re.match(r'Table '+str(ti)+r'\s',l.strip()))
        nums=[]
        for l in t[s+2:]:
            if not l.strip():
                if nums:break
                continue
            if ti==1 and '√' not in l:continue
            if ti>1 and not re.match(r'\s*(U-Net|PSPNet|Deeplabv3|UNet|DC-UNet|TransUnet|SwinUnet|MaxViT-UNet|STC-UNet)',l): continue
            n=[float(v) for v in re.findall(r'\b\d+\.\d+\b',l)]
            if len(n)<6:continue
            label=f'V{len(nums)+1}' if ti==1 else ('STC-UNet' if 'STC-UNet' in l else l.strip().split('[')[0].strip())
            j,d,acc,pr,rc,f=n[:6]
            nums.append({'row':label,'as_published':n[:6],'IoU_minus_Dice_pp':j-d,
                'IoU_gt_Dice_even_allowing_rounding':j-.005>d+.005,
                'F1_neq_Dice_even_allowing_rounding':abs(f-d)>.01})
        rows.append(dict(table=ti,rows=nums,n=len(nums),IoU_over_Dice=sum(x['IoU_gt_Dice_even_allowing_rounding'] for x in nums),
            F1_differs_from_Dice=sum(x['F1_neq_Dice_even_allowing_rounding'] for x in nums)))
    assert [t['n'] for t in rows]==[4,9,6]
    assert '5327' in ps[7] and '4262' in ps[7] and '1065' in ps[7]
    return rows
def metrics_cn(b):
    txt=b.decode('utf-8-sig')
    readable=lambda s: ' '.join(html.unescape(re.sub('<[^>]+>',' ',s)).split())
    q=re.search(r'(?is)<table\s+id="Table2".*?</table>\s*</div>',txt)
    if q is None:
        q=re.search(r'(?is)<table\s+id="Table2".*?<table\s+id="Table3"',txt)
    body=q.group(0)
    r=[]
    for row in re.findall(r'(?is)<tr\b[^>]*>(.*?)</tr>',body):
        a=[readable(c) for c in re.findall(r'(?is)<td\b[^>]*>(.*?)</td>',row)]
        if len(a)==7 and all(re.fullmatch(r'\d+\.\d+',x) for x in a[1:]):
            r.append([a[0],*[float(x) for x in a[1:]]])
    assert len(r)==6, r
    assert re.search(r'肝脏.{0,40}肾脏.{0,50}检测和分割',readable(txt))
    return {'columns':['model','liver_F1','liver_Accuracy','liver_Recall','kidney_F1','kidney_Accuracy','kidney_Recall'],
        'as_published':r}
def metrics_gap(v,n_range):
    cent=Decimal(str(v)); lo=cent-Decimal('0.005');hi=cent+Decimal('0.005')
    return [(n,k) for n in n_range for k in (0, *range(max(1,round(n*float(cent/100))-2), min(n+1,round(n*float(cent/100))+3)))
             if lo<=Decimal(100)*Decimal(k)/Decimal(n)<hi]
def metrics_intl(ps):
    s=' '.join(ps[12:15])
    assert 'Indiana University Health' in s and '98.91' in s
    fold=[float(x) for x in re.findall(r'(?i)Fold-[1-5]\s+(\d+\.\d+)',ps[13])]
    assert len(fold)==5,fold
    f=[[150,0],[1,2499]] # Manual transcription, Fig. 8, printed p.216/PDF p.15. Axes labeled Predicted/True.
    n=sum(map(sum,f));c=f[0][0]+f[1][1]
    return {'paper_case_pool_train_after_exclusion':285,
        'printed_fold_accuracy':fold,
        'integer_accuracy_pairs_n_1_to_285_each_fold':[metrics_gap(v,range(1,286)) for v in fold],
        'highest_nonperfect_accuracy_when_n_at_most_285':100*284/285,
        'fold_mean':mean(fold),'fold_sample_sd':stdev(fold),
        'printed_fig7_panel_order':[1,2,3,4,5,4,5],
        'printed_fig7_fold2_top_left_percent':100.7,
        'fig8_as_printed_rows_true_cols_pred_benign_malignant':f,
        'fig8_correct_total':[c,n],'fig8_overall_percent':100*c/n,
        'fig8_rows_percent':[100*f[0][0]/sum(f[0]),100*f[1][1]/sum(f[1])],
        'table9_external_accuracy_percent':98.91,'fig8_minus_table9_pp':100*c/n-98.91,
        'integer_pairs_external_if_exactly_210':metrics_gap(98.91,[210]),
        'cross_fold_mw_if_fit_228_public_ext_210_lower_bound':max(0,228+210-300),
        'all_285_retained_cases_overlap_public_ext_210_at_least':285+210-300}
def leakage_bound(r):
    a=np.array([r['tumor_positive_axial_slices'] for r in r if r['release']==19 and 'tumor_positive_axial_slices' in r])
    N,T=5327,4262; rem=int(a.sum())-N
    assert len(a)==210 and rem>=0
    # q[m] = exact probability all other m-1 images from the test case are excluded from the T training images.
    q={1:1.}
    for m in range(2,int(max(a))+1):
        q[m]=q[m-1]*(N-T-m+1)/(N-m+1)
    best=np.full(rem+1,-np.inf); best[0]=0.
    for size in map(int,a):
        after=np.full(rem+1,-np.inf)
        for k in range(min(size,rem)+1):
            m=size-k
            p=m*q.get(m,0.)
            np.maximum(after[k:],best[:rem+1-k]+p,out=after[k:])
        best=after
    return dict(N=N,n_training=T,original_tumor_positive_slices=int(a.sum()),hypothetical_deleted_orig_layers=rem,
        aggregation_count_differential_fraction=rem/int(a.sum()),cohort_size=len(a),
        expected_exposure_lower_bound_any_composition=1-len(a)/N,
        expected_exposure_lower_bound_if_original_layers_only_selected=1-float(best[rem])/N)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('public_masks_json')
    a=p.parse_args()
    mask=json.loads(Path(a.public_masks_json).read_text())
    with ThreadPoolExecutor(8) as e:
        source=dict(zip(('cn','cnfig','stc','intl','hf','down19','down21','down23'),e.map(get,[A,AF,B,C,HF,*DOWNLOADERS.values()])))
    reg=json.loads(source['hf'][0]); imgs={m['rfilename']:m['lfs']['sha256'] for m in reg['siblings'] if m['rfilename'].startswith('images/')}
    for k in DOWNLOADERS:
        s=source['down'+k][0].decode()
        assert 'HF_DATASET_REPO = "neheller/KiTS-Challenge-Imaging"' in s and 'HF_DATASET_REVISION = "main"' in s and '/images/' in s
    ids19={r['public_case_key'] for r in mask['rows'] if r['release']==19}
    assert len(ids19)==len({imgs[f'images/{k}.nii.gz'] for k in ids19})==210
    common="\n".join(f'{k},{imgs[f"images/{k}.nii.gz"]}' for k in sorted(ids19)).encode()
    print(json.dumps(dict(source={k:v[1] for k,v in source.items()},
        artifact_registry=dict(official_common_imaging_revision=reg['sha'],official_imaging_lfs_paths=len(imgs),
            shared_19_21_lfs_objects=len(ids19),ordered_public_210_imaging_manifest_sha256=sha256(common).hexdigest()),
        Ren=metrics_cn(source['cn'][0]),Hu=metrics_stc(pages(source['stc'][0])),
        STC_slice_split=leakage_bound(mask['rows']),Rajarao=metrics_intl(pages(source['intl'][0]))),
        indent=2,ensure_ascii=False))
if __name__=='__main__':main()
