#!/usr/bin/env python3
"""Audit released BrainImageNet split manifests; emit only aggregate counts."""
import hashlib, io, json, re
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from urllib.request import Request, urlopen
from scipy.io import loadmat

COMMIT = '31901971cfd656737926cf77902c4622c8f0f1b0'
BASE = 'https://raw.githubusercontent.com/Chaogan-Yan/BrainImageNet/'+COMMIT+'/code/'
SEX = [f'Phenotype_Sex/Lfso_Fold{i}.mat' for i in range(1,6)]
AD = [f'Phenotype_AD/AD_NC_Lfso_Fold{i}.mat' for i in range(1,6)]
MCI = 'Phenotype_MCI/Phenotype_ADNI_MCI.mat'
TRANSFER = 'Trans_ADNI_Dx_InceptionResNetV2_simplified_wc1_mwc1.py'
PRETRAIN = 'TrainFromScratch_All_Sex_InceptionResNetV2_wc1_mwc1.py'
SCORE = 'Test_ADClassifier_on_OASIS_And_MCI_5FoldAverage.py'
RX = re.compile(r'^(\d{3}_S_\d{4})_\d{4}-\d{2}-\d{2}_\d{2}_\d{2}_\d{2}\.\d$')

def get(name):
    with urlopen(Request(BASE+name,headers={'User-Agent':'Mozilla/5.0'}),timeout=35) as r:
        b=r.read()
    sha=hashlib.sha256(b).hexdigest()
    return name,(sha,loadmat(io.BytesIO(b),simplify_cells=True) if name.endswith('.mat') else b.decode())

def person(x):
    m=RX.fullmatch(x)
    assert m, 'unexpected scan key format'
    return m.group(1)

def canonical(x):
    s=str(x).strip()
    if s.startswith('D32_ADNI_1_'):
        s=s.removeprefix('D32_ADNI_1_')
    person(s)
    return s

def qc_sex(M,subset):
    f=lambda k:M[k+'_'+subset]
    arr=list(zip(f('SUbID'),f('Dir'),f('QC'),f('QC_Corr_Binar')))
    def named(s):
        return bool(re.search(r'(?:^|[/_\\-])(?:MIRIAD|AIBL)(?:$|[/_\\-])',s,re.I))
    return {'total_rows':len(arr), 'QC_passing_rows':sum(int(q)*int(c)>2 for a,b,q,c in arr),
            'explicitly_MIRIAD_or_AIBL_marked_rows':sum(named(f'{a} {b}') for a,b,q,c in arr),
            'ADNI_all_rows':sum(str(a).startswith('D32_ADNI_1_') for a,b,q,c in arr),
            'ADNI_passing':[(canonical(a),None) for a,b,q,c in arr
                            if str(a).startswith('D32_ADNI_1_') and int(q)*int(c)>2]}

def qc_ad(M,subset):
    f=lambda k:M[k+'_'+subset]
    return [(canonical(a),int(y)) for a,y,q in zip(f('SUbID'),f('Dx'),f('QC_Corr_Binar')) if int(q)>0 and int(y) in (0,1)]

def describe(X):
    tags=defaultdict(set)
    for x,y in X:
        tags[x].add(y)
    return dict(rows=len(X),unique_scan_keys=len(tags),unique_subject_keys=len({person(x) for x in tags}),
                exact_scan_keys_with_disagreeing_labels=sum(len(v)>1 for v in tags.values()),
                rows_by_binary_label=dict(Counter(str(y) for _,y in X if y is not None)))

def overlap(left,right):
    lx={x for x,_ in left}; rp={person(x) for x,_ in right}
    rx={x for x,_ in right}; p={person(x) for x in lx}
    xx=lx&rx; pp=p&rp
    return dict(unique_scan_keys=len(xx),unique_subject_keys=len(pp),
                left_rows_with_exact_scan_key=sum(x in xx for x,_ in left),
                left_rows_with_same_subject_key=sum(person(x) in pp for x,_ in left))

def role(s,k):
    return s[k]['ADNI_passing']

def main():
    with ThreadPoolExecutor(max_workers=8) as e:
        D=dict(e.map(get,SEX+AD+[MCI,TRANSFER,PRETRAIN,SCORE]))
    S=[{k:qc_sex(D[p][1],k) for k in ('Train','Test')} for p in SEX]
    A=[{k:qc_ad(D[p][1],k) for k in ('Train','Test')} for p in AD]
    M0=D[MCI][1]
    M=[(canonical(a),int(y)) for a,y in zip(M0['MCI_SubID'],M0['MCI_Dx'])]
    T=[s for a in A for s in a['Test']]
    AD_ALL=list(set(T))
    sexsets=[{x for x,_ in role(s,'Train')} for s in S]
    assert all(k==sexsets[0] for k in sexsets)
    ad_dx=dict(AD_ALL)
    mci_y=dict(M)
    L=set(ad_dx)&set(mci_y)
    mci_group_to_disease_group=Counter(f'MCI outcome {mci_y[k]} / Dx label {ad_dx[k]}' for k in L)
    Q={}
    for i,(s,a) in enumerate(zip(S,A,strict=True),1):
        rows=Counter(x for x,_ in a['Test'])
        adtrainrows=len(a['Train'])
        # public AD train code reserves first 120 shuffled rows for epoch selection,
        # and truncates the tail to a multiple of 24 before fitting.
        max_omitted=120+adtrainrows%24
        x=overlap(M,a['Train'])
        Q[str(i)]=dict(
            sex_train={k:v for k,v in s['Train'].items() if k!='ADNI_passing'},
            sex_test={k:v for k,v in s['Test'].items() if k!='ADNI_passing'},
            sex_train_ADNI=describe(role(s,'Train')),
            diagnosis_test=describe(a['Test']),
            diagnosis_train=describe(a['Train']),
            diagnosis_nominal_test_rows_after_code_batch_truncation=len(a['Test'])//24*24,
            diagnosis_test_duplicate_scan_multiplicity=dict(Counter(rows.values())),
            diagnosis_test_vs_diagnosis_train=overlap(a['Test'],a['Train']),
            diagnosis_test_vs_sex_train=overlap(a['Test'],role(s,'Train')),
            MCI_vs_sex_train=overlap(M,role(s,'Train')),
            MCI_vs_diagnosis_candidate_train=x,
            MCI_unique_keys_minimum_fitted_if_released_disease_code_and_manifest_were_run_as_written=
                max(0,x['unique_scan_keys']-max_omitted),
            diagnosis_candidate_train_rows_max_excluded_before_fit=max_omitted)
    candidate_sets=[{k for k,_ in a['Train']} for a in A]
    mci_multiplicity=Counter(sum(x in ss for ss in candidate_sets) for x in {k for k,_ in M})
    out=dict(
        commit=COMMIT, source_sha256={p:v[0] for p,v in D.items()},
        folds=Q, train_ADNI_key_sets_identical_across_all_five_sex_manifests=True,
        all_diagnosis_test=describe(T), all_sex_train_ADNI_rows_distinct_keys=describe(role(S[0],'Train')),
        diagnosis_test_vs_sex_train=overlap(T,role(S[0],'Train')),
        MCI=describe(M), MCI_vs_disease_all=overlap(M,AD_ALL),
        MCI_distinct_subject_keys_per_outcome_label={str(y):len({person(x) for x,v in M if v==y}) for y in sorted(set(mci_y.values()))},
        exact_shared_keys_MCI_outcome_label_vs_disease_training_label=dict(mci_group_to_disease_group),
        MCI_overlap_unique_scan_keys_by_number_of_disease_candidate_train_folds=dict(mci_multiplicity),
        MCI_vs_diagnosis_matched_rows_by_MCI_binary_group={
            str(y):overlap([(x,v) for x,v in M if v==y],AD_ALL) for y in sorted({v for _,v in M})})
    ss=[{x for x,_ in a['Test']} for a in A]
    out['diagnostic_test_unique_scan_keys_ever_in_several_disease_test_folds']=sum(sum(k in f for f in ss)>1 for k in {x for x,_ in T})
    dd=D[TRANSFER][1].splitlines(); pp=D[PRETRAIN][1].splitlines(); ff=D[SCORE][1].splitlines()
    def line(ll,token): return next(n for n,s in enumerate(ll,1) if token in s)
    out['public_code_anchors']={
        'ADNI_prefix':line(dd,'_D32_ADNI_1_'),
        'AllIn_sex_checkpoint_in_AD_transfer':line(dd,'FromScratch_Gender_IncepResN_lr01_AllIn.h5'),
        'transfer_retains_StemEnd':line(dd,"index('StemEnd')"),
        'disease_inner_validation_and_training_slice':line(dd,'parallel_model.fit(Data_Train[5*batch_size'),
        'sex_QC_cutoff':line(pp,'QC_2Way_Train > 2'),
        'MCI_input_local_MAT_path_in_test_code':line(ff,'MCI_All_1.mat'),
        'MCI_label_loaded_in_test_code':line(ff,"SubInfo['MCI_Dx']")}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))

if __name__=='__main__':main()
