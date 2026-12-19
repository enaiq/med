#!/usr/bin/env python3
"""Audit the split/sentence in JNS 56(4):591 using the original paper and fixed open labels."""
import csv, gzip, hashlib, io, json, re, subprocess, urllib.request
import numpy as np

PAPER = 'https://jns.nju.edu.cn/article/2020/0469-5097/0469-5097-2020-56-4-591.shtml'
PDF = 'https://jns.nju.edu.cn/CN/article/downloadArticleFile.do?attachType=PDF&id=1223'
META = ('https://raw.githubusercontent.com/mlmed/torchxrayvision/7d4bc53f937ddf86c24b2251986cd1adafd6ccab/'
        'torchxrayvision/data/Data_Entry_2017_v2020.csv.gz')
def download(url):
    req = urllib.request.Request(url, headers={'User-Agent':'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=35) as handle:
        return handle.read()
def sha(x):
    return hashlib.sha256(x).hexdigest()

raw = download(PDF)
assert raw.startswith(b'%PDF')
pages = subprocess.run(['pdftotext','-layout','-','-'],input=raw,check=True,capture_output=True).stdout.decode()
compact = re.sub(r'\s+','',pages)
for token in ('10%作为验证集','20%作为测试集','20%作为验证','10%作为测试集','0.790'):
    assert token in compact, token
mraw = gzip.decompress(download(META))
items = list(csv.DictReader(io.StringIO(mraw.decode('utf-8-sig'))))
assert len(items) == len({r['Image Index'] for r in items}) == 112120
labels = [set(r['Finding Labels'].split('|')) for r in items]
patient = np.asarray([int(r['Patient ID']) for r in items])
def estimate(name):
    positive = np.array([name in x for x in labels],dtype=bool)
    pa, ne = np.flatnonzero(positive), np.flatnonzero(~positive)
    size = 2*len(pa)
    ntrain = (7*size)//10
    ntests = (size//5, size//10)
    rng = np.random.default_rng(20261219028)
    output = {n:[] for n in ntests}
    for _ in range(500):
        pool = rng.permutation(np.r_[pa, rng.choice(ne, len(pa), replace=False)])
        train_pt = np.unique(patient[pool[:ntrain]])
        for n in ntests:
            q = pool[-n:]
            seen = np.isin(patient[q], train_pt)
            pp = np.unique(patient[q])
            output[n].append((np.mean(seen), np.mean(np.isin(pp,train_pt)), np.mean(seen[positive[q]])))
    return {'source_positive_images':len(pa),'balanced_images':size,'train_images':ntrain,
            'test_scenarios':[
                {'test_images':n,'test_percent':20 if n==ntests[0] else 10,
                'validation_images_as_remainder':size-ntrain-n,
                '2.5_50_97.5_percentiles':{
                    f:np.quantile(np.asarray(output[n])[:,i],[.025,.5,.975]).round(6).tolist()
                    for i,f in enumerate(('test_images_from_training_patient','unique_test_patients_in_training',
                                          'positive_test_images_from_training_patient'))}}
                for n in ntests]}
source_order = ['Atelectasis','Cardiomegaly','Effusion','Infiltration','Mass','Nodule','Pneumonia',
                'Pneumothorax','Consolidation','Edema','Emphysema','Fibrosis','Pleural_Thickening','Hernia']
auc = [.822,.903,.900,.741,.862,.721,.790,.865,.869,.902,.867,.921,.788,.851]
print(json.dumps({
 'pdf_url':PDF,'pdf_bytes':len(raw),'pdf_sha256':sha(raw),
 'decoded_public_csv_sha256':sha(mraw),
 'public_csv_any_finding':sum(x!={'No Finding'} for x in labels),
 'split_section_2_2_train_validation_test_pct':[70,10,20],
 'split_table_1_note_train_validation_test_pct':[70,20,10],
 'Table_1_auc_transcribed':dict(zip(source_order,auc)),
 'Table_1_auc_mean':sum(auc)/len(auc),
 'pneumonia_gap_to_0_900':round(.9-auc[6],3),
 'seed':20261219028,'iterations':500,'numpy':np.__version__,
 'image_randomization_counterfactuals':{x:estimate(x) for x in ('Nodule','Mass','Pneumonia')}
},ensure_ascii=False,sort_keys=True,indent=2))
