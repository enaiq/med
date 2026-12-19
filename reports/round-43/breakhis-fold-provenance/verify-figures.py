#!/usr/bin/env python3
"""Reproduce figure-table arithmetic and statically read the Fang et al. author code."""
import argparse
import ast
from fractions import Fraction as F
from hashlib import sha256
import io
import json
from math import sqrt
from pathlib import Path
import urllib.request
import zipfile

URLS={
    'fang.pdf':'https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0311728&type=printable',
    'fang-code-pin.zip':'https://codeload.github.com/tangshu-yu/Breast-cancer-detection/zip/c77aee6e98ea5f6617ceacce10b99d361a9a02ce'}
# Source order: image sets at 40/100/200/400×, native PDF Tables 1–3 and Fig.6, pp.10–12.
FANG_COUNTS={40:(625,1370),100:(644,1437),200:(623,1390),400:(588,1232)}
FANG_T2={40:((500,1096),(125,274)),100:((516,1150),(128,287)),
         200:((499,1112),(124,278)),400:((417,986),(117,246))}
FANG_F6={40:((273,0),(1,125)),100:((285,5),(2,123)),
         200:((277,5),(1,119)),400:((242,8),(4,109))}
FANG_T3_16={40:('99.75','99.64','100.00','99.82','99.42'),
            100:('98.31','99.30','98.28','98.79','96.03'),
            200:('98.51','99.64','98.23','98.93','96.50'),
            400:('96.69','98.37','96.80','97.58','92.39')}
ZJU_SOURCE='https://www.zjujournals.com/eng/article/2022/1008-973X/202204012.shtml'
ZJU_COLOR_T3={'no stain normalization':('24.4','8.9','90.0','78.64','83.94','83.33'),
              'Vahadane':('13.3','4.4','95.5','87.76','91.47','91.11'),
              'Cycle-GAN':('10.0','3.3','96.7','90.63','93.56','93.33')}
FANG_DATA_FIELDS=('accuracy','precision','recall','F1','MCC')
ZJU_DATA_FIELDS=('FPR','FNR','recall','precision','F1','accuracy')

def read(key,directory):
    if directory:
        return (directory/key).read_bytes()
    req=urllib.request.Request(URLS[key],headers={'User-Agent':'Mozilla/5.0'})
    with urllib.request.urlopen(req,timeout=60) as r: return r.read()

def sha(b):return {'bytes':len(b),'sha256':sha256(b).hexdigest()}

def metrics(tp,fn,fp,tn):
    def pct(a,b): return 100*F(a,b) if b else F(0)
    f1=pct(2*tp,2*tp+fp+fn)
    n=(tp+fp)*(tp+fn)*(tn+fp)*(tn+fn)
    mcc=100*(tp*tn-fp*fn)/sqrt(n) if n else 0.
    return dict(accuracy=pct(tp+tn,tp+fn+fp+tn),precision=pct(tp,tp+fp),recall=pct(tp,tp+fn),
                F1=f1,MCC=mcc,FPR=pct(fp,fp+tn),FNR=pct(fn,tp+fn))

def eq(value,printed):
    dp = len(printed.split('.')[-1]) if '.' in printed else 0
    return abs(float(value)-float(printed))<=.5*10**(-dp)+1e-10

def matches(m,row,fields):return [k for k,v in zip(fields,row) if eq(m[k],v)]

def fang():
    out={}
    for mag,m in FANG_F6.items():
        ((tp,fn),(fp,tn))=m
        matrix_row=[tp+fn,fp+tn]
        matrix_column=[tp+fp,fn+tn]
        assert matrix_column==list(reversed(FANG_T2[mag][1]))
        orig = {k:v for k,v in metrics(tp,fn,fp,tn).items() if k in FANG_DATA_FIELDS}
        flipped={k:v for k,v in metrics(tp,fp,fn,tn).items() if k in FANG_DATA_FIELDS}
        train_printed=list(FANG_T2[mag][0])
        test_printed=list(FANG_T2[mag][1])
        native=FANG_COUNTS[mag]
        simtest=[n//5 for n in native]
        assert simtest==test_printed
        out[mag]={'Fang_Fig6_row_labels_malignant_then_benign':m,
                  'Fang_table_2_train_B_M':train_printed,'Fang_table_2_test_B_M':test_printed,
                  'Fig6_row_totals_M_B':matrix_row,'Fig6_column_totals_M_B':matrix_column,
                  'native_image_totals_B_M':native,
                  'train_B_M_by_published_code_rule_80_percent':list(map(lambda u:u[0]-u[1],zip(native,simtest))),
                  'reported_Table3_at_16':dict(zip(FANG_DATA_FIELDS,FANG_T3_16[mag])),
                  'fields_reproduced_using_published_axes':matches(orig,FANG_T3_16[mag],FANG_DATA_FIELDS),
                  'percent_with_true_rows_as_published':{k:float(v) for k,v in orig.items()},
                  'percent_with_true_columns_matching_table_2':{k:float(v) for k,v in flipped.items()}}
    return out

def zju():
    rows={}
    for name,data in ZJU_COLOR_T3.items():
        sub=defaultdict_lite()
        for tp in range(91):
            for fp in range(91):
                m=metrics(tp,90-tp,fp,90-fp)
                hit=set(matches(m,data,ZJU_DATA_FIELDS))
                tup=[tp,90-tp,fp,90-fp]
                if {'FPR','FNR','accuracy'}<=hit:sub['fit_FPR_FNR_accuracy'].append(tup)
                if {'recall','precision','F1'}<=hit:sub['fit_recall_precision_F1'].append(tup)
                if len(hit)==len(data):sub['fit_all'].append(tup)
        p,r=map(F,(data[3],data[2]))
        rows[name]={'table_3_percent':dict(zip(ZJU_DATA_FIELDS,data)),
                    'printed_FNR_plus_recall_pct':float(F(data[1])+r),
                    'F1_harmonic_of_printed_P_R_pct':float(2*p*r/(p+r)),
                    'balanced_candidate_TP_FN_FP_TN':sub}
    return {'publisher':ZJU_SOURCE,
            'test_n_if_unrounded_30_percent_of_600':180,
            'balanced_test_case_sensitivity':rows}

def defaultdict_lite():return {'fit_FPR_FNR_accuracy':[],'fit_recall_precision_F1':[],'fit_all':[]}

def code_static(archive):
    def where(s,part):
        ids=[i for i,line in enumerate(s.splitlines(),1)
             if part in line and not line.lstrip().startswith('#')]
        assert len(ids)==1,(part,ids)
        return ids[0]
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        def readname(name):
            f=next(n for n in z.namelist() if n.endswith('/'+name))
            s=z.read(f).decode('utf-8-sig')
            ast.parse(s)
            return s
        d=readname('data_split.py'); p=readname('model_prediction.py'); r=readname('image-route-process.py')
        return {'data_split.py':{'random_seed_0_line':where(d,'random.seed(0)'),
                                 'class_and_image_list_unordered_lines':[where(d,'for cla in os.listdir'),where(d,'images = os.listdir')],
                                 'sample_per_image_line':where(d,'random.sample(images, k=int(num * split_test_rate))'),
                                 'default_example_target_400x_line':where(d,'bengin-and-maligant\\400X')},
                'image-route-process.py':{'example_class_directories_for_40x_in_order_B_M':[where(r,'40X\\bengin'),where(r,'40X\\maligant')]},
                'model_prediction.py':{'label_zero_correct_counted_as_TP':[where(p,'TP = TP + 1')-1,where(p,'TP = TP + 1')],
                                         'label_one_correct_counted_as_TN':where(p,'TN = TN + 1'),
                                         'errors_class_zero_as_FP_class_one_as_FN':[where(p,'FP = FP + 1'),where(p,'FN = FN + 1')],
                                         'printed_P_R_formula_lines':[where(p,'Precision = (TP)/(TP+FP)'),where(p,'Recall = (TP)/(TP+FN)')],
                                         'default_test_set_placeholders':[where(p,"test_data_dir = r'...'"),where(p,"model_path = r'...'")]}}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source-dir',type=Path)
    args=p.parse_args()
    a,b=(read(key,args.source_dir) for key in URLS)
    assert a.startswith(b'%PDF-')
    print(json.dumps({'sources':{k:{'url':URLS[k],**sha(buf)} for k,buf in zip(URLS,[a,b])},
                      'Fang2025_Fig6_and_Tables':fang(),'Fang_author_code':code_static(b),
                      'Zhang_Li2022_color_normalization':zju()},ensure_ascii=False,indent=2,sort_keys=True))

if __name__=='__main__':main()
