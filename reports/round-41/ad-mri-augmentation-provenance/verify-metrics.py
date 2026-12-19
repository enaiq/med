#!/usr/bin/env python3
"""Check named paper tables and inspect released CVTC code statically (never execute it)."""
import argparse
import ast
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import re
import subprocess
import urllib.request
import zipfile

PIN = '2e21344b2f0f7937bff89aaa0625d8d8fe93930a'
URL = {
    'cvtc.pdf': 'https://www.nature.com/articles/s41746-025-02212-x.pdf',
    'cvtc-code.zip': f'https://codeload.github.com/AMTLS-LY/CVTC/zip/{PIN}',
}
PAPERS = {
    'cvtc': 'https://www.nature.com/articles/s41746-025-02212-x',
    'gptnext': 'https://www.mdpi.com/2075-4418/16/4/581',
    'fepn': 'https://sjcj.nuaa.edu.cn/sjcjycl/article/pdf/202204002?special_id=20230109101718001',
}

def prepare(directory, auto):
    directory.mkdir(exist_ok=True, parents=True)
    for fname, url in URL.items():
        path = directory / fname
        if not path.is_file():
            if not auto:
                raise FileNotFoundError(f'{fname}: {url}')
            req = urllib.request.Request(url, headers={'User-Agent':'Mozilla/5.0'})
            with urllib.request.urlopen(req,timeout=90) as r, open(path,'wb') as f:
                f.write(r.read())

def where(source, snippet):
    matches = [i for i,line in enumerate(source.splitlines(),1)
               if snippet in line and not line.lstrip().startswith('#')]
    assert len(matches) == 1, (snippet,matches)
    return matches[0]

def signs(directory):
    methods = {}
    with zipfile.ZipFile(directory / 'cvtc-code.zip') as archive:
        def read(short):
            paths = [p for p in archive.namelist() if p.endswith('/'+short)]
            assert len(paths)==1, (short,paths)
            return archive.read(paths[0]).decode('utf-8-sig').replace('\r\n','\n')
        name='Evaluate/cross-validation.py'
        v=read(name)
        t=ast.parse(v)
        calls=[ast.unparse(n.func) for n in ast.walk(t) if isinstance(n,ast.Call)]
        k=next(n for n in ast.walk(t) if isinstance(n,ast.Call) and ast.unparse(n.func)=='KFold')
        loop=next(n for n in t.body if isinstance(n,ast.For) and 'kf.split' in ast.unparse(n.iter))
        loop_calls=[ast.unparse(n.func) for n in ast.walk(loop) if isinstance(n,ast.Call)]
        train_loader_reads = sum(isinstance(n,ast.Name) and n.id=='train_loader' and isinstance(n.ctx,ast.Load)
                                 for n in ast.walk(loop))
        assert calls.count('model.load_state_dict')==1
        assert 'model.eval' in loop_calls and 'torch.no_grad' in loop_calls
        assert 'model.train' not in loop_calls and 'model.load_state_dict' not in loop_calls
        assert all(not x.endswith(('.backward','.step')) for x in loop_calls)
        assert k.args==[] and [(q.arg,ast.literal_eval(q.value)) for q in k.keywords]==[('n_splits',5)]
        assert train_loader_reads==0
        assert where(v,'model.load_state_dict(state_dict)')<loop.lineno
        methods[name]={'checkpoint_loaded_line':where(v,'model.load_state_dict(state_dict)'),
                       'zip_folder_line':where(v,'AugmentedAlzheimerDataset'),
                       'KFold_call_line':k.lineno,'loop_lines':[loop.lineno,loop.end_lineno],
                       'loaded_checkpoint_count':calls.count('model.load_state_dict'),
                       'train_loader_reads_in_loop':train_loader_reads,
                       'model_train_calls_in_loop':loop_calls.count('model.train')}
        name='Evaluate/test accuracy and recall.py'
        v=read(name)
        methods[name]={'original_folder_line':where(v,'OriginalDataset'),
                       'label_one_recall_line':where(v,'& torch.eq(label, 1)'),
                       'recall_denominator_line':where(v,'total_actual_positive +=')}
        name='Data_augmentation/add noise.py'
        v=read(name)
        methods[name]={'original_folder_line':where(v,'OriginalDataset'),
                       'noise_levels_line':where(v,'noise_levels = ['),
                       'accuracy_uses_all_loaded_rows_line':where(v,'total_sum += x.size(0)')}
        name='CVTC/CVTC_train.py'
        v=read(name)
        methods[name]={'local_input_path_line':where(v,'allin_file'),
                       'native_png_filter_line':where(v,"if f.endswith('.png')"),
                       'prefix_grouping_line':where(v,"patient_id = filename.split('_')[0]"),
                       'test_loader_at_each_epoch_line':where(v,'test_loop = tqdm(test_loader'),
                       'best_checkpoint_write_line':where(v,"torch.save(model.state_dict(), 'best_model.pth')")}
    return methods

def compatible_accuracy(s,n):
    # Published percentages at two places. Closed half-unit interval is conservative.
    target=Fraction(s)
    possible=[]
    center=target*n/100
    first=max(0,(center-n*Fraction(1,20000)).__ceil__())
    last=min(n,(center+n*Fraction(1,20000)).__floor__())
    for hits in range(first,last+1):
        if abs(Fraction(100*hits,n)-target)<=Fraction(1,200):
            possible.append(hits)
    return possible

def H(p,r):
    return 2*p*r/(p+r)

def gptnext():
    printed={'LDA':'99.84','kNN':'100.00','SVM':'99.89'}
    n=6400
    ints={m:compatible_accuracy(v,n) for m,v in printed.items()}
    assert ints=={'LDA':[6390],'kNN':[6400],'SVM':[6393]}
    rows={}
    for opponent,stat,p in [('LDA',10.24,0.0014),('SVM',7.11,0.0077)]:
        d=n-ints[opponent][0]
        rows[f'kNN vs {opponent}']={'discordant_cells':[d,0],'printed_chi2':stat,
                                   'printed_p':p,'ordinary_chi2':d,
                                   'continuity_corrected_chi2':(d-1)**2/d,
                                   'two_sided_exact_p':2**(1-d)}
    return {'published_tables_6_and_7_same_single_test_condition':{'n':n,'printed_accuracy_percent':printed,
                                                                     'integer_correct':ints,'McNemar':rows}}

def cvtc():
    a='99.61 99.48 99.23 99.03 98.39 96.88 92.48 76.33 49.16 29.47 18.03 9.61 3.48'.split()
    fits={n:{p:compatible_accuracy(p,n) for p in a} for n in [1279,1280,6400]}
    adni={}
    for name,r,p,f in [('ADNI-general','99.82','98.76','99.88'),('ADNI subtype','99.83','98.89','99.70')]:
        r,p,f=map(Fraction,(r,p,f))
        half=Fraction(1,200)
        adni[name]={'recall_percent':float(r),'precision_percent':float(p),'f1_percent':float(f),
                    'f1_upper_from_recall_and_precision_including_rounding':float(H(r+half,p+half)),
                    'f1_print_interval_min':float(f-half)}
    return {'noise_accuracy_percents_for_0_10_through_0_70_step_0_05':a,
            'denominator_sensitivity_integer_counts':fits,
            'table_1_conditional_same_weight_F1_bounds':adni}

def fepn():
    # Manual entries from official PDF §3.1, 3.2 and Tables 1 and 2.
    before=[3200,2240,896,64]
    after=[1496,1240,896,1024]
    rows={'FPN':('.918','.887','.897','.948'),'FPN+SFE':('.928','.913','.910','.975'),
          'FPN+FW':('.913','.857','.879','.962'),'FEPN':('.928','.895','.905','.979')}
    half=Fraction(1,2000)
    out={}
    for k,values in rows.items():
        p,r,f,a=map(Fraction,values)
        out[k]={'published_P_R_F_A':list(values),'pooled_harmonic':float(H(p,r)),
                'pooled_harmonic_interval':[float(H(p-half,r-half)),float(H(p+half,r+half))],
                'printed_F_interval':[float(f-half),float(f+half)]}
    _,r,_,a=map(Fraction,rows['FEPN'])
    max_err=1-(a-half)
    deficit=4*(1-(r+half))
    return {'class_order':['ND','VMD','MD','MOD'],'published_before':before,'published_after':after,
            'printed_rows':out,'min_class_share_reported_all_processed':float(Fraction(min(after),sum(after))),
            'max_possible_min_class_share_if_A_micro_R_macro':float(max_err/deficit),
            'max_possible_min_class_share_if_A_OVR_accuracy_macro_R_macro':float(2*max_err/deficit),
            'min_possible_R_if_A_micro_and_same_processed_shares':float(1-max_err/(4*Fraction(min(after),sum(after))))}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--source-dir',type=Path,default=Path('input'))
    ap.add_argument('--fetch-missing',action='store_true')
    args=ap.parse_args()
    prepare(args.source_dir,args.fetch_missing)
    pdf=args.source_dir/'cvtc.pdf'
    assert pdf.read_bytes().startswith(b'%PDF-')
    doc=subprocess.check_output(['pdftotext','-layout',str(pdf),'-'],text=True)
    for expected in ['99.61%','99.82%','98.76%','99.88%','99.83%','98.89%','99.70%','marcopinamonti','uraninjo']:
        assert expected in doc, expected
    files={}
    for name,url in URL.items():
        b=(args.source_dir/name).read_bytes()
        files[name]={'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'url':url}
    print(json.dumps({'papers':PAPERS,'inputs':files,'CVTC_commit':PIN,
                      'CVTC_static_code':signs(args.source_dir),'CVTC':cvtc(),'GPTNeXt':gptnext(),
                      'FEPN':fepn()},indent=2,ensure_ascii=False,sort_keys=True))

if __name__=='__main__':
    main()
