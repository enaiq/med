#!/usr/bin/env python3
"""Recompute publication-level MRI meta-analysis checks; no subject-level data."""
import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from hashlib import sha1, sha256
from io import BytesIO
import json
from math import sqrt
from pathlib import Path
import re
from types import SimpleNamespace
from urllib.request import Request, urlopen
from xml.etree.ElementTree import fromstring

SOURCE=Path(__file__).resolve().with_name('sources.json')
STAR=[-.41,-.15,-.10,-1.8,-.60,-1.05,-.82,-.32,-2.2,-.23]
TRUE_LEFT=[1,1,2,3,4,5,6,7,8,9,10,10]
TRUE_RIGHT=[10,9,8,7,6,5,4,3,2,1,1,2]


def rd(x):
    return round(x,10)


def weighted_random(d,v):
    w=[1/x for x in v]
    fixed=sum(x*a for x,a in zip(d,w))/sum(w)
    Q=sum((x-fixed)**2*a for x,a in zip(d,w))
    C=sum(w)-sum(t*t for t in w)/sum(w)
    tau=max(0.,(Q-(len(d)-1))/C)
    wr=[1/(t+tau) for t in v]
    center=sum(x*w for x,w in zip(d,wr))/sum(wr)
    Cprint=sum(w)-sum(sqrt(x) for x in w)/sum(w)
    errs=[rd(x-fixed) for x in d]
    return dict(d=d,v=v,weighted_fixed=rd(fixed),
                paper_Q_radicands=errs, paper_Q_in_real_domain=all(x>=0 for x in errs),
                paper_C=rd(Cprint), published_tau_formula_without_zero_truncation=rd((0-(len(d)-1))/Cprint)
                if len(set(d))==1 else None,
                source_Q=rd(Q),source_C=rd(C),source_tau2=rd(tau),
                source_random_summary=rd(center),source_random_weights=[rd(x) for x in wr])


def worksheet_summary(inp):
    info=[]
    for i,k,score,p,num,hits in inp['rows']:
        exact=abs(hits/500-p)<1e-13
        info.append(dict(row=i,GO=k, numeric_cells=num, above_printed_ES=hits, published_P=p,
                         matches_count_divide_500=exact,
                         finite_cells_only_fraction=None if not num else rd(hits/num),
                         raw_missing_if_counting_500_runs=500-num,
                         count_fraction_interval_if_unknown_scores_could_exceed=[rd(hits/500),rd((hits+500-num)/500)]))
    assert len(info)==29 and all(x['matches_count_divide_500'] for x in info)
    assert sum(x['numeric_cells'] for x in info)==1192
    assert [x['row'] for x in info if x['numeric_cells']==0]==inp['enriched_rows_with_no_numeric']
    return dict(input_columns=inp['counts_columns'],unrepresented_numbered_columns=inp['omitted_columns'],
                identical_all_Na_vectors=inp['surrogate_columns_all_Na'],
                distinct_all_column_vectors=inp['column_patterns'],
                non_all_Na_vectors=inp['counts_columns']-inp['surrogate_columns_all_Na'],
                case_exceedance_floor_from_printed_procedure=1/500,
                matches_all_reported_nominal_p=len(info), rows=info)


def confirm_summary_xlsx(raw,want):
    from openpyxl import load_workbook
    w=load_workbook(BytesIO(raw),read_only=True,data_only=True)
    assert w.sheetnames==['summary']
    a=list(w.active.values)
    h,*r=a
    assert tuple(h[:4])==('GO_term','description','ES_GMV','P_SA')
    ex=[(i,int(k[3:])) for i,k in enumerate(h) if isinstance(k,str) and re.fullmatch(r'ES_\d+',k)]
    assert len(ex)==want['counts_columns'] and len(h)==len(ex)+4
    keys=[k for i,k in ex]
    assert len(set(keys))==len(ex)
    assert sorted(set(range(1,501))-set(keys))==want['omitted_columns']
    cols=Counter(tuple(rr[i] for rr in r) for i,k in ex)
    n_rows=0
    for i,row,k in zip(range(2,31),r,want['rows']):
        numeric=[]
        for j,__ in ex:
            v=row[j]
            if isinstance(v,(int,float)):
                numeric.append(v)
            else:
                assert v==want['nonnumeric_cell_value']
        got=[i,row[0],row[2],row[3],len(numeric),sum(x>row[2] for x in numeric)]
        assert got==k,(i,got,k)
        n_rows+=1
    assert n_rows==len(r)==29
    assert cols[(want['nonnumeric_cell_value'],)*29]==want['surrogate_columns_all_Na']
    assert len(cols)==want['column_patterns']
    assert max(t for k,t in cols.items() if any(isinstance(x,(int,float)) for x in k))==1


def top_fingerprint():
    d=dict(zip(range(1,11),STAR))
    rank=sorted(d,key=d.get)
    chosen_id=int(len(d)*.3)
    threshold=d[chosen_id]
    taken=[k for k in d if d[k]<=threshold]
    # This rank comparator uses the same zero-based position and inclusive cutoff as the code.
    rank_threshold=d[rank[chosen_id]]
    correct=[k for k in d if d[k]<=rank_threshold]
    old_map=[[d.get(k,0) if k in taken else 0 for k in geom] for geom in (TRUE_LEFT,TRUE_LEFT)]
    control=[[d.get(k,0) if k in taken else 0 for k in geom] for geom in (TRUE_LEFT,TRUE_RIGHT)]
    return dict(n_models=10, source_dict_lookup_ID=chosen_id,source_dict_threshold=threshold,
                source_kept_roi_ids=taken,rank_comparator_ID=rank[chosen_id],
                rank_comparator_value=rank_threshold,rank_comparator_kept=correct,
                absent_lookup_ID_raises_key_error=True,
                main_notebook_surface_flag=False,
                invalid_main_notebook_keywords=['csv_dir','out_dir'],
                toy_export_using_current_annot_constants=old_map,
                toy_export_with_distinct_annot_inputs_as_control=control)


def bind_defs(src,names,env):
    code=ast.parse(src)
    sub=[i for i in code.body if isinstance(i,ast.FunctionDef) and i.name in names]
    assert len(sub)==len(names)
    exec(compile(ast.Module(body=sub,type_ignores=[]),'<selected public functions>','exec'),env)
    return code


def author_checks(raw, info, ts):
    import numpy as np
    m=ast.parse(raw['meta_analysis/model.py'])
    cl=next(x for x in m.body if isinstance(x,ast.ClassDef) and x.name=='RandomModel')
    obj=next(x for x in cl.body if isinstance(x,ast.FunctionDef) and x.name=='gen_weights')
    ns={'np':np}
    exec(compile(ast.Module(body=[obj],type_ignores=[]),'<public method>','exec'),ns)
    for t in info:
        o=SimpleNamespace(effect_sizes=np.array(t['d']),variances=np.array(t['v']))
        ns['gen_weights'](o)
        assert rd(o.tau_square)==t['source_tau2']
        assert [rd(x) for x in o.weights]==t['source_random_weights']
        assert rd(sum(o.weights*o.effect_sizes)/sum(o.weights))==t['source_random_summary']

    pe=raw['meta_roi.py']
    g=ast.parse(pe)
    const={}
    for it in g.body:
        if not isinstance(it,ast.Assign):
            continue
        for item in it.targets:
            if isinstance(item,ast.Name) and item.id in ('annots','surfs','l_r'):
                const[item.id]=ast.literal_eval(it.value)
    assert const['annots'][0]==const['annots'][1] and '.L.' in const['annots'][0]
    assert const['surfs'][0]!=const['surfs'][1] and const['l_r']==['L','R']
    class Gii:
        def remove_gifti_data_array_by_intent(self,*_):
            pass
        def add_gifti_data_array(self,a):
            self.payload=np.asarray(a).tolist()
    class GiiArray:
        def __new__(cls,a,**_):
            return a
        @staticmethod
        def from_array(a,**_):
            return a
    inputs={i+1:SimpleNamespace(total_effect_size=f,p=1e-7) for i,f in enumerate(STAR)}
    names=lambda d:[f'{i}.csv' for i in inputs]
    files={}
    paths=SimpleNamespace(join=lambda *a:'/'.join(a),isdir=lambda _:True)
    fake_os=SimpleNamespace(path=paths,listdir=names,mkdir=lambda _:None)
    source={const['annots'][0]:TRUE_LEFT,'_synth_right_labels_':TRUE_RIGHT}
    arrays={'np':np,'os':fake_os,'csv_meta_analysis':lambda x,**_:inputs[int(x.split('/')[-1][:-4])],
            'surface':SimpleNamespace(load_surf_data=lambda x:np.array(source[x])),
            'nib':SimpleNamespace(load=lambda _ : Gii(),save=lambda x,p:files.update({p:x.payload})),
            'GiftiDataArray':GiiArray,'annot_dir':'{}','surf_dir':'{}',**const}
    bind_defs(pe,['meta_ct','sort_models','bon_cor'],arrays)
    fn=arrays['meta_ct']
    fn(2,0)
    assert len(files)==2 and np.allclose(list(files.values()),ts['toy_export_using_current_annot_constants'],rtol=0,atol=1e-7)
    assert list(files.values())[0]==list(files.values())[1]
    files.clear()
    arrays['annots']=[const['annots'][0],'_synth_right_labels_']
    fn(2,0)
    assert len(files)==2 and np.allclose(list(files.values()),ts['toy_export_with_distinct_annot_inputs_as_control'],rtol=0,atol=1e-7)
    assert list(files.values())[0]!=list(files.values())[1]
    inputs={j+30:v for j,v in inputs.items()}
    try:
        fn(2,0)
    except KeyError as e:
        assert e.args==(3,)
    else:
        raise AssertionError('top cutoff accesses a rank number as ROI key')
    calls=json.loads(raw['Meta_analysis.ipynb'])['cells']
    target=ast.parse(''.join(calls[5]['source']))
    targets=[x for x in ast.walk(target) if isinstance(x,ast.Call)
       and isinstance(x.func,ast.Attribute) and x.func.attr=='meta_ct']
    assert len(targets)==2
    for call in targets:
        parsed={k.arg:ast.literal_eval(k.value) if isinstance(k.value,ast.Constant) else 'fake'
               for k in call.keywords}
        assert parsed['save_gii'] is False
        for z in ts['invalid_main_notebook_keywords']:
            try:
                fn(2,0,**{z:'fake'})
            except TypeError as e:
                assert z in str(e)
            else:
                raise AssertionError(f'keyword {z} unexpectedly accepted')
    plot=json.loads(raw['Plot_results.ipynb'])['cells']
    sub=ast.parse(''.join(plot[3]['source']))
    plot_ct=[x for x in ast.walk(sub) if isinstance(x,ast.Call)
     and isinstance(x.func,ast.Attribute) and x.func.attr=='meta_ct']
    assert len(plot_ct)==3 and all(any(k.arg=='save_gii' and ast.literal_eval(k.value) is False
                                        for k in c.keywords) for c in plot_ct)

    sd_env={'np':np}
    bind_defs(raw['meta_analysis/utils.py'],['cal_mean_std_n'],sd_env)
    a0=np.arange(5.)
    a1=np.arange(4.,9.)
    m0,s0,n0=sd_env['cal_mean_std_n'](a0)
    m1,s1,n1=sd_env['cal_mean_std_n'](a1)
    d_ratio=np.std(a0,ddof=1)/sqrt(((n0-1)*s0**2+(n1-1)*s1**2)/(n0+n1-2))
    assert (m0,m1,n0,n1)==(2.,6.,5,5) and abs(d_ratio-sqrt(5/4))<1e-14
    src=raw['meta_analysis/utils.py'].decode()
    assert re.search(r'np\.std\(arrays,\s*axis=axis\)',src)
    data=raw['meta_analysis/data.py'].decode()
    assert '(n1-1)*(s1**2)+(n2-1)*(s2**2)' in data


def verify_primary(raw, s):
    m=fromstring(raw['PMC11365916.1.xml'])
    math='http://www.w3.org/1998/Math/MathML'
    for x in ('IEq16','IEq18'):
        t=m.find(f".//inline-formula[@id='{x}']")
        assert t is not None and len(t.findall(f'.//{{{math}}}msqrt'))==1
    m0=m.find(".//inline-formula[@id='IEq14']")
    assert m0 is not None and 'Q' in ''.join(m0.itertext())
    t1=next(t for t in m.findall('.//table-wrap') if any('Detailed subject information' in ''.join(c.itertext())
                            for c in t.findall('caption')))
    row=next(r for r in t1.findall('.//tr') if 'Male/female' in ''.join(r.itertext()))
    p=[tuple(map(int,re.fullmatch(r'(\d+)/(\d+)',v).groups()))
       for c in list(row) if re.fullmatch(r'\d+/\d+',v:=''.join(c.itertext()).strip())]
    z=[x for grp in s['table1_cohort_male_female_pairs'].values() for x in grp]
    assert list(map(list,p))==z
    main=' '.join(''.join(m.itertext()).split())
    for term in ('500 surrogate','ADNI1, ADNI2, and ADNI3','3,118'):
        assert term in main,term
    confirm_summary_xlsx(raw['12264_2024_1218_MOESM3_ESM.xlsx'],s['xlsx_summary'])


def get_sources(s, directory):
    def f(it):
        k,v=it
        if directory:
            d=(directory/k).read_bytes()
        else:
            for attempt in range(2):
                try:
                    with urlopen(Request(v['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=11) as r:
                        d=r.read()
                    break
                except OSError:
                    if attempt:
                        raise
        assert len(d)==v['bytes'] and sha256(d).hexdigest()==v['sha256'],k
        if 'git_blob_sha1' in v:
            assert sha1(f'blob {len(d)}\0'.encode()+d).hexdigest()==v['git_blob_sha1'],k
        return k,d
    with ThreadPoolExecutor(max_workers=3) as t:
        return dict(t.map(f,s['frozen_files'].items()))


def main():
    a=argparse.ArgumentParser(description=__doc__)
    g=a.add_mutually_exclusive_group()
    g.add_argument('--online',action='store_true')
    g.add_argument('--raw-dir',type=Path)
    c=a.parse_args()
    s=json.loads(SOURCE.read_text(encoding='utf8'))
    if c.online or c.raw_dir:
        raw=get_sources(s,c.raw_dir)
        verify_primary(raw,s)
    meta=[weighted_random([-.8,.4],[.04,.09]),weighted_random([.2,.2],[.04,.09])]
    ct=top_fingerprint()
    if c.online or c.raw_dir:
        author_checks(raw,meta,ct)
    N={k:[sum(a) for a in v] for k,v in s['table1_cohort_male_female_pairs'].items()}
    out=dict(group_counts_by_NC_MCI_AD=N, sum_in_Table1=sum(sum(v) for v in N.values()),
        test_S3=worksheet_summary(s['xlsx_summary']),toy_random_effects=meta,
        toy_cortical_surface=ct,
        sd_equal_group_size_ratio_using_ddof0_vs_1={n:rd(sqrt(n/(n-1))) for n in (3,5,20)})
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
