#!/usr/bin/env python3
"""Primary-source CML lineage; never write or print sample-level records."""
from pathlib import Path
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
from collections import Counter,defaultdict
from hashlib import sha256
import argparse
import csv
import gzip
import json
import re
import subprocess

import numpy as np
from scipy import stats
from PIL import Image
import xlrd

BASE=Path(__file__).resolve().parent

def get(p,u,off):
    if p.exists():
        return
    if off:
        raise FileNotFoundError(p)
    p.parent.mkdir(parents=True,exist_ok=True)
    q=p.with_suffix(p.suffix+'.part')
    subprocess.run(['curl','-fLsS','--max-time','95','--retry','2',u,'-o',str(q)],check=True)
    q.replace(p)

def info(path,probe=(),full=False):
    d=defaultdict(list)
    values={}
    ids=set()
    with gzip.open(path,'rt',newline='') as f:
        it=csv.reader(f,delimiter='\t')
        for row in it:
            if row and row[0]=='!series_matrix_table_begin':
                break
            if row and row[0].startswith('!Sample_'):
                d[row[0][8:]].append(row[1:])
        if probe or full:
            assert next(it)[1:]==d['geo_accession'][0]
            for row in it:
                if not row or row[0]=='!series_matrix_table_end':
                    break
                ids.add(row[0])
                if row[0] in probe:
                    values[row[0]]=np.array([float(x) if x.lower() not in ('na','nan','null','') else np.nan
                                             for x in row[1:]])
            assert set(values)==set(probe)
    return d,values,ids

def platform(path):
    with gzip.open(path,'rt',newline='') as f:
        it=csv.reader(f,delimiter='\t')
        for row in it:
            if row and row[0]=='ID':
                k=row.index('Gene symbol')
                break
        return {r[0]:r[k] for r in it if len(r)>k and not r[0].startswith('!')}

def published(c):
    ji=' '.join(subprocess.check_output(['pdftotext','-layout',str(c/'jiang.pdf'),'-'],text=True).split())
    zh=' '.join(subprocess.check_output(['pdftotext','-raw',str(c/'zhou.pdf'),'-'],text=True).split()).replace('ﬁ','fi').replace('HG- U133','HG-U133')
    assert ji.count('GSE5550')>=6 and 'GSE55550' not in ji
    assert 'FOS 0.816 0.094 0.012' in ji and '0.677' in ji
    assert 'retained 91' in zh and '91 samples out of 121 samples' in zh
    assert 'Raw CEL files (Affymetrix HG-U133 Plus 2.0)' in zh
    assert 'NetAffx release 36' in zh
    assert 'CP (n = 42), AP (n = 17), BC (n = 28), BC -remission (n = 4)' in zh
    assert 'Cohen’s d = 1.41' in zh
    f=Image.open(c/'zhou-F2.jpg')
    return {'Jiang_PDF_GSE5550_mentions':ji.count('GSE5550'),
            'Jiang_table2_reported_FOS_AUC_SE_p_CI':[.816,.094,.012,.677,1.0],
            'Zhou_Figure2_publisher_px':list(f.size),
            'Zhou_Sec2_1_methods_reported_cel_platform':'Affymetrix HG-U133 Plus 2.0',
            'Zhou_text_reported_available_sample_n_Methods_and_Results':[119,121],
            'Zhou_Figure2A_CP_AP_BC_reported':[42,17,32],
            'Zhou_Figure2E_CP_AP_BC_remission_reported':[42,17,28,4]}

def blood(c):
    ann=platform(c/'GPL201.annot.gz')
    wanted={'MPO','FOS','CD36','AREG','FLT3','SGCB','S100A8'}
    k={p:g for p,g in ann.items() if g in wanted}
    assert len(k)==len(wanted) and set(k.values())==wanted
    d,v,_=info(c/'GSE5550.matrix.gz',k)
    assert len(d['title'][0])==17 and set(d['platform_id'][0])=={'GPL201'}
    valid=np.array(['normal' in x.lower() or 'healthy' in x.lower() for x in d['title'][0]])
    assert sum(valid)==8
    pub={'MPO':.958,'FOS':.816,'CD36':.917,'AREG':.819,'FLT3':1.0,'SGCB':1.0,'S100A8':.917}
    grid={i/144 for i in range(145)} # all rankings incl. .5 for each cross-class tie
    out={}
    for p,g in k.items():
        x=v[p]
        a,b=x[valid],x[~valid]
        test=stats.mannwhitneyu(a,b,method='asymptotic',use_continuity=False)
        alt=stats.mannwhitneyu(a,b,method='exact')
        pair=len(a)*len(b); u=max(float(test.statistic),pair-float(test.statistic))
        out[g]={'probe':p,'pair_win_or_tie_halfcredit_count':u,'total_case_control_pairs':pair,
            'area':u/pair,'printed_area':pub[g],'direction_in_group':'ControlHigher' if test.statistic>pair/2 else 'CMLHigher',
            'p_two_sided_normal_no_continuity':float(test.pvalue),'p_two_sided_exact':float(alt.pvalue),
            'matches_printed_area_to_three_dp':round(u/pair,3)==pub[g]}
    assert sum(x['matches_printed_area_to_three_dp'] for x in out.values())==6
    assert out['FOS']['pair_win_or_tie_halfcredit_count']==62 and not any(abs(a-.816)<.0005 for a in grid)
    x=out['FOS']['area']
    return {'n_Control_CML':[8,9],'GSE5550_probe_results':out,'FOS_reproduced_AUC':x,
        'FOS_95_boundary_with_printed_SE_0_094':[float(x-stats.norm.ppf(.975)*.094),min(1.,float(x+stats.norm.ppf(.975)*.094))],
        'FOS_AUC_nearest_attainable_bracketing_printed_value':[max(q for q in grid if q<.816),min(q for q in grid if q>.816)]}

def cohort(c):
    tab=xlrd.open_workbook(c/'GSE4170-clinical.xls').sheet_by_name('clinical')
    assert tab.row_values(0)==['GEO accession','source','Sample','type','blast count','Center code','imatinib analysis']
    dd={}
    other=[]
    for i in range(1,tab.nrows):
        row=tab.row_values(i)
        if re.fullmatch(r'GSM\d+',str(row[0]),re.I):
            key=row[0].upper()
            assert key not in dd
            dd[key]=row
        else:
            other.append(row)
    assert len(dd)==119 and sum(not any(row) for row in other)==1 and len(other)==2
    assert any('Center code == 5 not used' in str(r[5]) for r in other)
    ros=platform(c/'GPL2029.annot.gz')
    aff=platform(c/'GPL570.annot.gz')
    probes=[p for p,g in ros.items() if g=='CDH2']
    assert probes==['10012666614']
    z,v,ids=info(c/'GSE4170.matrix.gz',probes,full=True)
    assert set(z['platform_id'][0])=={'GPL2029'}
    assert set(z['channel_count'][0])=={'2'}
    assert set(z['source_name_ch1'][0])=={'CP Pool'}
    assert set(z['supplementary_file'][0])=={'NONE'}
    assert set(z['geo_accession'][0])==set(dd)
    assert not ids&set(aff)
    listing=(c/'GSE4170-suppl-index.html').read_text()
    assert 'GSE4170_clinical_data.xls' in listing and not re.search(r'\.(CEL|tar)(?:\.gz)?[">]',listing,re.I)
    rows=[dd[g] for g in z['geo_accession'][0]]
    vals=v[probes[0]]
    stage=np.array([row[3] for row in rows])
    center=np.array([row[5] for row in rows])
    blast=np.array([float(row[4]) if row[4] not in ('','NaN') else np.nan for row in rows])
    n=center!=5
    status=Counter(stage[n])
    assert status['chronic']==42 and status['accelerated phase']==9 and status['ap-cyto']==8
    assert status['blast crisis']==28 and status['blast crisis remission']==4
    assert Counter(stage[~n])=={'chronic':15,'blast crisis':5}
    stem=np.array([row[6] for row in rows])
    assert np.all(stem[(~n)&(stage=='chronic')]==1)
    pd={'valid_sheet_accessions':len(dd),'sheet_rows_including_header_blank_explanatory':tab.nrows,
        'sheet_body_rows_including_footnotes':tab.nrows-1,'nondata_sheet_body_rows':len(other),
        'geo_platform_counts':Counter(z['platform_id'][0]),'geo_two_channel_count':len(z['channel_count'][0]),
        'reference_channel_1':z['source_name_ch1'][0][0],'num_array_CEL_supplement_uri':0,
        'geo_series_matrix_rows':len(ids),'direct_GPL570_probe_id_matches':len(ids&set(aff)),
        'GEO_all_diagnosis_counts':Counter(stage),'excluding_center5_diagnoses':status,
        'center5_diagnoses':Counter(stage[~n]),'center5_chronic_imatinib_analysis_count':int(sum(stem[(~n)&(stage=='chronic')]))}
    raw={}
    with gzip.open(c/'GSE4170-family.soft.gz','rt',newline='') as f:
        gsm=None
        for line in f:
            if line.startswith('^SAMPLE = '):
                gsm=line.split(' = ')[1].strip()
            if gsm and line.startswith(probes[0]+'\t'):
                q=line.rstrip('\r\n').split('\t')
                raw[gsm]=[float(x) if x.lower() not in ('na','nan','null','') else np.nan for x in q[1:]]
    assert len(raw)==119
    direct=np.array([raw[g][0] for g in z['geo_accession'][0]])
    assert np.array_equal(direct,vals,equal_nan=True)
    pd['CDH2_GPL2029_direct_family_VALUE_matches']=len(raw)
    ap=np.isin(stage,['accelerated phase','ap-cyto'])&n
    cp=(stage=='chronic')&n
    bc=(stage=='blast crisis')&n
    rem=(stage=='blast crisis remission')&n
    def dist(g):
        a=vals[g&np.isfinite(vals)]
        return {'n':len(a),'mean':float(np.mean(a)),'median':float(np.median(a))}
    def fx(s,t):
        a,b=vals[s],vals[t]
        sd=np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/(len(a)+len(b)-2))
        return {'n':[len(a),len(b)],'difference':float(a.mean()-b.mean()),
                'Cohens_d':float((a.mean()-b.mean())/sd),
                'two_sided_equal_variance_t_p':float(stats.ttest_ind(a,b,equal_var=True).pvalue)}
    variants={}
    for scenario,k in (('active_BC',bc),('active_BC_and_remission',bc|rem)):
        mask=(cp|ap|k)&np.isfinite(blast)&np.isfinite(vals)
        sp=stats.spearmanr(blast[mask],vals[mask])
        variants[scenario]={'BC_vs_CP':fx(k,cp),'BC_vs_AP':fx(k,ap),'Spearman_blast_r':float(sp.statistic),
                            'Spearman_p':float(sp.pvalue),'Spearman_n':int(sum(mask))}
    pd['CDH2_public_log_ratio_probe']=probes[0]
    pd['CDH2_summaries_per_state']={x:dist(g) for x,g in [('CP',cp),('AP',ap),('BC',bc),('BC_remission',rem)]}
    pd['CDH2_reference_scenarios']=variants
    return pd

def comparator(c):
    ds,va,_=info(c/'GSE47927.matrix.gz',['7970737'])
    assert platform(c/'GPL6244.annot.gz')['7970737']=='FLT3'
    groups=defaultdict(list)
    for t,v in zip(ds['title'][0],va['7970737'],strict=True):
        if t.startswith('HSC_'):
            g=t.split('_',1)[1].split(',')[0]
            groups[g].append(float(v))
    assert {k:len(v) for k,v in groups.items()}=={'normal':3,'CP-CML':6,'AP-CML':4,'BC-CML':2}
    cc,_,_=info(c/'GSE43754.matrix.gz')
    assert all(re.search(r'\.CEL\.gz$',x,re.I) for x in cc['supplementary_file'][0])
    stem=Counter(re.sub(r', biological replicate [0-9]+','',t,re.I) for t in cc['title'][0])
    assert sorted(stem.values())==[5,5,5,5]
    with gzip.open(c/'GSE100026-rpkm.txt.gz','rt') as f:
        table={r['Gene']:r for r in csv.DictReader(f,delimiter='\t') if r['Gene'] in ('CDH2','FLT3')}
    ind={}
    for name,r in table.items():
        a=[float(r[x]) for x in r if x.startswith('CML-CP')]
        b=[float(r[x]) for x in r if x.startswith('CML-BC')]
        assert len(a)==len(b)==5
        ind[name]={'CP_and_BC_n':[len(a),len(b)],'CP_BC_RPKM_median':[float(np.median(a)),float(np.median(b))],
                   'exploratory_tie_corrected_rank_p':float(stats.mannwhitneyu(a,b,method='asymptotic').pvalue)}
    return {'GSE47927_array_total':len(ds['title'][0]),'GSE47927_HSC_group_medians':{
      k:{'n':len(v),'median':float(np.median(v))} for k,v in groups.items()},
      'GSE43754_true_CEL_arrays':len(cc['title'][0]),'GSE43754_cells_labels':stem,
      'GSE100026_reference_RNA_seq':ind}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=Path('cache'))
    p.add_argument('--out',type=Path,default=Path('results.json'))
    p.add_argument('--offline',action='store_true')
    a=p.parse_args()
    sources=json.loads((BASE/'sources.json').read_text())['files']
    def acquire(z):
        n,x=z; q=a.cache/n
        get(q,x['url'],a.offline)
        assert sha256(q.read_bytes()).hexdigest()==x['sha256'],n+' has changed'
    with ThreadPoolExecutor(12) as pool:list(pool.map(acquire,sources.items()))
    result={'published_checks':published(a.cache),'domestic_ROC_GSE5550_reconstruction':blood(a.cache),
            'GSE4170_source_CDH2_phase':cohort(a.cache),'other_source_comparators':comparator(a.cache)}
    a.out.write_text(json.dumps(result,indent=2,ensure_ascii=False,sort_keys=True)+'\n')
if __name__=='__main__':
    main()
