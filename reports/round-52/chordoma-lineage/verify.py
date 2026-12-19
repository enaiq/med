#!/usr/bin/env python3
"""Aggregate audit of chordoma source figures and tables. No row-level output."""
import argparse
import io
import json
import re
import subprocess
import warnings
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from openpyxl import load_workbook
from PIL import Image
from scipy import stats

HERE=Path(__file__).resolve().parent
warnings.filterwarnings('ignore',message='Unknown extension is not supported and will be removed')

def text(p,page=None,mode='-layout'):
    rr=[] if page is None else ['-f',str(page),'-l',str(page)]
    return subprocess.check_output(['pdftotext',mode,*rr,str(p),'-'],text=True)

def flat(s):
    return ' '.join(s.replace('ﬁ','fi').replace('ﬂ','fl').replace('−','-').split())

def rows(book,s):
    w=load_workbook(book,read_only=True,data_only=True)
    out=list((w.worksheets[s] if isinstance(s,int) else w[s]).values)
    w.close()
    return out

def zhang_fig(a,left,right,yshift=0):
    xs=np.rint(left+(np.arange(187)+.5)*(right-left)/187).astype(int)
    t=np.median(a[10:16,xs],axis=0)
    hi=t[:,0]>t[:,1]+28
    assert int(hi.sum())==94 and np.all(hi[:94]) and not np.any(hi[94:])
    out={}
    for key,y in [('female',52),('visual_loss',106),('oculomotor_paralysis',120),
                  ('headache',133),('prior_surgery',199),('transsphenoidal',213),('total_resection',226)]:
        q=np.median(a[y-1+yshift:y+2+yshift,xs],axis=0)
        if key=='female':c=q[:,0]>q[:,2]+18
        elif key=='oculomotor_paralysis':c=q[:,2]>q[:,0]+34
        elif key=='visual_loss':c=q[:,2]>q[:,0]+27
        elif key=='headache':c=q[:,1]>q[:,0]+35
        elif key=='total_resection':c=(q[:,0]>q[:,1]+30)&(q[:,0]<210)
        else:c=q[:,0]>q[:,1]+42
        out[key]=[int(sum(c&hi)),int(sum(c&~hi))]
    out['total_and_subtotal_resection']=[sum(out['total_resection']),187-sum(out['total_resection'])]
    return out

def zhang(c):
    p=c/'CD.pdf'; fs=flat(text(c/'CD-s21.pdf'))
    pg=flat(text(p,10,"-raw")); fig=flat(text(p,11))
    assert re.search(r'187 samples and records from 152',pg),pg[:120]
    assert 'including 120 primary and 67 recurrent' in pg
    assert (len(re.findall(r'Number at risk',fig))>=4 and '94 73 55 43' in fig and '93 78 67 54' in fig),fig[:160]
    assert '94 54 35 28' in fig and '93 69 55 41' in fig
    for pat in ('187 SBC patients','(N = 94)','(N = 93)','60 (29.4%) 30 (32.6%) 23 (26.1%)','127 (70.6%) 63 (67.4%) 71 (73.9%)'):
        assert pat in fs,pat
    a=np.asarray(Image.open(c/'CD-F6.jpg').convert('RGB'),dtype=np.int16)
    assert a.shape==(791,781,3)
    counts=zhang_fig(a,23,673)
    for left,right in ((22,672),(23,672),(23,673)):
        for y in (-1,0,1):
            assert zhang_fig(a,left,right,y)['total_resection']==[31,29]
    assert counts['visual_loss']==[36,36] and counts['oculomotor_paralysis']==[29,35]
    assert counts['prior_surgery']==[38,29] and counts['total_and_subtotal_resection']==[60,127]
    p_table={}
    for key,M,h,l in [('female',90,(46,49.5),(44,46.8)),('visual_loss',72,(36,38.7),(36,38.3)),('oculomotor_paralysis',64,(29,31.2),(35,37.2)),('headache',51,(27,29.),(24,25.5)),('prior_surgery',67,(38,40.9),(29,30.9)),('transsphenoidal',136,(64,68.8),(72,76.6))]:
        assert M==h[0]+l[0]
        assert round(100*h[0]/93,1)==h[1] and round(100*l[0]/94,1)==l[1]
        p_table[key]={'counts_hi_lo':[h[0],l[0]],'percent_hi_lo':[h[1],l[1]]}
    assert [n for n in range(188) if round(n/187*100,1)==29.4]==[55]
    return {'study_samples_and_unique_donors':[187,152],'sample_status_primary_and_recurrent':[120,67],
            'fig6b_OS_and_PFS_start_at_risk_each_high_low':[94,93],'at_risk_entries_exceed_full_donor_n_by':35,
            'figure6a_color_decoded_hi_and_lo':counts,'supp_table_11_named_subgroup_denominators':[94,93],
            'six_supp_table_11_rows_percentage_fit_denominators':[93,94],'six_supp_table_11_rows':p_table,
            'resection_total_subtotal_reconstructions':{'fig6a_color':counts['total_and_subtotal_resection'],
             'supp_table_11_overall_printed':[60,127],'supp_table_11_sum_across_groups':[53,134],
             'supp_table_11_overall_percentages_imply':[55,132]},
            'scRNA_project_separate_donors_and_samples':[6,12]}

def zhou(c):
    p=c/'HS.pdf'; body=flat(text(p,2))
    assert '187 tumor samples from 162 SBC patients' in body
    assert '1748 single-' in body and '155 small insertion-deletions' in body
    caption=flat(text(p,4))
    assert 'Primary tumor, n = 107' in caption and 'n = 36' in caption and 'n = 23' in caption
    book=c/'HS-clinical.xlsx'
    bb=rows(book,'Supplementary Data 1B');assert bb[0][0]=='Sample ID' and bb[0][12]=='CIN score'
    b={r[0]:r for r in bb[1:] if r[0] is not None}
    a={r[0]:r for r in rows(book,'Supplementary Data  1A')[1:] if r[0] is not None}
    assert len(b)==187 and len(a)==162
    nper=Counter(r[1] for r in b.values());assert set(nper)==set(a)
    nd=Counter(nper.values());assert nd=={1:139,2:21,3:2}
    assert Counter(r[7] for r in b.values())=={'clivus':122,'sellar':54,'craniocervical junction':11}
    assert Counter(r[6] for r in b.values())=={1:121,2:38,3:28}
    assert sum(r[7]=='Yes' for r in a.values())==85
    with ZipFile(c/'HS-src.zip') as zz:
        data=rows(io.BytesIO(zz.read('Source Data/Figure 1 Source Data.xlsx')),'Figure 1h')
    assert data[0][0]=='Figure 1h'
    assert re.findall(r'n\s*=\s*(\d+)',data[1][1])==['107','36','23']
    pp=data[2:]
    assert len(pp)==187 and {r[0] for r in pp}==set(b)
    assert all(r[1]==b[r[0]][6] and r[2]==b[r[0]][12] for r in pp)
    v=[[r[2] for r in pp if r[1]==i and isinstance(r[2],(float,int))] for i in (1,2,3)]
    assert list(map(len,v))==[106,35,22]
    scores=dict()
    for i,j in ((0,1),(0,2),(1,2)):
        t=stats.mannwhitneyu(v[i],v[j],method='asymptotic',alternative='two-sided',use_continuity=True)
        scores[f'{i+1}_vs_{j+1}']={'U':float(t.statistic),'P':float(t.pvalue)}
    assert round(scores['1_vs_2']['P'],4)==.0004 and round(scores['1_vs_3']['P'],4)==.0024
    cinG=Counter(r[13] for r in b.values() if r[6]==1 and r[12] is not None and r[14] is not None and r[16] is not None)
    assert cinG=={'CIN+':43,'CIN-':61}
    ma=rows(c/'HS-d1.xlsx','Supplementary Data 2A')
    hh=ma[0];assert (hh[5],hh[6],hh[7],hh[9],hh[12])==('Variant_Classification','Variant_Type','Reference_Allele','Tumor_Seq_Allele2','SBC_Sample_ID')
    ma=ma[1:];assert len(ma)==1935 and len({r[12] for r in ma})==95
    ty=Counter(r[6] for r in ma);known=Counter(r[6] for r in ma if r[5]!='Unknown')
    ll=Counter((len(str(r[7]).replace('-',''))>0,len(str(r[9]).replace('-',''))>0) for r in ma)
    assert ll=={(True,True):1728,(True,False):127,(False,True):80}
    assert all(len(r[7])==1 and len(r[9])==1 and r[7]!='-' and r[9]!='-' for r in ma if r[6]=='SNP')
    assert ty=={'SNP':1728,'DEL':127,'INS':80} and known=={'SNP':1698,'DEL':125,'INS':80}
    assert len({tuple(r[2:5]+r[7:10]+r[12:13]) for r in ma})==len(ma)
    return {'n_donors':len(a),'n_tissue_samples':len(b),'number_of_samples_per_donor':nd,
            'sample_locations':Counter(r[7] for r in b.values()),
            'figure1h_counts_in_caption_and_column_name':[107,36,23],
            'figure1h_numeric_CIN_count_by_stage':list(map(len,v)),
            'source_figure1h_to_clinical_sheet_id_type_score_exact_rows':187,
            'figure1h_reproduced_two_sided_Mann_Whitney':scores,
            'figure1g_primary_CIN_groups_with_OS_and_PFS':cinG,
            'mutation_samples_with_matched_blood':95,'published_SNV_indel_total':[1748,155,1903],
            'supplementary_2A_all_classification_variant_type':ty,'supplementary_2A_known_classification_variant_type':known}

def km(t,e):
    a=[];s=1.
    for x in sorted(set(t)):
        n=sum(tt>=x for tt in t); d=sum(tt==x and y for tt,y in zip(t,e))
        if d:s*=1-d/n
        a.append((x,s))
    return {'events':int(sum(e)), 'month_24':float([ss for tt,ss in a if tt<=24][-1]),
      'month_60':float([ss for tt,ss in a if tt<=60][-1]),
      'median':next((int(tt) for tt,ss in a if ss<=.5),None)}

def yin(c):
    p=c/'PRT.pdf';m=flat(text(p,mode='-raw'))
    assert 'median survival time was 43' in m
    assert '2016–2023' in m and 'until July 2023 for living patients' in m
    assert 'first evidence of local recurrence for PFS' in m
    z=rows(c/'PRT-clinical.xlsx','Clinicopathological information')
    assert z[0][3]=='Previous surgical treatment' and z[0][21]=='survival time'
    h=z[1:];assert len(h)==102 and len({r[0] for r in h})==102
    tm=[r[21] for r in h];e=[r[19]=='death' for r in h];es=[r[20]=='death' for r in h]
    os=km(tm,e); css=km(tm,es); rfs=km([r[16] for r in h],[r[15]=='yes' for r in h])
    assert (os['events'],css['events'],os['median'])==(37,35,84)
    assert [round(100*q,1) for q in (os['month_24'],os['month_60'],css['month_24'],css['month_60'])]==[90.2,55.4,92.0,56.5]
    assert min(tm)==1 and max(tm)==192 and np.median(tm)==43
    cutoff=(date(2023,7,31)-date(2016,1,1)).days
    exceed={(r[3],r[19]):0 for r in h}
    for r in h:
        if r[21]>92:exceed[r[3],r[19]]+=1
    assert exceed=={('no','alive'):7,('no','death'):1,('yes','alive'):1,('yes','death'):0},exceed
    y=rows(c/'PRT-immune.xlsx','LM22 (2)')
    old=rows(c/'LM22-original.xlsx','SuppTable1_GEP_Matrix')
    hh=y[0]; names=set(r[0] for r in y[1:])
    assert len(names)==547 and len(hh)==23
    old_h=next(r for r in old if r[2]=='Gene symbol')
    idx=[old_h.index(i) for i in hh[1:]]
    orig={r[2]:[r[i] for i in idx] for r in old if r[2] in names}
    assert set(orig)==names
    xx=np.asarray([orig[r[0]] for r in y[1:]],float)
    yy=np.asarray([r[1:23] for r in y[1:]],float)
    assert xx.shape==yy.shape==(547,22)
    diff=np.abs(xx-yy)
    rel=diff/np.abs(xx)
    assert np.max(rel)<1e-9
    return {'n':len(h),'location_counts_in_worksheet':Counter(r[2].strip() for r in h),
      'OS_KM':os,'CSS_KM':css,'local_recurrence_flag_KM_using_rec_time_column':rfs,
      'observation_times_min_median_max_months':[1,43,192],
      'max_days_from_2016_01_01_to_2023_07_31':cutoff,
      'survival_time_gt_conservative_92_month_bound_by_prior_surgery_and_vital_status':
        {k[0]+'_'+k[1]:v for k,v in exceed.items()},
      'no_prior_surgical_treatment_n':sum(r[3]=='no' for r in h),
      'supp_S4_matching_Nat_Methods_LM22_matrix':{'dimension':[547,22],
        'cells_within_1e_minus_9_relative':int(np.sum(rel<1e-9)),
        'max_abs_diff':float(np.max(diff)),'max_relative_diff':float(np.max(rel)),
        'patient_columns_in_supp_data_S4':0}}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=Path('cache'))
    p.add_argument('--out',type=Path,default=Path('results.json'))
    p.add_argument('--offline',action='store_true')
    a=p.parse_args()
    s=json.loads((HERE/'sources.json').read_text())['files']
    def load(z):
        n,b=z; q=a.cache/n
        if not q.exists():
            if a.offline: raise FileNotFoundError(q)
            q.parent.mkdir(parents=True,exist_ok=True)
            t=q.with_suffix(q.suffix+'.part')
            subprocess.run(['curl','-fLsS','--retry','2','--max-time','120',b['url'],'-o',str(t)],check=True)
            t.replace(q)
        assert sha256(q.read_bytes()).hexdigest()==b['sha256'],n
    with ThreadPoolExecutor(8) as pool: list(pool.map(load,[(k,v) for k,v in s.items() if v['core']]))
    out={'Zhang_Cell_Discovery':zhang(a.cache),'Zhou_Huashan_proteogenomic':zhou(a.cache),'Yin_102_chordoma':yin(a.cache)}
    a.out.write_text(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':
    main()
