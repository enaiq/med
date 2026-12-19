#!/usr/bin/env python3
"""Reproducible aggregate audit of Shi et al. MTC time-to-event figures and Supplementary Table S7."""
import argparse
from functools import lru_cache
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import re
import urllib.request
import xml.etree.ElementTree as ET

import fitz
import numpy as np
import openpyxl
from PIL import Image
from scipy.stats import chi2,chi2_contingency,fisher_exact,ttest_ind

HERE=Path(__file__).resolve().parent
GRID=[2,6,12,24,48,72,96,133]
TIMES=[11.5,23.5,35.5,47.5,59.5,71.5,95.5,119.5]


def inputs(cache,offline):
    cache.mkdir(parents=True,exist_ok=True)
    out={}
    for tag,q in json.loads((HERE/'sources.json').read_text())['replay'].items():
        p=cache/q['file']
        if not p.exists():
            if offline:
                raise FileNotFoundError(p)
            t=p.with_suffix(p.suffix+'.part')
            req=urllib.request.Request(q['url'],headers={'User-Agent':'MedAggregateAudit/1.0'})
            with urllib.request.urlopen(req,timeout=90) as r,t.open('wb') as w:
                while b:=r.read(2**20):
                    w.write(b)
            t.replace(p)
        with p.open('rb') as f:
            h=hashlib.file_digest(f,'sha256').hexdigest()
        if h!=q['sha256']:
            raise ValueError(f'Changed source: {p.name}: {h}')
        out[tag]=p
    return out


def verify_prose(inp):
    x=ET.parse(inp['xml'])
    s=' '.join(' '.join(''.join(z.itertext()).split()) for z in x.iter('p'))
    assert 'SRFS was defined as the time from initial surgery to first occurrence of structural disease' in s
    assert 'TNC: P = 0.0011; TNXB: P = 0.0036' in s
    assert 'Among the 27 patients in this TMA overlapping with the present study cohort' in s
    assert any(el.attrib.get('pub-id-type')=='doi' and el.text=='10.1038/s41421-022-00479-y' for el in x.iter('article-id'))
    return {'SRFS_original_t0':'initial surgery','SRFS_original_event':'first structural disease',
            'TMA_overlap_explicitly_disclosed_n':27}


def sheet(f):
    return list(openpyxl.load_workbook(f,read_only=True,data_only=True).active.values)


def data(inp):
    s=sheet(inp['s1']); h=s[1]
    r=[dict(zip(h,q)) for q in s[2:] if q[0]]
    ident=[q['Patient ID'] for q in r]
    assert len(ident)==len(set(ident))==102
    qnum=lambda key:np.array([q[key] for q in r])
    Q='Duration from initial surgery to first structural recurrence'
    duration=qnum(Q)
    t0=lambda x:float(x) if isinstance(x,(int,float)) or (isinstance(x,str) and x.strip().isdigit()) else np.nan
    T=np.array([t0(q) for q in duration])
    E=qnum('SR/SPD')=='Yes'
    V=np.isfinite(T)
    s10=sheet(inp['s10'])
    ids=s10[1]
    loc=[ids.index(i) for i in ident]
    assert len(set(loc))==len(ident)
    A={}
    for biomarker in ['TNC','TNXB']:
        match,=[a for a in s10[2:] if a[2]==biomarker]
        a=np.array([float(match[i]) for i in loc])
        assert np.isfinite(a).all() and not np.any(a==np.median(a))
        A[biomarker]=a
    types=qnum('Proteomic subtype')
    drv=qnum('Driver mutation')
    specs=qnum('Driver mutation (specific)')
    genetic=np.array(['M918T' if '918T' in str(k).upper() else ('RET_other' if 'RET' in str(j) else 'RET_wt')
                      for k,j in zip(specs,drv)])
    assert int(E.sum())==25 and int(V.sum())==93 and int((E&V).sum())==16
    assert [int(np.sum(types==k)) for k in ('Metabolic','Basal','Mesenchymal')]==[33,36,33]
    scope={'total':len(T),'event_labels':int(E.sum()),'non_event_labels':int((~E).sum()),
           'usable_times':int(V.sum()),'usable_event_times':int((V&E).sum()),
           'unavailable_times_among_event_labels':int((~V&E).sum()),
           'unavailable_times_among_other_labels':int((~V&~E).sum()),
           'usable_times_encoded_as_text':sum(isinstance(z,str) and math.isfinite(t0(z)) for z in duration),
           'S1_to_S10_exact_key_matches':len(loc)}
    return T,E,V,types,genetic,A,r,scope


def lr2(t,e,g,kind='mantel_cox',censor_first=False):
    g=np.asarray(g,bool)
    S=1.;U=0.;V=0.;expect=0.
    for q in np.unique(t[e]):
        risk=(t>=q)&~((t==q)&~e) if censor_first else (t>=q)
        failed=(t==q)&e
        n=int(risk.sum());d=int(failed.sum());m=int((risk&g).sum())
        w={'mantel_cox':1.,'gehan_breslow':n,'tarone_ware':math.sqrt(n),'FH_late_0_1':1-S}[kind]
        expect+=d*m/n
        U+=w*(int((g&failed).sum())-d*m/n)
        if n>1:
            V+=w*w*d*(n-d)*m*(n-m)/(n*n*(n-1))
        S*=1-d/n
    return {'P':float(chi2.sf(U*U/V,1)), 'U':U, 'variance':V,'expected_high_events_unweighted':expect}


def km(t,e,at):
    a=1.
    for m in np.unique(t[e&(t<=at)]):
        a*=1-int(((t==m)&e).sum())/int((t>=m).sum())
    return a


def compare(t,e,v,hi,lo):
    mask=hi|lo
    take=mask&v
    z=lr2(t[take],e[take],hi[take])
    c={}
    for label,k in [('first',hi),('second',lo)]:
        c[label]={'n_enrolled':int(k.sum()),'events_recorded':int((k&e).sum()),
                  'n_with_time':int((k&v).sum()),'events_with_time':int((k&v&e).sum()),
                  'events_without_time':int((k&~v&e).sum()),
                  'KM_end_with_usable_time':km(t[k&v],e[k&v],math.inf)}
    records=[]
    for p,q in itertools.product(GRID,repeat=2):
        w=np.where(v,t,np.where(hi,p,q))
        z2=lr2(w[mask],e[mask],hi[mask])
        records.append((z2['P'],p,q,z2['U']))
    summarize=lambda q:{'P':q[0],'month_filled_first_group':q[1],'month_filled_second_group':q[2],
                        'high_group_O_minus_E':q[3]}
    return {'groups':c,'logrank_usable_times':z,
            'hypothetical_missing_time_grid':{'months':GRID,'cases':len(records),
               'min':summarize(min(records)),'max':summarize(max(records)),
               'number_P_gt_05':sum(x[0]>.05 for x in records),
               'number_first_group_O_less_than_E':sum(x[3]<0 for x in records)}}


def rounded_month_order(t,e,g):
    # Enumerate all ordered partitions of the four exit-count types within a displayed month.
    # Independent rectangular score/information bounds need not be jointly attainable.
    ulo=uhi=vlo=vhi=0.
    for month in np.unique(t[e]):
        tbin=(t==month);risk=t>=month;n0=int(risk.sum());h0=int((risk&g).sum())
        orig=tuple(int((tbin&(e==is_failure)&(g==is_high)).sum())
                   for is_failure,is_high in ((True,True),(True,False),(False,True),(False,False)))
        @lru_cache(None)
        def score(left):
            if not any(left):
                return (0.,0.,0.,0.)
            n=n0-sum(orig)+sum(left);h=h0-orig[0]-orig[2]+left[0]+left[2]
            res=[]
            for block in itertools.product(*(range(k+1) for k in left)):
                if not any(block):
                    continue
                d=block[0]+block[1]
                u=block[0]-d*h/n
                z=d*(n-d)*h*(n-h)/(n*n*(n-1)) if n>1 else 0.
                r=score(tuple(a-b for a,b in zip(left,block)))
                res.append((u+r[0],u+r[1],z+r[2],z+r[3]))
            return min(a[0] for a in res),max(a[1] for a in res),min(a[2] for a in res),max(a[3] for a in res)
        a,b,c,d=score(orig);ulo+=a;uhi+=b;vlo+=c;vhi+=d
    mi=ulo if ulo>0 else -uhi if uhi<0 else 0.
    ma=max(abs(ulo),abs(uhi))
    return {'U_bounds':[ulo,uhi],'V_bounds':[vlo,vhi],
            'P_bounds':[float(chi2.sf(ma*ma/vlo,1)),float(chi2.sf(mi*mi/vhi,1))]}


def raster(inp,t,e,v,a):
    with fitz.open(inp['pdf']) as d:
        item,=[q for q in d[10].get_images(full=True) if tuple(q[2:4])==(1975,2455)]
        im=d.extract_image(item[0])['image']
    q=np.asarray(Image.open(io.BytesIO(im)).convert('RGB')).astype(int)
    red,green,blue=q[:,:,0],q[:,:,1],q[:,:,2]
    choice=[(red>170)&(red-green>65)&(blue<90),
            (blue>70)&(blue-red>55)&(blue-green>55)]
    out={}
    for name,orig,last in [('TNC',158.5,617.5),('TNXB',767.5,1226.5)]:
        for high,color in zip((True,False),choice):
            take=v&((a[name]>np.median(a[name]))==high)
            yy=[]
            for m in TIMES:
                X=round(orig+(last-orig)*m/144)
                yx=np.where(color[1369:1593,X-1:X+2])[0]
                assert len(yx)>0
                y=float(np.median(yx))+1369
                obs=(1750.5-y)/(1750.5-1376.5)
                est=km(t[take],e[take],m)
                yy.append({'month':m,'raster':obs,'KM_S1_S10':est,'raster_minus_KM':obs-est})
            k=max(abs(f['raster_minus_KM']) for f in yy)
            assert k<.011
            out[name+'_'+('high' if high else 'low')]={'points':yy,'max_abs_raster_difference':k}
    return out


def s7(inp,rows):
    p=sheet(inp['s7'])
    groups=('Metabolic','Basal','Mesenchymal')
    printed={k:[p[i][j] for j in [3,5,7,9]] for k,i in [('No',23),('Yes',24)]}
    assert [p[23][1],p[24][1]]==['No','Yes']
    actual={}
    for q in ('No','Yes'):
        z=[sum(r['Extrathyroidal invasion']==q and r['Proteomic subtype']==g for r in rows) for g in groups]
        actual[q]=[sum(z),*z]
        assert printed[q][1]==printed[q][3]
        assert int(printed[q][0].split('(')[0])==sum(z)
        assert int(printed[q][3].split('(')[0])!=z[2]
    controls={}
    for name,k,test in [('stage_IV','TNM stage',lambda x:x=='IV'),('BcR_or_BcPD','BcR/BcPD',lambda x:x=='Yes')]:
        def a(g):
            return [sum(test(r[k])==j and r['Proteomic subtype']==g for r in rows) for j in (True,False)]
        for other in ('Basal','Metabolic'):
            m=[a('Mesenchymal'),a(other)]
            controls[name+'_Mesenchymal_vs_'+other]={'n_matrix':m,'Pearson_P':float(chi2_contingency(m,correction=False).pvalue)}
    assert list(round(y['Pearson_P'],3) for y in controls.values())==[.005,.026,.035,.046]
    return {'row_24_no_row_25_yes_columns':['Total',*groups],'published':printed,'S1_aggregate':actual,
            'Fig3j_correct_Other_rows_controls':controls}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=HERE/'source_cache')
    p.add_argument('--offline',action='store_true')
    args=p.parse_args()
    inp=inputs(args.cache,args.offline)
    st=verify_prose(inp)
    t,e,v,sub,gen,a,rows,scope=data(inp)
    Cfo={'Fig2d_RET_M918T_vs_other_RET':(gen=='M918T',gen=='RET_other'),
         'Fig3k_Mesenchymal_vs_Basal':(sub=='Mesenchymal',sub=='Basal'),
         'Fig6d_TNC_high_vs_low':(a['TNC']>np.median(a['TNC']),a['TNC']<np.median(a['TNC'])),
         'Fig6d_TNXB_high_vs_low':(a['TNXB']>np.median(a['TNXB']),a['TNXB']<np.median(a['TNXB']))}
    vals={k:compare(t,e,v,*groups) for k,groups in Cfo.items()}
    for k, x in zip(Cfo,(.010,.005,.0011,.0036)):
        vals[k]['printed_P']=x
    assert [round(z['logrank_usable_times']['P'],m) for z,m in zip(vals.values(),(3,3,4,6))]==[.010,.005,.0011,.000217]
    g=Cfo['Fig6d_TNXB_high_vs_low'][0]
    q=vals['Fig6d_TNXB_high_vs_low']
    q['conditional_month_tie_ordering']=rounded_month_order(t[v],e[v],g[v])
    assert .0002<=q['conditional_month_tie_ordering']['P_bounds'][0] and q['conditional_month_tie_ordering']['P_bounds'][1]<.00025
    q['alternative_weight_controls']={h:lr2(t[v],e[v],g[v],h)['P'] for h in ('gehan_breslow','tarone_ware','FH_late_0_1')}
    q['alternative_within_93_median_controls']={
       'strict_greater':lr2(t[v],e[v],a['TNXB'][v]>np.median(a['TNXB'][v]))['P'],
       'greater_or_equal':lr2(t[v],e[v],a['TNXB'][v]>=np.median(a['TNXB'][v]))['P']}
    q['event_time_availability_fisher_descriptive_P']=float(fisher_exact([[3,15],[6,1]]).pvalue)
    look=np.array([r['Metastatic LN Counts'] for r in rows])
    fig2controls={f'{g1}_vs_{g2}':{'LN_t_test':float(ttest_ind(look[gen==g1],look[gen==g2],equal_var=True).pvalue),
              'TNM_III_IV_Fisher':float(fisher_exact([[sum((gen==g)&f) for f in [x,~x]] for g in [g1,g2]]).pvalue)}
              for g1,g2 in [('M918T','RET_other'),('M918T','RET_wt')]
              for x in [np.array([r['TNM stage'] in ('III','IV') for r in rows])]}
    out={'publication':st,'time_scope':scope,'time_to_event_comparisons':vals,
         'Fig6d_raster_calibration':raster(inp,t,e,v,a),'Table_S7':s7(inp,rows),'Fig2c_e_controls':fig2controls}
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=='__main__':
    main()
