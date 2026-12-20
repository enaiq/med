#!/usr/bin/env python3
"""Published cHCC–CCA aggregate audit, including native ROC/calibration plots."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from math import erfc, sqrt
from pathlib import Path
import re
import subprocess
import unicodedata

import fitz
from lxml import html
import numpy as np
from scipy.ndimage import distance_transform_edt
from scipy.stats import chi2_contingency

HERE=Path(__file__).resolve().parent
S=json.loads((HERE/'sources.json').read_text(encoding='utf-8'))['sources']


def get(x,d,allow):
    p=d/x['file']
    if allow and not p.exists():
        subprocess.run(['curl','-fLsS','--max-time','80','--retry','2',x['download'],'-o',str(p)],check=True)
    b=p.read_bytes()
    assert len(b)==x['bytes'] and sha256(b).hexdigest()==x['sha256'],x['id']
    return x['id'],b


def data_pdf(b):
    assert b.startswith(b'%PDF-')
    return fitz.open(stream=b,filetype='pdf')


def cc(s):
    return unicodedata.normalize('NFKC',s).replace('\xad','').translate(dict.fromkeys(map(ord,'‐‑⁃–—−'),'-'))


def compact(s):
    return ' '.join(cc(s).split())


def dense(s):
    return re.sub(r'\s+','',cc(s))


def require(s,vals):
    assert all(t in s for t in vals), [t for t in vals if t not in s]


def re_groups(p,s):
    m=re.search(p,s)
    assert m,p
    return m.groups()


def coef_tests(p):
    def get_col(key,nextone):
        seg=p.split(key,1)[1].split(nextone,1)[0]
        return [float(x) for x in re.findall(r'[-]?\d+\.\d+',seg)]
    b=get_col('b值','标准误')
    se=get_col('标准误','Wald值')
    w=get_col('Wald值','风险比')
    pp=get_col('P值','图1')
    assert len(b)==len(se)==len(w)==len(pp)==7
    assert b[5]==.317 and se[5]==.111 and w[5]==8.156 and pp[5]==.015
    labs=('lesion_size','T','N','M','surgery','differentiation','chemo')
    q=[]
    for name,bb,ss,ww,ps in zip(labs,b,se,w,pp):
        rs=erfc(abs(bb/ss)/sqrt(2))
        ws=erfc(sqrt(ww/2)) # 1 df
        q.append(dict(term=name,b=bb,se=ss,wald_print=ww,p_print=ps,wald_b_se=round((bb/ss)**2,9),
                      p_b_se=round(rs,12),p_print_wald_recalc=round(ws,12),
                      p_rounded_matches=round(ws,3)==ps))
    assert [l['term'] for l in q if not l['p_rounded_matches']]==['N','differentiation']
    return q


def native(doc,n,which):
    p=doc[n]
    meta=p.get_image_info(xrefs=True)[which]
    pm=fitz.Pixmap(doc,meta['xref'])
    if pm.colorspace.n!=3:
        pm=fitz.Pixmap(fitz.csRGB,pm)
    a=np.frombuffer(pm.samples,np.uint8).reshape(pm.height,pm.width,pm.n).astype(np.int16)
    return a,dict(xref=meta['xref'],source_pixel_wh=[pm.width,pm.height],
                  bbox_pdf_pt=[round(q,5) for q in meta['bbox']],
                  native_rgb_uint8_sha256=sha256(pm.samples).hexdigest())


def ticks(line,lo,hi):
    hits=np.flatnonzero(line[lo:hi])+lo
    spl=np.split(hits,np.flatnonzero(np.diff(hits)>1)+1)
    mid=[float((z[0]+z[-1])/2) for z in spl if len(z)>=3]
    assert len(mid)==5,mid
    assert max(abs(np.diff(mid)-np.mean(np.diff(mid))))<2
    return mid


def monotone_band(f,lo_sel,margin,scale,xs):
    """Bound area for a monotone ROC using known color columns, ±margin vertical pixels.
    Discrete left/right rectangle integrals of monotone order envelopes.
    """
    z=np.clip(f,0,1)
    lb=np.maximum.accumulate(np.where(lo_sel,np.clip(z-margin/scale,0,1),0))
    ub=np.minimum.accumulate(np.where(lo_sel,np.clip(z+margin/scale,0,1),1)[::-1])[::-1]
    assert np.all(lb<=ub+1e-9)
    xx=np.r_[0.,xs,1.]
    l=np.r_[0.,lb,lb[-1]]
    h=np.r_[ub[0],ub,1.]
    return [round(float(np.dot(np.diff(xx),l[:-1])),6),round(float(np.dot(np.diff(xx),h[1:])),6)]


def aucs(a):
    assert a.shape==(1906,3542,3)
    dark=a.max(2)<100
    start=[(738,276,(319,1670),(25,720)),(738,2120,(2180,3518),(25,720)),
           (1708,276,(319,1670),(993,1691)),(1708,2120,(2180,3518),(993,1691))]
    known=[(.830,.861,.881),(.668,.699,.747),(.798,.813,.844),(.719,.760,.796)]
    palette=np.array([[209,69,44],[25,126,194],[247,147,44]])
    out={}
    for panel,(line_y,line_x,xspan,yspan),printed in zip('ABCD',start,known):
        xt,yt=ticks(dark[line_y],*xspan),ticks(dark[:,line_x],*yspan)
        l,r=xt[0],xt[-1]
        top,base=yt[0],yt[-1]
        xs=np.arange(round(l)+1,round(r))
        ys=np.arange(round(top)-8,round(base)+8)
        f=(xs-l)/(r-l)
        img=a[np.ix_(ys,xs)]
        curve=dict(xtick_px=xt,ytick_px=yt,printed=list(printed),by_rgb_tolerance={})
        # The legend is below this line. Explicit axis ticks define coordinates.
        domain=(ys[:,None]<(base-f*(base-top)+24)[None,:])
        for threshold in (8,18,28,38):
            lines=[]
            for year,col in zip((1,3,5),palette):
                mask=(np.max(np.abs(img-col),axis=2)<=threshold)&domain
                centers=np.array([np.median(ys[z]) if z.any() else np.nan for z in mask.T])
                valid=np.isfinite(centers)
                tpr=(base-centers)/(base-top)
                approximate=np.trapezoid(np.r_[max(0.,min(1.,tpr[valid][0])),tpr[valid],1.],
                               np.r_[0.,f[valid],1.])
                entry=dict(year=year,auc=round(float(approximate),6),visible_cols=int(valid.sum()),
                           total_cols=len(valid),routine_color_rgb=col.tolist(),
                           largest_spacing_cols=int(np.diff(np.r_[0,np.flatnonzero(valid),len(valid)-1]).max()))
                if year in (3,5) and panel in 'BD' and threshold==18:
                    entry['monotone_area_bound_pm6_y_pixels']=monotone_band(tpr,valid,6,base-top,f)
                lines.append((entry,valid,centers))
            common=lines[1][1]&lines[2][1]
            a3,a5=lines[1][2][common],lines[2][2][common]
            curve['by_rgb_tolerance'][str(threshold)]=dict(curves=[q[0] for q in lines],
                 common_3y_5y_cols=int(common.sum()),blue_above_orange_cols=int(np.sum(a3<a5)),
                 orange_above_blue_cols=int(np.sum(a3>a5)),tied=int(np.sum(a3==a5)))
        out[panel]=curve
    for panel in 'BD':
        z=out[panel]
        k=z['by_rgb_tolerance']['18']
        b,o=k['curves'][1:]
        assert z['printed'][1] < z['printed'][2]
        assert b['auc'] > o['auc'] + .02
        assert b['monotone_area_bound_pm6_y_pixels'][0] > o['monotone_area_bound_pm6_y_pixels'][1]
        assert k['blue_above_orange_cols'] > k['common_3y_5y_cols']*.9
    return out


def align_colors(a,b,prepared_a,prepared_b,offset=3):
    colors=list(a)
    weights=sum(a[k].sum()+b[k].sum() for k in colors)
    best=max((sum(2*(a[c]&np.roll(b[c],(i,j),(0,1))).sum() for c in colors)/weights,i,j)
             for i in range(-offset,offset+1) for j in range(-offset,offset+1))
    v,i,j=best
    out=dict(common_shift_dy_dx=[i,j],weighted_dice=round(float(v),6),by_color={})
    for k in colors:
        bc=np.roll(b[k],(i,j),(0,1))
        da=np.roll(prepared_b[k],(i,j),(0,1))[a[k]]
        db=prepared_a[k][bc]
        near=np.r_[da,db]
        v=2*(a[k]&bc).sum()/(a[k].sum()+bc.sum())
        out['by_color'][k]=dict(dice=round(float(v),6),pixels=[int(a[k].sum()),int(b[k].sum())],
                nearest_p95_px=round(float(np.percentile(near,95)),4),
                within_two_px=round(float(np.mean(near<=2)),6))
    return out


def calibration(a):
    from itertools import combinations
    assert a.shape==(2623,3993,3)
    dark=a.max(axis=2)<120
    anchors={r+str(k):(left,top) for r,top in zip('ABCD',[16,678,1341,2001])
                       for k,left in zip((1,3,5),[176,1522,2870])}
    parts={}
    out=dict(crops_xyxy={},selected={},all_pair_compact=[])
    palette=dict(red=([190,98,83],30),blue=([13,117,188],35))
    for k,(l,t) in anchors.items():
        t=t-8+int(np.argmax(dark[t-8:t+9,l+15:l+1090].sum(axis=1)))
        l=l-5+int(np.argmax(dark[t+25:t+412,l-5:l+6].sum(axis=0)))
        # Exclude frame, axes and rug row; retain only colored aggregate geometry.
        box=(l+10,t+12,l+1105,t+426)
        x0,y0,x1,y1=box
        out['crops_xyxy'][k]=list(box)
        img=a[y0:y1,x0:x1]
        parts[k]={f:np.max(np.abs(img-col),axis=2)<tol for f,(col,tol) in palette.items()}
    pre={k:{c:distance_transform_edt(~a) for c,a in masks.items()} for k,masks in parts.items()}
    pairs=(('A3','A5'),('B1','B3'),('A1','A3'),('B3','B5'),('A3','C3'),('D3','D5'))
    for p,q in combinations(parts,2):
        z=align_colors(parts[p],parts[q],pre[p],pre[q])
        tag=p+'__'+q
        if (p,q) in pairs:out['selected'][tag]=z
        out['all_pair_compact'].append([tag,z['weighted_dice'],*[z['by_color'][c]['within_two_px'] for c in palette]])
    chosen=[x[0] for x in out['all_pair_compact'] if min(x[2:])>.99]
    assert chosen==['A3__A5','B1__B3'],chosen
    out['all_pairs_above_two_color_99pct']=chosen
    out['other_pair_maximum_of_min_two_colors_2px']=max(min(x[2:]) for x in out['all_pair_compact'] if x[0] not in chosen)
    trans={c:np.roll(a,(2,-3),(0,1)) for c,a in parts['A3'].items()}
    trans_pre={c:distance_transform_edt(~a) for c,a in trans.items()}
    out['translation_control']=align_colors(parts['A3'],trans,pre['A3'],trans_pre)
    z=out['translation_control']
    assert z['weighted_dice']==1 and z['common_shift_dy_dx']==[-2,3]
    return out


def study208(doc):
    p=[cc(q.get_text()) for q in doc]
    require(dense(p[0]),['男150例,女58例','0.830、0.861、0.887','208例CHC'])
    require(compact(p[1]),['0.830, 0.861, 0.881'])
    require(dense(p[2]),['男150例,女58例','验证集进行外部验证','208例患者按照随机数字表法按7∶3分为训练集145例和验证集63例'])
    segment=p[2].split('性别\n',1)[-1]
    require(compact(segment),['男 36 22','女 109 41'])
    g=re_groups(r'化疗\s+否\s+(\d+)\s+(\d+)\s+χ2=([\d.]+)\s+([\d.]+)\s+是\s+(\d+)\s+(\d+)',p[2])
    a,b,c,d=map(int,(g[0],g[1],g[4],g[5]))
    chi=chi2_contingency([[a,c],[b,d]],correction=False)
    sex=chi2_contingency([[36,109],[22,41]],correction=False)
    assert [a+c,b+d]==[145,63] and round(chi.statistic,3)==float(g[2]) and round(chi.pvalue,3)==.894
    assert float(g[3])==1.894
    require(dense(p[3]),['C-index分别为0.758和0.742','0.830、0.861、0.881','0.668、0.699、0.747','0.719、0.760、0.796'])
    require(dense(p[4]),['图2混合型肝癌患者不同预测模型1、3、5年总生存率受试者工作特征曲线',
        '图3混合型肝癌患者不同预测模型1、3、5年总生存率校准曲线'])
    w=p[3].split('表3',2)[-1]
    roc,rocm=native(doc,4,0)
    cal,calm=native(doc,4,1)
    return dict(n_partition=[145,63],prose_m_f=[150,58],table_m_f_group_counts=[[36,109],[22,41]],
                table_m_f_total=[58,150],sex_Pearson=[round(sex.statistic,9),round(sex.pvalue,9)],
                chemo_print_stat_P=[float(g[2]),float(g[3])],
                chemo_recalc_chi2_p=[round(chi.statistic,12),round(chi.pvalue,12)],chemo_groups=[[a,c],[b,d]],
                auc_training_5y_printed=[.887,.881,.881],wald_rows=coef_tests(w),pdf_p5_images=dict(roc=rocm,calibration=calm),
                roc=aucs(roc),calibration=calibration(cal))


def legacy(doc):
    p=[dense(x.get_text()) for x in doc]
    require(p[1],['(26/576)','(527/567)','(14/567)'])
    required=['(152/527)','(15/26)','(5/26)','(15/527)','17.046','19.082']
    require(''.join(p[:3]),required)
    rec=chi2_contingency([[152,375],[15,11],[9,5]],correction=False)
    lymph=chi2_contingency([[5,21],[15,512]],correction=False)
    assert [round(x.statistic,3)for x in (rec,lymph)]==[17.046,19.082]
    return dict(main_n=567,subtype_counts=[527,26,14],english_cc_denominator=576,
                chi2_recurrence=round(rec.statistic,12),chi2_lymph=round(lymph.statistic,12))


def institutional(doc):
    p=[compact(x.get_text()) for x in doc]
    require(p[0],['267 patients pathologically diagnosed as Allen type C','0.43'])
    require(p[1],['Zhongshan Hospital between January 1993 and December 2015'])
    require(p[4],['AARP (>0.40/≤0.40)','1.77(1.16-2.68)','2.19(1.06-4.51)'])
    return dict(n=267,n_split=[187,80],abstract_threshold=.43,cox_table3_threshold=.40)


def archive(b,ega):
    t=b.decode('utf-8')
    n=int(re_groups(r'Whole-exome sequencing of (\d+) combined',t)[0])
    e=compact(html.fromstring(ega).text_content())
    require(e,['133 combined','97 tumor samples from 77 cHCC-ICC cases'])
    assert n==121
    return dict(archived_exome_people=121,published_total_people=133,RNA_aggregate_samples_cases=[97,77])


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source-dir',type=Path,required=True)
    p.add_argument('--download',action='store_true')
    a=p.parse_args()
    if a.download:a.source_dir.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(6) as pool:
        d=dict(pool.map(lambda s:get(s,a.source_dir,a.download),S))
    o=dict(study208=study208(data_pdf(d['liu208'])),legacy=legacy(data_pdf(d['wu567'])),
           cohort267=institutional(data_pdf(d['jca267'])),
           archive_control=archive(d['xue_cbiometa'],d['xue_ega']),
           source_integrity={s['id']:s['sha256'] for s in S})
    print(json.dumps(o,sort_keys=True,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
