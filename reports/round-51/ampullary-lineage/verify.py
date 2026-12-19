#!/usr/bin/env python3
"""Aggregate unpublished consistency checks on published figures/tables."""
import argparse
import io
import itertools
import json
import re
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import fitz
import numpy as np
from PIL import Image, ImageDraw
from scipy.stats import fisher_exact, norm
from scipy.stats.contingency import odds_ratio

HERE=Path(__file__).resolve().parent

def digest(b):
    return sha256(b).hexdigest()

def pdf_text(p,page=None,mode='-layout'):
    extra=[] if page is None else ['-f',str(page),'-l',str(page)]
    return subprocess.check_output(['pdftotext',mode,*extra,str(p),'-'],text=True)

def normal(s):
    return ' '.join(s.replace('ﬁ','fi').replace('ﬂ','fl').replace('–','-')
                    .replace('−','-').replace('\u001f',' ').split())

def image_from_pdf(path,pg,xref):
    with fitz.open(path) as f:
        assert xref in [q[0] for q in f[pg-1].get_images(full=True)]
        im=f.extract_image(xref)
    return Image.open(io.BytesIO(im['image'])).convert('RGB'), im['image']

def track(im,col,runmin=4,drop=4):
    a=np.array(im.convert('RGB'),dtype=np.int16)
    h,w,_=a.shape
    rr,gg,bb=a.transpose(2,0,1)
    mask=((rr-gg>40)&(rr-bb>40)) if col=='red' else ((bb-rr>30)&(bb-gg>25))
    x0,x1=int(w*.168),int(w*.84)
    y0,y1=int(h*.075),int(h*.795)
    r,seg=[],[]
    def close():
        if len(r)>=runmin:
            seg.append((r[0][0],r[-1][0],float(np.median([u[1] for u in r]))))
    for x in range(x0,x1):
        j=np.flatnonzero(mask[y0:y1,x])+y0
        if not j.size:
            close()
            r=[]
            continue
        y=float(np.median(j))
        ok=j[-1]-j[0]<=4
        if ok and (not r or x==r[-1][0]+1 and abs(y-r[-1][1])<=2):
            r.append((x,y))
        else:
            close()
            r=[(x,y)] if ok else []
    close()
    shifts=[(a,b) for a,b in zip(seg,seg[1:]) if b[2]-a[2]>=drop]
    return seg,shifts

def control_step_chart():
    im=Image.new('RGB',(886,612),'white')
    d=ImageDraw.Draw(im)
    for col,pts in [
        ((230,20,30),[(152,61),(272,61),(272,91),(356,91),(356,133),(521,133),(521,177),(696,177),(696,260),(731,260)]),
        ((30,39,225),[(153,139),(253,139),(253,202),(410,202),(410,274),(590,274),(590,353),(708,353)])]:
        d.line(pts,fill=col,width=2)
        for x,y in pts[::2]:
            if x+18<733:
                d.line((x+16,y,x+16,y-9),fill=col,width=2)
    counts={col:len(track(im,col)[1]) for col in ('red','blue')}
    assert counts==dict(red=4,blue=3),counts
    return counts

def xia(c):
    p=c/'cao.pdf'
    p2=normal(pdf_text(p,2)); pdf5=pdf_text(p,5)
    # Columns on p.2 have neighboring text; these text fragments are also
    # visually verified against the typeset result, and the publisher DOM.
    for t in ('carcinoma as 53.2% intestinal and 46.8% pancreatobiliary.',
              'Since two patients died perioperatively, only 45 patients were',
              'the median follow-up period was 31.6 months. At that time, 13',
              'patients died, and we lost contact with 1 patient.'):
        assert t in p2,t
    assert re.search('Intestinal *27',pdf5)
    assert re.search('Pancreatobiliary *18',pdf5)
    assert 'Moderate' in pdf5
    assert re.search(r'17 \(63%\) *9 \(34\.6%\)',pdf5), pdf5
    assert re.search(r'20 \(74\.1%\) *14 \(74\.8%\)',pdf5), pdf5
    pub=normal(pdf_text(p,4))
    assert 'median survival was 37.7 months' in pub and '26.9 months' in pub
    zg,raw=image_from_pdf(p,4,39)
    og=Image.open(c/'xia-003.jpg').convert('RGB')
    counts={};med={}
    for order,(name,im,(x0,x80,yhi,ylo)) in enumerate([
        ('pdf_xref_39',zg,(150,867,50,484)),('pmc_original_graphic',og,(133,770,45,429))]):
        blocks={}
        for g,col in [('intestinal','red'),('pancreatobiliary','blue')]:
            _,ss=track(im,col)
            blocks[g]=len(ss)
            mid=(yhi+ylo)/2
            a,b=next((a,b) for a,b in ss if a[2]<mid<=b[2])
            med.setdefault(g,{})[name]=round((((a[1]+b[0])/2-x0)*80)/(x80-x0),3)
        counts[name]=blocks
    assert counts=={'pdf_xref_39':{'intestinal':14,'pancreatobiliary':7},
                    'pmc_original_graphic':{'intestinal':13,'pancreatobiliary':7}},counts
    disjoint=[n for n in range(48) if round(100*n/47,1)==53.2]
    assert disjoint==[25] and round((47-25)/47*100,1)==46.8
    min_recoded=min(abs((25-d)-27) for d in range(3))
    assert min_recoded==2
    return {'full_47_histology_integer_counts_intestinal_pancreatobiliary':[25,22],
            'table2_3_histology_counts_in_45_intestinal_pancreatobiliary':[27,18],
            'min_changed_category_if_only_two_removed':min_recoded,
            'removal_only_possible_final_pair_counts':[[25-i,20+i] for i in range(3)],
            'deaths_reported_in_text':13,'reported_loss_to_followup':1,
            'conservative_drops_by_rendering':counts,
            'lower_bound_across_renderings':sum(min(s[g] for s in counts.values()) for g in ('intestinal','pancreatobiliary')),
            'plotted_survival_median_months_from_axis':med, 'reported_median_months':[37.7,26.9],
            'synthetic_seven_step_censor_tick_control_counts':control_step_chart(),
            'native_figure3_size':list(zg.size),'native_figure3_embedded_sha256':digest(raw),
            'printed_subgroup_cell_percentage_checks':{'table3_PB_moderate_printed':34.6,
               '9_over_PB18_pct':50., '9_over_total_moderate26_pct':9/26*100,
               'table4_PB_low_CEA_printed':74.8,'14_over_PB18_pct':14/18*100}}

def dong(c):
    p=c/'dong.pdf'
    p2=normal(pdf_text(p,2,'-raw'));p4=normal(pdf_text(p,4,'-raw'))
    for t in ('histology type.', '39 (26.90%) as pancreatobiliary-type', '(11.03%) as mixed-type.'):
        assert t in p2,t
    assert 'Intestinal 97 66.90%' in p4 and 'pancreaticobiliary 48 33.10%' in p4
    assert 'CDKN2A (prevalence intestinal vs.' in p4 and '4.12% vs. 18.75%' in p4
    assert 'intestinal (n=97 [66.90%]),' in p4 and '48 [33.10%]' in p4
    im,_=image_from_pdf(p,5,80)
    assert im.size==(2008,2314)
    a=np.array(im,dtype='int16')
    pos=np.round(267+(np.arange(145)+.5)*(998-267)/145).astype(int)
    pal=a[np.array([207,240,273,304,333]),1263].astype(float)
    ix=np.argmin(np.linalg.norm(np.median(a[88:100,pos,:],axis=0)[:,None,:]-pal[None,:,:],axis=2),axis=1)
    n=np.bincount(ix,minlength=5)
    assert n.tolist()==[78,16,8,39,4]
    mask=set()
    for y in range(683,693):
        for threshold in (31,42,60,85):
            j=np.ptp(a[y,pos,:],axis=1)>threshold
            mask.add(tuple(np.bincount(ix[j],minlength=5)))
    assert mask=={(4,1,2,8,0)},mask
    j=[int(x) for x in mask.pop()]; m=[i for i in range(98) if round(i/97*100,2)==4.12]
    k=[i for i in range(49) if round(i/48*100,2)==18.75]
    assert m==[4] and k==[9]
    def test(a,n,b,m):
        v=[[a,n-a],[b,m-b]]
        return {'intestinal_and_PB_events':[a,b],'intestinal_and_PB_n':[n,m],
                'two_sided_Fisher_p':float(fisher_exact(v).pvalue),
                'conditional_Fisher_odds_ratio':float(odds_ratio(v,kind='conditional').statistic)}
    assert not any(sum(q)==19 for k in range(4) for q in itertools.combinations([16,8,4],k))
    return {'figure1A_labels_order':['intestinal','mixed','other','pancreatobiliary','unknown'],
            'figure1A_histology_counts':n.tolist(),'figure1A_CDKN2A_counts':j,
            'figure1A_CDKN2A_positive_total':sum(j),'figure1C_printed_intestinal_and_PB_CDKN2A_counts':[4,8],
            'figure1C_printed_intestinal_and_PB_n':[78,39],
            'results_CDKN2A_events_implied_total':m[0]+k[0],
            'figure1C_CDKN2A_exact_test':test(4,78,8,39),
            'results_implied_CDKN2A_exact_test':test(4,97,9,48),
            'figure1C_APC_exact_test':test(16,78,2,39),
            'fixed_count_whole_label_merge_can_yield_97_48':False,
            'native_figure1_size':list(im.size),
            'native_decoded_rgb_sha256':digest(im.tobytes())}

def ma(c):
    p=c/'tianjin.pdf';s=c/'tianjin.supp.pdf'
    p3=normal(pdf_text(p,3));p4=normal(pdf_text(p,4))
    for t in ('Pancreatobiliary 51 (30.4)','Intestinal 47 (28.0)','Mixed 31 (18.5)','Unclassified 39 (23.2)'):
        assert t in p4,t
    assert 'negative marker' in p3
    txt=pdf_text(s,5)
    assert 'Raw_P' in txt and 'BH_adjusted_P' in txt
    rows=[]
    for ln in normal(pdf_text(s,5)).split('TD × ')[1:8]:
        x=re.match(r'(Differentiation|T Stage|N Stage|Pancreatobiliary|CK20|BVI|PNI) (-?\d+\.\d+) (\d+\.\d+) \[([\d.]+)-([\d.]+)\] ([\d.]+) ([\d.]+)',ln)
        assert x is not None,ln[:110]
        n,b,h,l,u,r,q=x.groups()
        rows.append((n,float(r),float(q)))
    assert len(rows)==7
    rr=sorted(rows,key=lambda a:a[1])
    raw=np.array([a[1] for a in rr]); printed=np.array([a[2] for a in rr])
    rank=np.arange(1,len(raw)+1)
    def bh(z):
        return np.minimum(1,np.minimum.accumulate((z*len(z)/rank)[::-1])[::-1])
    lo,hi=.0005,.0005
    factors={n:int(sum(np.maximum((raw-lo)*n/rank,printed-lo)<=np.minimum((raw+hi)*n/rank,printed+hi)+1e-12))
             for n in range(7,31)}
    inversions=[(rr[i][0],rr[j][0]) for i,j in itertools.combinations(range(7),2) if printed[i]-lo>printed[j]+hi]
    assert factors[8]==7 and len(inversions)>=3, (factors,inversions)
    main_txt=pdf_text(p,7).split('Table 3 Uni-',1)[1].split('Lack of adjuvant',1)[0]
    w=[]
    for line in main_txt.splitlines():
        a=re.search(r'^([A-Za-z][A-Za-z0-9 -]+?)\s{2,}(\d\.\d{3})\s*\[(\d\.\d{3})[–-](\d\.\d{3})\]\s+(\d\.\d{3})',line)
        if a:
            k,h,l,u,q=a.groups()
            h,l,u,q=map(float,(h,l,u,q))
            z=abs(np.log(h))*2*norm.ppf(.975)/np.log(u/l)
            w.append((k,float(2*norm.sf(z)),q))
    w.sort(key=lambda a:a[1])
    assert len(w)==11 and [q[0] for q in w[:3]]==['Differentiation','N stage','BVI'],w
    p_w=np.array([x[1] for x in w])
    w_scaled=p_w*len(w)/np.arange(1,len(w)+1)
    w_bh=np.minimum(1,np.minimum.accumulate(w_scaled[::-1])[::-1])
    return {'table1_counts_int_PB_mixed_unclassified':[47,51,31,39],
            'table3_PFS_univariate_Wald_assumption':[
              {'name':k,'approximated_raw_p':r,'printed_adjusted_p':q,'rank_multiplier':float(v),
               'Wald_estimated_conventional_BH':float(b)} for (k,r,q),v,b in zip(w,w_scaled,w_bh)],
            'tableS4_sorted_raw_and_printed_p':rr,
            'nonmonotone_pairs_with_rounding_margin':inversions,
            'common_simple_multiplier_n_applying_raw_p_times_n_over_rank_with_rounding_intersections':factors,
            'tableS4_seven_row_standard_BH':bh(raw).tolist(),
            'tableS4_seven_row_standard_BH_rounding_low':bh(raw-lo).tolist(),
            'tableS4_seven_row_standard_BH_rounding_high':bh(raw+hi).tolist()}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,default=Path('cache'))
    ap.add_argument('--out',type=Path,default=Path('results.json'))
    ap.add_argument('--offline',action='store_true')
    a=ap.parse_args()
    pool_src=json.loads((HERE/'sources.json').read_text())['files']
    def acquire(item):
        n,v=item
        f=a.cache/n
        if not f.exists():
            if a.offline: raise FileNotFoundError(f)
            f.parent.mkdir(parents=True,exist_ok=True)
            temp=f.with_suffix(f.suffix+'.part')
            subprocess.run(['curl','-fLsS','--max-time','75','--retry','2',v['url'],'-o',str(temp)],check=True)
            temp.replace(f)
        assert digest(f.read_bytes())==v['sha256'],n
    with ThreadPoolExecutor(8) as p:list(p.map(acquire,[(n,x) for n,x in pool_src.items() if x.get('core')]))
    out={'Xia_2021_eligibility_and_Figure3':xia(a.cache),'Ma_2025_Table_S4_Benjamini_Hochberg':ma(a.cache),
         'Dong_2024_Figure1_group_counts':dong(a.cache)}
    a.out.write_text(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':
    main()
