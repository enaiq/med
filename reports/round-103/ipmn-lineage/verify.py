#!/usr/bin/env python3
"""Recompute aggregate tables and publisher Figure 3. No individual records."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from itertools import product
import json
from math import comb, erfc, log, sqrt
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen

import fitz
from lxml import html
import numpy as np
from PIL import Image, ImageOps

ROOT = Path(__file__).resolve().parent
SOURCES = json.loads((ROOT / 'sources.json').read_text())['sources']


def digest(b):
    return sha256(b).hexdigest()


def pdf_pages(p):
    return subprocess.check_output(['pdftotext', '-layout', str(p), '-']).decode().split('\f')


def flat(s):
    return ' '.join(s.split())


def witness(s, *strings):
    for k in strings:
        assert k in flat(s), k


def parse_tables(b):
    h = html.fromstring(b)
    return {f'T{i}': [[flat(v.text_content()) for v in r.xpath('./td|./th')]
                      for r in h.xpath(f'//*[@id="T{i}"]//table//tr | //table[@id="T{i}"]//tr')]
            for i in range(1, 7)}


def get_num(c):
    return int(re.match(r'\d+', c).group())


def metrics(a, b, c, d):
    # true positives, false negatives, false positives, true negatives
    return dict(cells=[a, b, c, d], n=a+b+c+d,
                sensitivity_pct=round(100*a/(a+b), 7), specificity_pct=round(100*d/(c+d), 7),
                accuracy_pct=round(100*(a+d)/(a+b+c+d), 7))


def infer_finite_metrics(sen, spe, acc, maxpos, maxneg):
    ans = []
    for p, n in product(range(1, maxpos + 1), range(1, maxneg + 1)):
        for a, d in product(range(p+1), range(n+1)):
            m = metrics(a, p-a, n-d, d)
            if tuple(round(m[i], 1) for i in ('sensitivity_pct', 'specificity_pct', 'accuracy_pct')) == (sen, spe, acc):
                ans.append(m)
    return ans


def fisher(a, b, c, d):
    n, k, m = a+b+c+d, a+c, a+b
    def w(x):
        return comb(k,x)*comb(n-k,m-x)
    cut = w(a)
    return sum(w(x) for x in range(max(0,m-(n-k)), min(m,k)+1) if w(x)<=cut)/comb(n,m)


def wang(pdf, b):
    pp = pdf_pages(pdf)
    witness(pp[0], '90.9%', '92.9%', '76.0%', 'accuracy was 76.0%')
    witness(pp[3], 'String sign (+) 10 (52.6) 1 (4.8)', 'Gelatinous 8 (42.1) 7 (33.3)')
    witness(pp[4], 'String sign Clarity String sign combined with clarity',
            'Accuracy（%） 66.7 64.5 62.5 92.0 76.0 92.0',
            '准确率 92.0%')
    t = parse_tables(b)
    vs = {}
    for name, rn1, rn0 in [('string',3,2),('clarity',5,4),('combined',7,6)]:
        a,b = map(get_num,t['T3'][rn1][2:4])
        c,d = map(get_num,t['T3'][rn0][2:4])
        m=metrics(a,c,b,d)
        col = 4 + ['string','clarity','combined'].index(name)
        assert all(round(m[key],1)==float(t['T5'][j][col])
                   for j,key in enumerate(('sensitivity_pct','specificity_pct','accuracy_pct'),1))
        vs[name]=m
    gp,gn=map(get_num,t['T2'][4][1:3])
    assert [gp,gn]==[8,7] and 11+gp==19 and 14+gn==21
    vs['gelatinous_excluded']=[gp,gn]
    vs['total_pathology_groups']=[19,21]
    vs['whole_cohort_clarity']=metrics(10,9,3,18)
    vs['either_gelatinous_policy_at_n40']={'gel_positive':metrics(18,1,8,13),
                                          'gel_negative':metrics(10,9,1,20)}
    vs['reconstructed_marker_denominators']={}
    for i in range(1,4):
        label=t['T5'][0][i]
        printed=[float(t['T5'][j][i]) for j in (1,2,3)]
        fits=infer_finite_metrics(*printed,19,21)
        assert len(fits)==1
        vs['reconstructed_marker_denominators'][label]=fits[0]
    assert vs['string']['accuracy_pct']==92 and vs['clarity']['accuracy_pct']==76
    lym=next(i for i,r in enumerate(t['T1']) if r[0]=='Lymphadenopathy')
    assert t['T1'][lym+2][2].startswith('21(') and t['T1'][lym+1][2]=='1 (4.8)'
    vs['lymph_lgd_group_printed']={'present':1,'absent':21,'group':21,'implied_absent':20,
                                  'corrected_margin_Yates':round(40*(max(0,abs(2*20-1*17)-40/2))**2/(19*21*3*37),9)}
    vs['fisher_clarity_subset']=round(fisher(5,6,0,14),10)
    return vs


AXES={'A':(153.5,1009,118,970.8),'B':(1819.3,2719,102,998.4)}
CURVE_WINDOWS={
 'A':{'blue':(960,164,(155,162)), 'green':(735,451,(442,449)),
      'yellow':(833,506,(497,504)), 'purple':(882,746,(734,744))},
 'B':{'blue':(2670,150,(143,148)), 'green':(2536,472,(462,469)), 'yellow':(2587,764,(752,759))}}
CURVE_NAMES={'A':{'blue':'LGD','green':'HGD','yellow':'pT1a','purple':'advanced'},
             'B':{'blue':'LGD','green':'HGD_pT1a','yellow':'advanced'}}


def figure_curves(im):
    r,g,b=np.asarray(im,dtype=np.int16).transpose(2,0,1)
    masks={'blue':(b-r>=28)&(b-g>=16)&(g>=r-8)&(r<=210),
           'green':(g-r>=22)&(g-b>=19)&(g<245),
           'yellow':(g-b>=11)&(r-b>=12)&(np.abs(r-g)<=13)&(g<243)&(g>170),
           'purple':(r-g>=19)&(b-g>=20)&(np.abs(b-r)<=32)&(g<235)}
    def step(panel,c,minmask):
        x0,x120,y1,y0=AXES[panel]
        a=int(x0)
        x1,yend,(l,h)=CURVE_WINDOWS[panel][c]
        m=masks[c][int(y1)-4:yend,a:x1]
        mag=np.array([np.pad(m,((0,0),(j,16-j)))[:,8:8+m.shape[1]] for j in range(17)]).sum(0)
        med=[]
        for ix, pix in enumerate(m.T):
            yy=np.flatnonzero(pix&(mag[:,ix]>=minmask))
            med.append(float('nan') if yy.size==0 else np.median(yy)+int(y1)-4)
        # The final censor-mark center is estimated from the vertical color span
        # around the terminal horizontal plateau, rather than the right tip.
        latest=int(np.argwhere(masks[c][l:h+1,a:x1])[:,1].max()+a)
        tail=np.sum(masks[c][l-11:h+12,latest-18:latest+1],axis=0)
        hit=np.flatnonzero(tail>=max(tail)*.90)
        end=float(np.median(hit)+latest-18)
        yy=np.asarray(med)
        yy[0]=y1
        sel=~np.isnan(yy)
        yy=np.interp(np.arange(x1-a),np.flatnonzero(sel),yy[sel])
        yy=np.median(np.lib.stride_tricks.sliding_window_view(np.pad(yy,(4,4),mode='edge'),9),axis=-1)
        xx=np.arange(a,x1)
        xx,yy=xx[xx<=end],yy[xx<=end]
        sv=np.clip((y0-yy)/(y0-y1),0,1)
        tt=(xx-x0)*120/(x120-x0)
        marked=np.flatnonzero((sv<=.50)&(tt>=0))
        return {'first_crossing_0_5_months':None if not len(marked) else round(float(tt[marked[0]]),4),
                'terminal_survival_pct':round(100*float(np.median(sv[-25:])),4),
                'month_60_survival_pct':round(100*float(np.interp(60,tt,sv)),4),
                'truncated_plot_area_months':round(float(np.trapezoid(sv,tt)),4),
                'terminal_marker_month_approx':round(float(tt[-1]),4)}
    return {p:{CURVE_NAMES[p][c]:{str(v):step(p,c,v) for v in (7,8,9)}
               for c in CURVE_WINDOWS[p]} for p in ('A','B')}


def matrices(im):
    # Figure 3C: whole publication JPEG, row/column centers of each 3x3 matrix.
    def get(x,y):
        ar=np.asarray(im.crop((x-34,y-28,x+34,y+28)),dtype=np.int16)
        r,g,b=ar.transpose(2,0,1)
        light_gray_cell=(x,y)==(2221,2146)
        rg,rb=(40,33) if light_gray_cell else (32,27)
        mask=(r-g>rg)&(r-b>rb)&(r>100)
        if mask.sum()<9:
            return 0
        o=Image.fromarray((255*(~mask)).astype(np.uint8))
        if light_gray_cell:
            o=ImageOps.expand(o.crop(ImageOps.invert(o).getbbox()),border=6,fill=255)
        k=5 if light_gray_cell else 3
        o=o.resize((o.width*k,o.height*k))
        f=BytesIO()
        o.save(f,format='PNG')
        out=subprocess.check_output(['tesseract','stdin','stdout','--psm','7',
                                     '-c','tessedit_char_whitelist=0123456789'],
                                    input=f.getvalue(),stderr=subprocess.DEVNULL).decode().strip()
        assert re.fullmatch(r'\d{1,2}',out),(x,y,out,int(mask.sum()))
        return int(out)
    ans={}
    for name,xs,ys in [('decision_tree',(755,954,1155),(1765,1966,2166)),
                       ('random_forest',(1835,2026,2221),(1762,1956,2146))]:
        m=[[get(x,y) for x in xs] for y in ys]
        ans[name]={'matrix':m,'group_counts':[sum(i) for i in m],
                  'total':sum(map(sum,m)),'correct':sum(m[i][i] for i in range(3))}
    return ans


def he(pdf):
    pp=pdf_pages(pdf)
    witness(pp[3], 'training set, 41 (13%)','95.1%', '61.5%', '55.0%', '40.6%',
            '65.39 vs. 68.62', '71.55 vs. 108.87', '71.55 vs. 50.57',
            'died as a result of other reasons')
    witness(pp[4], 'n=309 n=210 n=99', '67 (67.7%)','6 (6.1%)','11 (11.1%)','15 (15.2%)')
    witness(pp[5], '95 of 99', '209 of 210', 'Figure 3C')
    d=fitz.open(pdf)
    assert 90 in {v[0] for v in d[5].get_images()}
    b=d.extract_image(90)['image']
    im=Image.open(BytesIO(b)).convert('RGB')
    assert im.size==(3071,2382)
    cur=figure_curves(im)
    ctl=matrices(im)
    assert [ctl['decision_tree']['correct'],ctl['random_forest']['correct']]==[86,95]
    assert all(x['group_counts']==[67,17,15] for x in ctl.values())
    vals={'A':{'HGD':65.39,'pT1a':68.62},'B':{'LGD':108.87,'HGD_pT1a':71.55,'advanced':50.57}}
    compares={p:{group:{'called_median_months':x, 'plotted_area_minus_printed_months':
                         round(cur[p][group]['8']['truncated_plot_area_months']-x,4)}
                 for group,x in g.items()} for p,g in vals.items()}
    assert all(abs(q['plotted_area_minus_printed_months'])<.65 for g in compares.values() for q in g.values())
    return {'native_fig3_asset':{'pdf_page':6,'xref':90,'width':im.width,'height':im.height,
                                 'jpeg_sha256':digest(b),'axes_xy_0_120_1_0':AXES},
            'curves_by_horizontal_pixel_support':cur, 'comparison':compares,
            'confusion_matrices':ctl, 'training_deaths_41_pct_of_training_and_all':
            [round(100*41/210,4),round(100*41/309,4)]}


def logistic_bound(n,k,OR,L,U):
    z=1.959963984540054
    ibound=.25*k*(n-k)/n
    se=1/sqrt(ibound)
    # Profiling nuisance makes the fit at least as good as following the path
    # with intercept shifted by -(k/n) times the proposed coefficient shift.
    lr=[ibound*log(v/OR)**2 for v in (L,U)]
    p=erfc(abs(log(OR))*sqrt(ibound)/sqrt(2))
    return {'n':n,'exposed':k,'printed_OR':OR,'printed_CI':[L,U],
            'se_min_wald':round(se,8),'printed_span_implied_wald_se':round(log(U/L)/(2*z),8),
            'LR_at_printed_CI_ends_upper':list(map(lambda q:round(q,8),lr)),
            'one_df_p_lower_from_printed_OR':round(p,8),'critical_LR_95pct':round(z*z,8)}


def li(pdf):
    pp=pdf_pages(pdf)
    witness(pp[1], 'January 2013 to June 2019', 'The patients who had HGD or invasive cancer')
    witness(pp[2], 'A logistic regression model', 'SPSS software')
    witness(pp[3], '91/81/26/9/11 54/47/8/2/4 27/34/18/7/7',
            'Total subjects, (n) 218 125 93 27 19 8')
    witness(pp[4], '245 218 27 93 8 125 19', '15.1% (37) 15.6% (34) 11.1% (3) 23.7% (22) 37.5% (3) 9.6% (12) 0% (0)')
    witness(pp[6], 'Recurrence (+) n = 37 Recurrence (−) n = 208', '67.6 (25) 32.7 (68)',
            '32.4 (11) 43.5 (80)','14.7 (5) 2.2 (4)','1.69 1.13–1.97','1.99 1.08–3.06')
    # Conditional ordinary independent-subject binary logit models on the reported cohorts.
    return {'whole_cohort':245,'all_pathological_malignancy_from_table1':93+8,
            'recurrent_malignancy_from_table2':22+3,
            'nonrecurrent_malignancy_from_table1_and2':93+8-22-3,
            'nonrecurrent_malignancy_printed_table3':68,
            'malignancy_table3_fisher_two_sided':round(fisher(25,12,68,140),10),
            'corrected_margin_fisher_two_sided':round(fisher(25,12,76,132),10),
            'gastric':{'overall_table1':91,'nonmalignant_malignant_table1':[54,27],
                       'recurrent_nonrecurrent_table3':[11,80], 'implied_nonmalignant':91-27},
            'oncocytic_Wald_LR_bounds':[logistic_bound(n,9,1.69,1.13,1.97) for n in (218,245)],
            'margin_Wald_LR_bounds':{'invasive_margin':logistic_bound(245,10,1.99,1.08,3.06),
                                     'all_positive_margins_alternative':logistic_bound(245,46,1.99,1.08,3.06)}}


def load(cache,fetch):
    if fetch:
        cache.mkdir(exist_ok=True,parents=True)
    def read(s):
        p=cache/s['file']
        if fetch:
            with urlopen(Request(s['direct'],headers={'User-Agent':'Mozilla/5.0','Referer':s['landing']}),timeout=35) as r:
                p.write_bytes(r.read())
        b=p.read_bytes()
        if 'canonical_table_rows_sha256' in s:
            ts=parse_tables(b)
            can=json.dumps(ts,ensure_ascii=False,separators=(',',':')).encode()
            assert digest(can)==s['canonical_table_rows_sha256'],s['id']
        else:
            assert digest(b)==s['sha256'],s['id']
        return s['id'],p
    with ThreadPoolExecutor(max_workers=5) as pool:
        return dict(pool.map(read,SOURCES))


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--source-dir',type=Path,default=Path('cache'))
    a.add_argument('--fetch',action='store_true')
    args=a.parse_args()
    paths=load(args.source_dir,args.fetch)
    out={'wang':wang(paths['wang_pdf'],paths['wang_html'].read_bytes()),
         'he':he(paths['he_pdf']), 'li':li(paths['li_pdf'])}
    print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))


if __name__=='__main__':
    main()
