#!/usr/bin/env python3
"""Read published aggregates; print only summary counts. No patient or sequencing files are fetched."""
import argparse
from collections import Counter
from csv import DictReader
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from hashlib import sha256
from itertools import groupby
from pathlib import Path
import io
import json
import re
import subprocess

import fitz
from lxml import html
import numpy as np
from PIL import Image
from scipy.stats import chi2_contingency, fisher_exact, t, ttest_ind_from_stats

F = Fraction
D = Decimal
def quant(value, places=1):
    return float(D(str(value)).quantize(D(10) ** -places, rounding=ROUND_HALF_UP))
def pct(num, den, places=1):
    return quant(D(num) * 100 / D(den), places)
def pearson(table):
    chi, p, df, _ = chi2_contingency(table, correction=False)
    return {'chi2':float(chi),'p':float(p),'df':int(df)}
def groups(mask):
    seq=np.flatnonzero(mask)
    return [[int(q) for _,q in z] for _,z in groupby(enumerate(seq),lambda q:q[1]-q[0])]
def require(text, tokens):
    for token in tokens:
        if token not in text:
            raise ValueError('Source anchor missing: '+token)
def pdftext(file, page):
    return ' '.join(subprocess.check_output(['pdftotext','-f',str(page),'-l',str(page),'-raw',str(file),'-'],text=True).split())
def pdfimage(file, page, xref):
    with fitz.open(file) as doc:
        assert xref in [x[0] for x in doc[page-1].get_images()]
        return Image.open(io.BytesIO(doc.extract_image(xref)['image'])).convert('RGB')
def cells(tree):
    return [[' '.join(c.text_content().split()).replace('）',')') for c in row.xpath('./td|./th')] for row in tree.xpath('.//tr')]
def ocr(image, mode=7):
    buf=io.BytesIO()
    image.save(buf,'PNG')
    return subprocess.run(['tesseract','stdin','stdout','--psm',str(mode),'-c','tessedit_char_whitelist=0123456789.%'],input=buf.getvalue(),capture_output=True,check=True).stdout.decode().strip()
def tmb_coding_windows(labels, domain=(F(1),F(2))):
    # For each printed value v (one decimal) and each possible integer k,
    # (v - .05) <= k/d < (v + .05). Units are Mb.
    out=[domain]
    for v in labels:
        l,h=v-F(1,20),v+F(1,20)
        poss=[(F(k)/h,F(k)/l) for k in range(1,1+int(h*domain[1]))]
        out=[(max(a,c),min(b,d)) for a,b in out for c,d in poss if max(a,c)<min(b,d)]
    return [[float(a),float(b)] for a,b in out]
def fits(v,d):
    return [k for k in range(1,101) if v-F(1,20)<=F(k)/d<v+F(1,20)]
def verify_wang(path):
    p=path/'wang-ver3.pdf'
    require(pdftext(p,3),['1.64 Mb','total coding','number of mutations'])
    require(pdftext(p,4),['48) and mixed IMPC (n=73)','37.5% vs. 15.1%','all patients received adjuvant radiation therapy','38.3% vs. 17.8%'])
    require(pdftext(p,5),['51.0±10.1','50.2±9.2','0.939','3.4±2.2','3.8±2.9','0.881','18 (38.3) 16 (17.8)','41 (85.4) 58 (79.5)','7 (14.6) 15 (20.5)'])
    require(pdftext(p,9),['percentages of patients with mutations','number of TMB','Red indicates patients with pure IMPC, blue indicates patients with mixed IMPC'])
    im=pdfimage(p,9,41)
    assert im.size==(1547,1693)
    arr=np.asarray(im).astype('int16')
    # Panel B: bars identified by color; the measured labels themselves are read
    # in situ. A dark isolated decimal point verifies OCR '48' on two bars.
    r,g,b=arr[90:440,940:1385].transpose(2,0,1)
    mask=((r-g>85)&(r>180)&(r-b>20))|((b-r>70)&(g-r>55))
    bars=[]
    for xg in groups(mask.sum(axis=0)>25):
        if len(xg)<9: continue
        x=int(round(float(np.median(xg))))
        y=max(groups(mask[:,x]),key=len)[0]+90
        x+=940
        roi=im.convert('L').crop((x-19,y-26,x+19,y-2))
        txt=ocr(roi.resize((roi.width*4,roi.height*4)))
        if txt=='48':
            neighborhood=np.asarray(im.convert('L'))[y-13:y-9,x-2:x+3]
            assert int((neighborhood<120).sum())>=2, 'Decimal-point pixel check'
            txt='4.8'
        bars.append((F(txt),bool(arr[y+8,x,2]>arr[y+8,x,0]),y,x))
    assert len(bars)==12
    labels=Counter(v for v,_,_,_ in bars)
    means={}
    for nob,group in [(True,'pure'),(False,'mixed')]:
        for ordinal,location in [(0,'primary'),(1,'metastatic')]:
            vals=[v for j,(v,bb,y,x) in enumerate(bars) if j%2==ordinal and bb==nob]
            means[group+'_'+location]=quant(D(sum(vals).numerator)/D(sum(vals).denominator)/len(vals),2)
    assert means=={'pure_primary':5.55,'pure_metastatic':6.3,'mixed_primary':4.58,'mixed_metastatic':6.18}
    # Panel A: use cell colors, not names or sample labels; emit only the row-count histogram.
    occ=(arr[125:1530,78:467].min(axis=2)<220)
    xs=[int(round(float(np.median(q))))+78 for q in groups(occ.sum(axis=0)>350) if len(q)>7]
    ys=[int(round(float(np.median(q))))+125 for q in groups(occ.sum(axis=1)>115) if len(q)>7]
    assert len(xs)==12 and len(ys)==67
    rows=[]
    for y in ys:
        rgb=arr[y,xs]
        rows.append(int(((rgb[:,0]+5>rgb[:,2])|(rgb.max(axis=1)-rgb.min(axis=1)>55)).sum()))
    spot={}
    for k in (1,2,3,4,10,12):
        assert k in rows
        idx=rows.index(k)
        y=ys[idx]
        # A few packed rows blur at JPEG margins; labels 8%, 25% and 100%
        # are sufficient to discriminate six equal persons from 12 materials.
        if k in (1,3,12):
            roi=im.crop((0,y-9,77,y+10)).convert('L')
            spot[str(k)]=ocr(roi.resize((roi.width*4,roi.height*4))).strip('%')
    assert spot=={'1':'8','3':'25','12':'100'},spot
    # Public archive metadata is optional offline input; no IDs are printed.
    ef=path/'ena-metadata.tsv'
    nc=None
    if ef.exists():
        with ef.open(encoding='utf-8') as f:
            en=list(DictReader(f,delimiter='\t'))
        nc={'runs':len({r['run_accession'] for r in en}),'distinct_archive_sample_accessions':len({r['sample_accession'] for r in en}),'rows':len(en)}
        assert list(nc.values())==[12,12,12]
    tc=html.fromstring((path/'tmbcontrol.html').read_bytes())
    txt=' '.join(' '.join(tc.itertext()).split())
    require(txt,['1.64 Mb','1.26 Mb excluding the regions not included in TMB estimation','10.21037/tlcr.2019.12.27'])
    def continuous(a):
        m1,s1,n1,m2,s2,n2=a
        d0=abs(m1-m2)-.1
        r1,r2=s1+.05,s2+.05
        esp=((n1-1)*r1*r1+(n2-1)*r2*r2)/(n1+n2-2)
        sep=(esp*(1/n1+1/n2))**.5
        sew=(r1*r1/n1+r2*r2/n2)**.5
        return {'pooled_p':float(ttest_ind_from_stats(*a).pvalue),'welch_p':float(ttest_ind_from_stats(*a,equal_var=False).pvalue),
        'p_upper_bound_allow_one_decimal_rounding':float(2*t.sf(d0/max(sep,sew),min(n1,n2)-1))}
    stage=[[4,10,7,8,18],[12,11,10,24,16]]
    return {'fig4B_label_frequency':{str(float(v)):n for v,n in sorted(labels.items())},
      'fig4B_group_means_from_labels':means,'fig4B_total_bars':len(bars),'fig4B_pure_blue_mixed_pink_bar_counts':{'blue':sum(bb for _,bb,_,_ in bars),'pink':sum(not bb for _,bb,_,_ in bars)},
      'fig4B_label_boxes_x_span':[int(min(z[3] for z in bars)-19),int(max(z[3] for z in bars)+19)],
      'fig4B_label_boxes_y_span':[int(min(z[2] for z in bars)-26),int(max(z[2] for z in bars)-2)],
      'fig4B_integer_compatible_bar_count':{str(float(d)):int(sum(n for v,n in labels.items() if fits(v,d))) for d in (F('1.64'),F('1.26'))},
      'fig4B_common_denominator_interval_in_1_2_Mb':tmb_coding_windows(sorted(labels)),
      'fig4A_nonempty_columns_per_row_frequency':{str(k):v for k,v in sorted(Counter(rows).items())},
      'fig4A_selected_printed_percentages':{k:int(v) for k,v in spot.items()},
      'fig4A_6_person_integer_percentage_grid':[pct(k,6,0) for k in range(7)],
      'documented_people':6,'public_archive_metadata':nc,
      'table1_stage':{'counts':stage,'one_pure_unknown':1,'mixed_iiic_printed_pct':17.8,'mixed_iiic_pct':pct(16,73),'all_known_stages_pearson':pearson(stage),'iiic_only_pearson':pearson([[18,29],[16,57]])},
      'table1_reported_all_received_radiotherapy_vs_count_yes_no':[[41,7],[58,15]],
      'table1_reported_age_p':.939,'table1_age_t_tests':continuous((51,10.1,48,50.2,9.2,73)),
      'table1_reported_tumor_size_p':.881,'table1_tumor_size_t_tests':continuous((3.4,2.2,48,3.8,2.9,73))}
def li_curve(image):
    arr=np.asarray(image.convert('L'))
    assert arr.shape==(645,1500)
    regions={
      'DFS':{'x':(288,462),'yto':(50.5,541.5),'windows':(((88,122),(298,330)),((275,300),(330,345)))},
      'OS':{'x':(1056,1230),'yto':(53.5,544.5),'windows':(((75,110),(247,275)),((261,280),(330,351)))}
    }
    z={}
    for name,s in regions.items():
        y1,y0=s['yto']
        for tt,x,ws in zip((60,120),s['x'],s['windows']):
            for group,(ymin,ymax) in zip(('study','control'),ws):
                sum_=np.sum(arr[ymin:ymax,x-2:x+3]<135,axis=1)
                yy=np.flatnonzero(sum_>=4)+ymin
                if not len(yy): raise ValueError('curve ink not detected')
                # Broad envelope accommodates raster ink, censored tick marks
                # and ±1 pixel of axis-location uncertainty.
                ylo,yhi=int(min(yy))-1,int(max(yy))+1
                z[f'{name}_{group}_{tt}m']={'read_window':[[x-2,x+2],[ymin,ymax-1]],
                  'ink_y_bounds':[ylo,yhi], 'percent_bounds':[quant((y0-yhi)*100/(y0-y1),2),quant((y0-ylo)*100/(y0-y1),2)]}
    return z
def verify_li(path):
    p=path/'tj-nature.pdf'
    require(pdftext(p,1),['2299 women','90.9%','83.8','57.4%'])
    require(pdftext(p,2),['including 100 cases of breast invasive micro- papillary carcinoma previously reported [6]','1989 and 2001','1989 to December 2003'])
    require(pdftext(p,4),['591 (37)','1385 (62)','255 (11)','1746 (55)','530 (45)','56 (5)','96 (9)','89 (8)'])
    require(pdftext(p,5),['47.3 and 41.8%','55.8 and 48.0%'])
    prior=json.loads((path/'chen2008.json').read_bytes())['resultList']['result'][0]
    assert prior['doi']=='10.1177/1066896907307047' and '100 cases' in prior['abstractText']
    lvi=[[87,76],[530,1746]]
    event=[(56,5),(96,9),(89,8)]
    es=[n for n in range(1,2300) if all(p-.5<=100*k/n<p+.5 for k,p in event)]
    fig=li_curve(pdfimage(p,5,321))
    es2=li_curve(Image.open(path/'tj-f2.jpg'))
    printed=dict(DFS_study_60m=83.8,DFS_control_60m=45.4,OS_study_60m=90.9,OS_control_60m=57.4,DFS_study_120m=47.3,DFS_control_120m=41.8,OS_study_120m=55.8,OS_control_120m=48.0)
    for k,o in fig.items():
        ts=o['percent_bounds'];ss=es2[k]['percent_bounds']
        ts=[min(ts[0],ss[0]),max(ts[1],ss[1])]
        o['both_publisher_encodings_percent_envelope']=ts
        o['journal_text_percent']=printed[k]
        o['text_within_envelope_plus_1pp']=bool(ts[0]-1<=printed[k]<=ts[1]+1)
    return {'dataset':{'study_cases':2299,'study_screened':39714,'historical_controls':163,'historical_screened':9056,'explicitly_shared_controls_previously_published_2008':100},
      'table1_lymphovascular_invasion':{'positive_negative_counts':lvi,'study_denominator':2276,'study_positive_recomputed_percent':pct(530,2276,2),'study_positive_printed_percent':45,'printed_p':.030,'pearson':pearson(lvi)},
      'table1_tumor_diameter':{'complete_case_counts':[[26,102,22],[591,1385,255]],'study_small_diameter_recomputed_percent':pct(591,2231,2),'study_small_diameter_printed_percent':37,'table_p':.012,'pearson':pearson([[26,102,22],[591,1385,255]])},
      'table1_event_rows':{'study_printed_count_and_percent':event,'matching_integer_common_denominator_interval_if_crude':[min(es),max(es)],'crude_percent_against_2299':[pct(n,2299,2) for n,v in event]},
      'table1_other_positive_controls':{'initial_detection_percent':[pct(2299,39714,0),pct(163,9056,0)],'lymph_node_positive_by_complete_categories_percent':[pct(1545,2267,0),pct(135,161,0)]},
      'fig2_raster':fig}
def verify_chen(path):
    p=path/'sjtu-alt.pdf'
    h=html.fromstring((path/'sjturich.html').read_bytes().decode('utf-8'))
    d, tr=map(cells,h.xpath('//table')[1:3])
    def count(s): return (int(s.split('(')[0].replace(' ','')),float(re.search(r'\((\d+(?:\.\d+)?)\)',s)[1]))
    a=[[count(d[i][j]) for j in (4,5)] for i in (6,7)]
    b=[[count(tr[i][j]) for j in (4,5)] for i in (6,7)]
    assert a==[[(64,58.7),(66,60.6)],[(45,41.3),(43,39.4)]]
    assert b==[[(87,58.7),(88,60.6)],[(22,41.3),(21,39.4)]]
    assert tr[5][-1]=='0.865' and d[5][-1]=='0.782'
    def smd(p1,p2): return abs(p1-p2)/((p1*(1-p1)+p2*(1-p2))/2)**.5
    g=np.asarray(pdfimage(p,4,44).convert('L'))
    rr,cc=np.where(g[690:716,762:789]<85)
    assert (len(rr)>10 and 1417==g.shape[1])
    mark=round(float(np.median(rr))+690,2)
    y0,y05=736.,34.
    return {'matched_group_n':109,'table1_diameter_count_percent':a,'table2_chemotherapy_count_percent':b,
      'table2_recomputed_percent':[[pct(v,109) for v,w in row] for row in b],
      'table1_diameter_pearson':pearson([[64,45],[66,43]]),
      'table2_chemotherapy_pearson':pearson([[87,22],[88,21]]),
      'fig1_chemotherapy_matched_smd_approx':quant((y0-mark)*.5/(y0-y05),4),
      'fig1_center_y':mark,'fig1_ytick0_05':[y0,y05],
      'post_percent_implied_smd':smd(.587,.606),'post_counts_implied_smd':smd(87/109,88/109)}
def verify_yuan(path):
    h=html.fromstring((path/'yuan.html').read_bytes().decode('utf-8'))
    r4,r6,r8=map(cells,[h.xpath('//table')[i] for i in (4,6,8)])
    assert r4[2][:6]==['1+2','21','10(47.6)','11(52.4)','8.039','0.005']
    assert r6[2][2:]==['8(61.5)','5(38.5)','8.141','0.033']
    assert r6[-1][:4]==['三阴性','8','8(100)','0(0)']
    assert r8[-1][0]=='分子分型'
    rr=[[8,5],[45,22],[9,0],[8,0]]
    return {'grade_control':pearson([[10,11],[60,16]]),'subtype_counts':rr,
      'subtype_pearson':pearson(rr),'subtype_printed_chi_square':8.141,'subtype_printed_p':.033,
      'subtype_ordinary_joint_logistic_note':'Two indicators isolate all-positive strata, so ordinary dummy-coded maximum likelihood has no finite maximum in those directions if those strata contribute complete cases.'}
def main():
    pa=argparse.ArgumentParser()
    pa.add_argument('--source-dir',type=Path,required=True)
    pa.add_argument('--skip-yuan',action='store_true',help='Omit official HTML supplement only if unavailable; core proofs remain.')
    q=pa.parse_args(); p=q.source_dir
    results={'wang':verify_wang(p),'tianjin':verify_li(p),'chen':verify_chen(p)}
    if not q.skip_yuan: results['yuan']=verify_yuan(p)
    print(json.dumps(results,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))
if __name__=='__main__': main()
