#!/usr/bin/env python3
"""Published figures/tables only: Python 3.10+, PyMuPDF, numpy, lxml."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from math import erfc, exp, log, sqrt
from pathlib import Path
from statistics import median
from urllib.request import Request, urlopen
import argparse, json, re, subprocess, unicodedata, xml.etree.ElementTree as ET
import fitz
import numpy as np
from lxml import html

HERE = Path(__file__).resolve().parent

def txt(s):
    return ' '.join(unicodedata.normalize('NFKC',s).split())

def need(s,*keys):
    for k in keys:
        assert k in s, ('source anchor',k)

def read(cache,download,catalog):
    cache.mkdir(exist_ok=True,parents=True)
    def fetch(pair):
        k,m=pair
        p=cache/m['file']
        if not p.exists() and download:
            with urlopen(Request(m['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=45) as r:
                p.write_bytes(r.read())
        b=p.read_bytes()
        if m['fixed']:
            assert sha256(b).hexdigest()==m['sha256'],(k,'version hash')
        return k,b
    with ThreadPoolExecutor(max_workers=8) as x:
        return dict(x.map(fetch,catalog.items()))

def pdf(data):
    assert data.startswith(b'%PDF')
    return fitz.open(stream=data,filetype='pdf')

def native_rows(p,tick_y,risk_ys):
    ws=p.get_text('words')
    ticks={}
    for w in ws:
        if w[0]>90 and w[0]<290 and abs(w[1]-tick_y)<.025 and re.fullmatch(r'\d*\.0',w[4]):
            k=int(float(w[4])); assert k not in ticks
            ticks[k]=(w[0]+w[2])/2
    assert sorted(ticks)==[0,20,40,60,80,100]
    res=[]
    for ry in risk_ys:
        vals={}
        for w in ws:
            if 100<w[0]<222 and abs(w[1]-ry)<.025 and w[4].isdigit():
                cx=(w[0]+w[2])/2
                a=min(ticks,key=lambda n:abs(ticks[n]-cx))
                assert a not in vals and abs(ticks[a]-cx)<8
                vals[a]=int(w[4])
        res.append(vals)
    return ticks,res

def levels(p,ticks,xref,ys,windows):
    # At 57,59,60 months, use the embedded RGB figure, the nearest x positions,
    # both distinct colour channels and fixed nonoverlapping y-level windows.
    # y axis is calibrated by the actual 0 and 1 label boxes plus tick marks.
    px=fitz.Pixmap(p.parent,xref)
    r=p.get_image_rects(xref)[0]
    a=np.frombuffer(px.samples,dtype=np.uint8).reshape(px.height,px.width,px.n).astype(np.int16)
    step=(ticks[80]-ticks[40])/40
    result=[]
    for t in (57,59,60):
        x=ticks[60]+(t-60)*step
        k=round((x-r.x0)/r.width*px.width)
        rgb=a[:,k-6:k+7,:]
        R,G,B=rgb.transpose(2,0,1)
        levels_=[]
        for ch,(low,high) in enumerate(windows):
            score=(B if ch==0 else G)-R
            mask=(score>14)&((R+G+B)<3*239)
            z=(ys[1]-(r.y0+np.arange(px.height)*r.height/px.height))/(ys[1]-ys[0])
            votes=mask.sum(axis=1)
            ii=np.where((z>=low)&(z<=high)&(votes>=4))[0]
            assert len(ii)>0, (p.number,t,low,high)
            levels_.append(round(float(np.median(z[ii])),5))
        result.append(levels_)
    return result

def han(b16,h16,b17):
    d16,d17=pdf(b16),pdf(b17)
    t16=[txt(x.get_text()) for x in d16]
    t17=[txt(x.get_text()) for x in d17]
    t16_all=' '.join(t16)
    t17_all=' '.join(t17)
    h=html.parse(BytesIO(h16))
    tables=h.xpath('//table[.//td[contains(text(),"未吸烟组")]]')
    cn_html=txt(tables[0].text_content())
    need(t16[0],'中位生存时间35个月','36.2%','32.2%')
    need(t17[0],'34 months','36.3%','32.2%')
    for whole in (t16_all,t17_all):
        for token in ('104','52','55','35','64','26'):
            assert re.search(r'(?<!\d)'+token+r'(?!\d)',whole),token
    need(t17[1],'17,184','2008','2014','Shanghai Chest')
    need(t16[1],'2008','2014','104','90')
    need(t16[2],'52例','55例','32.2%','36.5%','生存时间为35')
    need(t17[4],'35 months','52','55','32.2%','36.3%')
    steps=[('DFS_I_III',.102,.47,.223,.106,.049,.229),
           ('DFS_II_III',.093,.34,.258,.097,.035,.268),
           ('OS_I_III',.093,.41,.212,.098,.043,.221),
           ('OS_II_III',.115,.42,.314,.119,.044,.324)]
    ci={}
    for nm,hr,lo,hi,hr2,l2,h2 in steps:
        a=f'{hr:.3f} {lo:.2f}~{hi:.3f}'
        need(t16[3],a)
        need(cn_html,a)
        for x in (f'{hr2:.3f}',f'{l2:.3f}',f'{h2:.3f}'):need(t17[5],x)
        assert lo>hi>hr and l2<hr2<h2
        g=sqrt(lo/10*hi)
        ci[nm]=dict(hr=hr,printed_CI=[lo,hi],decimal_candidate=[round(lo/10,3),hi],
                    candidate_geometric_center=round(g,6),
                    followup_hr=hr2,followup_CI=[l2,h2])
    repeated_dfs=['38.6±11.8','45.0±4.6','45.8±6.3','43.2±6.2','52.8±6.6','39.1±5.8',
                  '64.6±7.1','27.4±3.0','48.3±5.1','28.8±6.8','63.8±6.6','67.6±7.4',
                  '15.5±2.3','48.7±5.0','23.2±5.2','50.1±5.4','29.4±6.4']
    need(t16[3],*repeated_dfs)
    need(t17[2]+' '+t17[3],*repeated_dfs)
    need(t16[3],'50.1±5.4','29.4±6.4','0.038','0.207','0.013')
    need(t17[3],'0.038','0.019')
    need(t17[5],'0.024','0.015')
    need(t17[2],'2/12 [2.2/13.3]')
    need(t17[4],'1/6 [20]','2/3 [13.8]','16/2 [62.1]','2/5 [24.1]')
    assert sum((2,5,2,3,16,2))==30
    assert round(4/29*100,1)==13.8
    assert 1+2>2
    stage={'NSCLC_regimen_n':29,'printed_stage_subrows':[2,5,2,3,16,2],
           'sum':30,'combined_regimens_IIA_printed':1+2,
           'full_cohort_IIA_printed':2,'NSCLC_stage_II_pct_printed':13.8,
           'candidate_NSC_stage_IIA':1}

    counts={'sex':[80,10],'age_bins':[45,45],'smoking':[64,26],'performance_bins':[82,8],
            'resection_extent':[71,19],'path_stage_1_2_3':[36,14,40],
            'diameter_bins':[53,37],'location':[21,69],'path_nodal_0_1_2':[42,15,33],
            'postop_chemo':[64,26],'events_recurrence':55,'events_OS_total':52}
    cn_ref=next(txt(z.text_content()) for z in h.xpath('//table') if '80(88.9)' in txt(z.text_content()) and '42(46.7)' in txt(z.text_content()))
    for token in ('80(88.9)','10(11.1)','64(71.1)','26(28.9)','21(23.3)','69(76.7)',
                  '71(78.9)','19(21.1)','42(46.7)','15(16.7)','33(36.7)','55 (61.1)'):
        need(cn_ref,token)
    for token in ('80 [88.9]','10 [11.1]','64 [71.1]','26 [28.9]','21 [23.3]','69 [76.7]',
                  '71 [78.9]','19 [21.1]','42 [46.7]','15 [16.7]','33 [36.7]','55 [61.1]'):
        need(t17[2]+' '+t17[3],token)
    tick1,r1=native_rows(d17[5],469.044525,(498.289215,507.123901))
    tick2,r2=native_rows(d17[6],439.834106,(465.650909,474.485504))
    assert r1==[{0:64,20:18,40:34,60:26},{0:26,20:15,40:8}]
    assert r2==[{0:35,20:32,40:22,60:18},{0:29,20:16,40:12,60:12}]
    summed={k:r2[0][k]+r2[1][k] for k in r2[0]}
    p1=levels(d17[5],tick1,12,(326.48,459.0),((.38,.44),(.205,.275)))
    p2=levels(d17[6],tick2,16,(289.25,429.25),((.45,.50),(.35,.42)))
    assert max(s[0] for s in p1)<summed[60]/64-.045
    assert max(s[0] for s in p2)<18/35-.027 and max(s[1] for s in p2)<12/29-.017
    assert max(v[0] for v in p1)-min(v[0] for v in p1)<.005
    assert max(v[1] for v in p2)-min(v[1] for v in p2)<.008
    s=p1[-1]
    return dict(shared_aggregate_signature=counts,identical_DFS_mean_plus_SE_pairs=len(repeated_dfs),
                cox_printed_CI_conflicts=ci,
                stage_subrows=stage,publication_2016_vs_2017={'abstract_median_OS_months':[35,34],'5y_OS_abstract_pct':[36.2,36.3],'5y_OS_body_pct':[36.5,36.3],
                '5y_DFS_pct':[32.2,32.2],'unadjusted_postoperative_chemo_OS_p':[.207,.019],
                'unadjusted_postoperative_chemo_DFS_p':[.038,.038],'adjusted_smoking_DFS_p':[.013,.024]},
                pdf_risk=dict(fig1=r1,fig2=r2,fig2_combined=summed,
                              fig1_chemo_risk_increase_20_to_40=34-18,
                              fig1_vs_fig2_sum_deltas=[summed[k]-r1[0][k] for k in (0,20,40,60)],
                              fig2_at_60_over_baseline=[round(18/35,7),round(12/29,7)],
                              fig2_total_at_60_over_baseline=round(30/64,7)),
                plot_times_mo=[57,59,60],fig1_plot_survival=p1,fig2_plot_survival=p2,
                endpoints_if_graph60_times_start_N=[round(64*(1-s[0])),round(26*(1-s[1]))])

def random_dl(rows):
    eff=[]; var=[]
    for _,a,n,c,m in rows:
        vals=[a,n-a,c,m-c]
        if min(vals)==0: vals=[x+.5 for x in vals]
        a,b,c,d=vals
        eff.append(log(a*d/(b*c)))
        var.append(sum(1/x for x in vals))
    w=[1/x for x in var]
    center=sum(a*b for a,b in zip(w,eff))/sum(w)
    Q=sum(a*(b-center)**2 for a,b in zip(w,eff))
    tau=max(0,(Q-len(w)+1)/(sum(w)-sum(x*x for x in w)/sum(w)))
    w=[1/(v+tau) for v in var]
    center=sum(a*b for a,b in zip(w,eff))/sum(w)
    se=1/sqrt(sum(w))
    return dict(OR=round(exp(center),8),
                CI=[round(exp(center-1.959964*se),8),round(exp(center+1.959964*se),8)],
                P_two_sided=round(erfc(abs(center/se)/sqrt(2)),8),Q=round(Q,8),tau2=round(tau,8),
                pct_weights=[round(100*x/sum(w),5) for x in w])

def meta(b,xml,manual):
    d=pdf(b)
    p=[txt(x.get_text()) for x in d]
    need(p[0],'313','0.32','0.89')
    need(p[2],'NCDB' if 'NCDB' in p[2] else 'Han 2017','1303','5603')
    need(p[3],'Han 2017','64','35','1458')
    need(p[4],'Figure 3','after two years')
    recs={a.findtext('PMID'):txt(' '.join(''.join(z.itertext()) for z in a.findall('.//AbstractText')))
          for a in ET.fromstring(xml).findall('.//MedlineCitation')}
    need(recs['29391287'],'2004 to 2013','1232','National Cancer Database')
    need(recs['31004586'],'2003 to 2015','2642','NCDB')
    need(recs['31759623'],'2004 to 2014','National Cancer Database','463')
    rr=manual['Chen_Fig3b_rows']
    all_=random_dl(rr)
    assert round(all_['OR'],2)==.32 and [round(x,2) for x in all_['CI']]==[.11,.89]
    nohan=random_dl([r for r in rr if r[0]!='Han 2017'])
    n=sum(x[1] for x in manual['Chen_Fig1_three_NCDB_rows'])
    w=sum(x[2] for x in manual['Chen_Fig1_three_NCDB_rows'])
    assert n==5633 and round(w,1)==76.2
    return dict(fig3b_all_rows=all_,fig3b_excluding_Han_postoperative_row=nohan,
                fig3b_Han_printed_weight_pct=27.0,
                fig3b_Han_within_adjuvant_n=64,
                fig3b_all_row_group_counts=[sum(r[i] for r in rr) for i in (2,4)],
                fig1_Han_reported_5year_events=[38,18],primary_Han_total_deaths=52,
                fig1_excess_if_counted_as_raw_deaths=38+18-52,
                fig1_three_NCDB_rows=manual['Chen_Fig1_three_NCDB_rows'],
                fig1_three_NCDB_sum_denominators=n,fig1_full_row_denominators=6144,
                fig1_three_NCDB_pct_given_weights=round(w,1),common_NCDB_calendar=[2004,2013])

def compare2(a,n,b,m):
    v=(n+m)*(a*(m-b)-b*(n-a))**2/(n*m*(a+b)*(n+m-a-b))
    return dict(n=[n,m],positive=[a,b],rate=[round(a/n,8),round(b/m,8)],
                pearson_chi2=round(v,8),p=round(erfc(sqrt(v/2)),8))

def meng(data,manual):
    doc=html.parse(BytesIO(data))
    p=txt(doc.getroot().text_content())
    need(p,'10.3760/cma.j.cn112137-20210814-01816','94.6%','0.336','216','115')
    n=manual['Meng_published_counts']
    t=compare2(198,216,105,n['CD56_table_M_SCLC_tested'])
    u=compare2(198,216,105,n['CD56_narrative_M_SCLC_denominator'])
    assert round(t['p'],3)==.336 and round(100*t['rate'][1],1)==94.6
    pc=compare2(176,210,94,111)
    assert round(pc['p'],3)==.838
    return dict(table_CD56=t,narrative_as_printed_CD56=u,table_Syn_positive_control=pc,
                registered_n=115, difference_total_versus_CD56_tested=4)

def check_ocr(b,manual):
    # Optional: original figure PNGs, independent of PDF text extraction.
    def ocr(k):
        return txt(subprocess.run(['tesseract','stdin','stdout','--psm','6'],input=b[k],
                                  capture_output=True,check=True).stdout.decode())
    need(ocr('han17fig1'),'Chemotherapy group 64 18 34 26','Non-chemotherapy 26 15 8')
    need(ocr('han17fig2'),'35 32 22 18','29 16 12 12')
    q=ocr('chenfig1')
    need(q,'38 64 18 26','175 275 671 946','297 481 1415 2161','296 463 966 1307')
    q=ocr('chenfig3')
    for name,a,n,c,m in manual['Chen_Fig3b_rows']:
        need(q,f'{name} {a} {n} {c} {m}')


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,required=True)
    ap.add_argument('--out',type=Path)
    ap.add_argument('--download',action='store_true')
    ap.add_argument('--ocr',action='store_true',help='Read supplementary native PNGs using Tesseract 5')
    args=ap.parse_args()
    scope=json.loads((HERE/'sources.json').read_text())
    ocr_sources={'han17fig1','han17fig2','chenfig1','chenfig3'} if args.ocr else set()
    b=read(args.cache,args.download,{k:v for k,v in scope['sources'].items() if v.get('used') or k in ocr_sources})
    if args.ocr: check_ocr(b,scope['manual_aggregate_inputs'])
    a=han(b['han16pdf'],b['han16html'],b['han17'])
    c=meta(b['chen'],b['ncdb'],scope['manual_aggregate_inputs'])
    e=meng(b['meng'],scope['manual_aggregate_inputs'])
    r=json.dumps(dict(Han=a,Chen=c,Meng=e),ensure_ascii=False,indent=2,sort_keys=True)+'\n'
    if args.out: args.out.write_text(r,encoding='utf-8')
    else: print(r,end='')

if __name__=='__main__':
    main()
