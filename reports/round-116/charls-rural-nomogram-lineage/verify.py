#!/usr/bin/env python3
"""王飞等原刊公开聚合复算。默认仅 Python 3；可选本地原刊图需要 Pillow。"""
import argparse
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from itertools import product
from json import dump
from math import comb, erfc, exp, log, pi, sqrt
from pathlib import Path
from statistics import median, mean
import sys

HASHES = {
    'fig1':'b7ad521c31386f2b30d5c52852385fc8147bee5916a8c2aba18ed367cf1981eb',
    'fig2':'becd61c870459bbeea7c826177bafc363ce031fe69c2f0c88d3fe1d899b38a8d',
    'fig3':'7c845aca77a717844875daded2ced3cceae4ffffd2633c39bd4eec660130d35b',
}
# Table 1 每组列顺序为无认知障碍 / 有认知障碍。
T = (
 ('sex',((601,147),(730,82)),'<.001'),
 ('marital',((205,66),(1126,163)),'<.001'),
 ('education',((405,182),(375,38),(304,6),(247,3)),'<.001'),
 ('life',((119,38),(911,141),(301,50)),'.002'),
 ('smoking',((971,172),(360,57)),'.496'),
 ('alcohol',((897,187),(434,42)),'<.001'),
 ('sleep',((368,89),(887,117),(76,23)),'<.001'),
 ('social',((583,135),(748,94)),'<.001'),
 ('tap',((234,69),(1097,160)),'<.001'),
 ('hypertension',((559,73),(772,156)),'.004'),
 ('diabetes',((1095,192),(236,37)),'.563'),
 ('cancer',((1313,227),(18,2)),'.756'),
 ('lung',((1166,197),(165,32)),'.507'),
 ('heart',((1035,183),(296,46)),'.467'),
 ('stroke',((1277,220),(54,9)),'.928'),
 ('arthritis',((898,146),(433,83)),'.270'),
 ('lipids',((1083,203),(248,26)),'.007'),
 ('liver',((1271,222),(60,7)),'.317'),
 ('kidney',((1246,215),(85,14)),'.876'),
 ('gastrointestinal',((1066,170),(265,59)),'.044'),
 ('asthma',((1260,218),(71,11)),'.740'),
 ('hip',((1315,223),(16,6)),'.120'),
 ('vision',((324,35),(1007,194)),'.003'),
 ('hearing',((606,83),(725,146)),'.009'),
 ('depression',((975,104),(356,125)),'<.001'),
 ('pain',((1033,148),(298,81)),'<.001'),
 ('health',((295,74),(720,117),(316,38)),'.001'),
 ('disability',((1136,160),(195,69)),'<.001'),
 ('falls',((1133,182),(198,47)),'.030'),
 ('tooth_loss',((1199,177),(132,52)),'<.001'),
)

def r(x):
    return round(float(x), 10)

def possible_counts(n, percentage):
    p = Fraction(percentage)
    half = Fraction(1, 10**len(percentage.split('.')[1])) / 2
    return [j for j in range(n+1) if p-half <= Fraction(100*j,n) < p+half]

def split_check():
    nt,nv,pt=1560,668,229
    at,av,aa=possible_counts(nt,'17.2'),possible_counts(nv,'17.4'),possible_counts(nt+nv,'14.72')
    assert (at,av,aa)==([268,269],[116],[328])
    return {'text_train_candidates':at,'text_valid_candidates':av,'discussion_pooled_candidates':aa,
            'text_train_valid_total_combinations':[a+b for a,b in product(at,av)],
            'text_train_valid_pooled_percent':[r(Fraction(100*(a+b),nt+nv)) for a,b in product(at,av)],
            'table_train_k_n':[pt,nt], 'table_train_percent':r(Fraction(100*pt,nt)),
            'conditional_valid_k_n_from_table_and_discussion':[aa[0]-pt,nv],
            'conditional_valid_percent_from_table_and_discussion':r(Fraction(100*(aa[0]-pt),nv))}

def chisq_sf(stat, df):
    z=stat/2
    if df==1: return erfc(sqrt(z))
    if df==2: return exp(-z)
    if df==3: return erfc(sqrt(z)) + 2*sqrt(z/pi)*exp(-z)
    raise ValueError(df)

def fisher(rows):
    (a,b),(c,d)=rows
    n,r1,c1=a+b+c+d,a+b,a+c
    def mass(x): return comb(c1,x)*comb(n-c1,r1-x)
    m=mass(a)
    return sum(p for x in range(max(0,r1-(n-c1)),min(r1,c1)+1) if (p:=mass(x))<=m)/comb(n,r1)

def table_control():
    result={}
    for name, rows, p in T:
        margins=list(map(sum,zip(*rows)))
        assert margins==[1331,229]
        expected=[[sum(row)*v/sum(margins) for v in margins] for row in rows]
        chisq=sum((o-e)**2/e for row, erow in zip(rows,expected) for o,e in zip(row,erow))
        pearson=chisq_sf(chisq,len(rows)-1)
        do_fisher=len(rows)==2 and min(min(row) for row in expected)<5
        observed=fisher(rows) if do_fisher else pearson
        hit=observed<.001 if p=='<.001' else abs(observed-float(p))<.0005
        assert hit
        result[name]={'printed':p,'replay':r(observed),'test':'Fisher' if do_fisher else 'Pearson',
                      'n_negative_positive':margins,'levels':len(rows)}
    return {'replayed_rows':len(result),'rules':'Fisher for 2×2 min expected <5, otherwise Pearson',
            'exact_matches_at_printing':sum(1 for x in result.values()),'details':result}

def ls(x,y):
    ax,ay=mean(x),mean(y)
    b=sum((u-ax)*(v-ay) for u,v in zip(x,y))/sum((u-ax)**2 for u in x)
    return ay-b*ax,b

# Figures 1 and 2 printed tick/marker centre coordinates in pixels (zero-indexed).
F1_AX = {'A':[[245,353,461,570,678,786],669],
         'B':[[1134,1244,1354,1463,1573,1682],1563]}
# Narrow centre windows are from visually identified published marks, not cases.
F1_NAMES=('depression','IADL','tooth_loss','disability','sleep_6_to_8','age','ADL','DBP',
          'sleep_above_8','grip','social','alcohol','edu_primary','edu_middle','edu_high')
F1_FROZEN=[[685,714,1323,1596],[725,753,1323,1413],[765,793,1323,1399],[805,833,1323,1368],[845,873,1323,1361],[884,912,1323,1345],[924,952,1323,1333],[964,992,1323,1326],[1004,1032,1314,1323],[1044,1072,1309,1323],[1084,1112,1308,1323],[1123,1151,1282,1323],[1163,1191,979,1323],[1204,1230,601,1323],[1243,1271,563,1323]]
# Encoded reference order follows the original Table 2.
NOMO_R = {'points':[416.5,1519.5], 'total_points':[416.5,1519.5], 'lp':[526.5,1407.5],
          'probabilities':[[.1,.2,.3,.4,.5,.6,.7,.8,.9],[990.5,1055.5,1098.5,1134.5,1167,1199.5,1235,1277.5,1343]],
          'markers':{
              'Age_per_year':[416.5,1179.5,35,1.06],
              'Primary_vs_below_primary':[1397.5,1087.5,1,.29],
              'Middle_vs_below_primary':[1397.5,712.5,1,.06],
              'High_vs_below_primary':[1397.5,416.5,1,.04],
              'Alcohol_yes_vs_no':[534.5,416.5,1,.64],
              'SBP_per_mmHg':[416.5,794.5,140,1.01],
              'HGS_per_axis_unit':[1519.5,416.5,80,.97],
              'Depression_yes_vs_no':[416.5,716.5,1,2.06]}}

def load_image(path, key):
    from PIL import Image
    raw=Path(path).read_bytes()
    if sha256(raw).hexdigest()!=HASHES[key]:
        raise ValueError(f'{key} 的文件 SHA256 与已复算版不同')
    return Image.open(BytesIO(raw)).convert('RGB')

def extract_bars(img):
    assert img.size == (1788,1370),img.size
    pix=img.load()
    def xs(y):
        return [x for x in range(548,1625) if
                (p:=pix[x,y])[2]-p[0]>=28 and p[1]-p[0]>=10 and p[2]<150]
    runs=[]
    for y in range(665,1280):
        xx=xs(y)
        if len(xx)<3: continue
        if not runs or y>runs[-1][-1]+1: runs.append([])
        runs[-1].append(y)
    out=[]
    for a in runs:
        yl,yh=a[0],a[-1]
        if len(a)<8:continue
        xx=xs(a[len(a)//2])
        out.append([yl,yh,xx[0],xx[-1]])
    assert len(out)==15
    return out

def lasso(bars):
    ordinary_text=set(('age','education','sleep','social','ADL','IADL','grip','alcohol','SBP',
                       'depression','disability','self_rated_health','tooth_loss'))
    root=lambda n: ('sleep' if n.startswith('sleep_') else 'education' if n.startswith('edu_') else n)
    drawn=set(map(root,F1_NAMES))
    recovered={}
    for figure,(ticks,v) in F1_AX.items():
        a,b=ls([-8,-7,-6,-5,-4,-3],ticks)
        recovered[figure]=r(exp((v-a)/b))
    bz=1324
    assert len(bars)==len(F1_NAMES)
    sign={k:("+" if (v[2]+v[3])/2 > bz else "-") for k,v in zip(F1_NAMES,bars)}
    return {'printed_lambda':.017,'vertical_dashes_backsolve':recovered,'panel_C_rows':list(F1_NAMES),
            'panel_C_bar_bounds_y0_y1_x0_x1':bars,'signs':sign,'drawn_denominator_parameters':len(bars),
            'unique_unexpanded_plot_variables':len(drawn),'text_variables_count':len(ordinary_text),
            'plot_only':sorted(drawn-ordinary_text),'text_only':sorted(ordinary_text-drawn),
            'figure_caption_risk_coeff_sign':'negative',
            'same_direction_as_table2':['depression','age','grip','alcohol','edu_primary','edu_middle','edu_high']}

def nomogram():
    q=NOMO_R
    var=q['points'][1]-q['points'][0]; tot=q['total_points'][1]-q['total_points'][0]
    lp=q['lp'][1]-q['lp'][0]
    # Conversion from predictor-row pixels to printed linear-predictor units.
    scale=lambda d,a,b: (100/350)*(b/a)*(11/d)
    s=scale(lp,var,tot)
    pad=2 # conservative independent ±2px error per read anchor
    scales=[scale(lp+i,var+j,tot+k) for i,j,k in product((-2*pad,2*pad),repeat=3)]
    result={}
    for name,(v1,v2,u,reported) in q['markers'].items():
        raw_delta=v2-v1
        or_range=sorted(exp(g*h/u) for g,h in product((min(scales),max(scales)),
                                                   (raw_delta-2*pad,raw_delta+2*pad)))
        pri=(reported-.005,reported+.005)
        match=max(pri[0],or_range[0])<=min(pri[1],or_range[-1])
        result[name]={'figure_or':r(exp(raw_delta*s/u)), 'figure_or_pixel_range':[r(or_range[0]),r(or_range[-1])],
                      'reported_or':reported,'reported_rounding_range':list(map(r,pri)),
                      'geometrically_compatible':match, 'coefficient_plot':r(raw_delta*s/u),
                      'coefficient_table_central':r(log(reported)), 'points_delta':r(raw_delta*100/var)}
    px=[q['lp'][0]+(log(p/(1-p))+8)*lp/11 for p in q['probabilities'][0]]
    # Hypothetical two complete input profiles: all remaining terms held equal.
    # B: primary school vs A below primary, B depression Yes vs A No, B is 4 years older.
    def odds_profile(key):
        ee=[result[n][key] for n in ('Primary_vs_below_primary','Depression_yes_vs_no','Age_per_year')]
        return [r(ee[0][i]*ee[1][i]*ee[2][i]**4) for i in (0,1)]
    rank = {
        'A':'age 70, below primary, no depression; all other predictors shared',
        'B':'age 74, primary, depression; all other predictors shared',
        'B_over_A_table_OR':r(.29*2.06*1.06**4),
        'B_over_A_from_figure_OR':r(exp(sum(result[n]['coefficient_plot']*j for n,j in
             [('Primary_vs_below_primary',1),('Depression_yes_vs_no',1),('Age_per_year',4)]))),
        'B_over_A_table_OR_rounding_bounds':odds_profile('reported_rounding_range'),
        'B_over_A_figure_OR_pixel_bounds':odds_profile('figure_or_pixel_range'),
    }
    assert rank['B_over_A_table_OR_rounding_bounds'][1]<1<rank['B_over_A_figure_OR_pixel_bounds'][0]
    return {'geometries':q,'pixel_error_per_anchor':pad,'comparisons':result,'synthetic_rank_reversal':rank,
            'matching_OR_rows':sum(x['geometrically_compatible'] for x in result.values()),
            'axis_logistic_points_control_count':len(px),'axis_logistic_x_max_abs_residual':r(max(abs(a-b) for a,b in zip(px,q['probabilities'][1])))}

DCA_AX = {'C':[[1507,1632,1758,1884,2009],[50,147,245,342,439]],
          'F':[[1503,1629,1756,1883,2010],[726,823,921,1018,1116]]}
DCA_FROZEN = {"C":[[1532,125.5],[1536,137.5],[1544,160.5],[1548,173.5],[1552,185.5],[1556,197.5],[1560,210.5],[1564,223],[1568,235.5],[1572,250],[1576,262],[1580,275.5],[1584,289.5],[1588,303],[1592,317],[1596,332]],"F":[[1528,798.5],[1532,810.5],[1540,833.5],[1544,845.5],[1548,857.5],[1552,869.5],[1556,882.5],[1560,894.5],[1564,907.5],[1572,933.5],[1576,947],[1580,960.5],[1584,974.5],[1588,988],[1592,1002.5]]}

def extract_dca(img):
    assert img.size==(2040,1306),img.size
    pix=img.load();out={}
    for label,(xt,yt) in DCA_AX.items():
        x0,sx=ls([0,.2,.4,.6,.8],xt); y0,sy=ls([.15,.10,.05,0,-.05],yt)
        vv=[]
        for x in range(round(x0+.04*sx),round(x0+.145*sx),4):
            if min(abs(x-v) for v in xt)<4:continue
            t=(x-x0)/sx
            yy=sorted(round(y0+sy*(p-t)/(1-t)) for p in (.10,.205))
            hits=[]
            for y in range(yy[0],yy[1]+1):
                d=pix[x,y]; m=sum(d)/3
                if max(d)-min(d)<=10 and 105<=m<=216 and min(abs(y-v) for v in yt)>3:
                    hits.append(y)
            if len(hits)>=2 and max(hits)-min(hits)<=6:
                vv.append([x,median(hits)])
        out[label]=vv
    return out

def dca(centres):
    out={}
    for k,(n,j,pc) in {'C':(1560,229,'.172'),'F':(668,99,'.174')}.items():
        xt,yt=DCA_AX[k]
        x0,sx=ls([0,.2,.4,.6,.8],xt);y0,sy=ls([.15,.10,.05,0,-.05],yt)
        q=lambda x,y: ((x-x0)/sx)+((y-y0)/sy)*(1-((x-x0)/sx))
        pp=[q(x,y) for x,y in centres[k]]
        assert len(pp)>=12
        def predicted_y(p,t): return y0+sy*(p-t)/(1-t)
        def errs(p): return [abs(y-predicted_y(p,(x-x0)/sx)) for x,y in centres[k]]
        z=[]
        # Sensitivity: ±2 px per observed trace centre and endpoint (0, .8; -.05,.15).
        # Both spanning anchors are used; every corner evaluated independently for each trace.
        for x,y in centres[k]:
            for a,b,c,d,e in product((-2,2),repeat=5):
                xp0,xp8=xt[0]+a,xt[-1]+b
                yp15,ym05=yt[0]+c,yt[-1]+d
                t=.8*(x-xp0)/(xp8-xp0)
                bn=.15-.2*(y+e-yp15)/(ym05-yp15)
                z.append(t+(1-t)*bn)
        out[k]={'trace_centres':centres[k],'count':len(pp),'all_baseline_prevalence_median':r(median(pp)),
                 'range_central_geometry':list(map(r,[min(pp),max(pp)])),
                 'outer_envelope_allowing_two_pixels_per_anchor':list(map(r,[min(z),max(z)])),
                 'target_from_table_or_discussion':f'{j}/{n}',
                 'pixel_residual_using_table_discussion_median':r(median(errs(j/n))),
                 'pixel_residual_using_section_2_1_median':r(median(errs(float(pc)))),
                 'weighted_or_rescaled_values_not_assumed':'ordinary unweighted opt-in net benefit'}
    return out

def optional_checks(args):
    a=extract_bars(load_image(args.fig1,'fig1')) if args.fig1 else F1_FROZEN
    if args.fig1 and F1_FROZEN: assert a==F1_FROZEN
    if args.fig2:
        im=load_image(args.fig2,'fig2')
        assert im.size==(1554,1110),im.size
        # Verify horizontal dark strokes at known y and coloured grid/axis intersections.
        pix=im.load()
        def check(x,y,rad=3):
            return any(max(pix[i,j])<95 for i in range(round(x)-rad,round(x)+rad+1)
                       for j in range(y-rad,y+rad+1))
        assert all(check(x,y) for y,p in [(49,'points'),(837,'total_points'),(950,'lp')]
                   for x in NOMO_R[p])
        assert all(check(x,1062) for x in NOMO_R['probabilities'][1])
        for label,(x1,x2,_,_) in NOMO_R['markers'].items():
            y={'Age':499,'Primary':612,'Middle':612,'High':612,'Alcohol':161,
               'SBP':274,'HGS':725,'Depression':387}[label.split('_')[0]]
            assert all(check(x,y) for x in (x1,x2)),label
    c=extract_dca(load_image(args.fig3,'fig3')) if args.fig3 else DCA_FROZEN
    if args.fig3 and DCA_FROZEN: assert c==DCA_FROZEN
    return a,c

def main():
    p=argparse.ArgumentParser()
    for x in HASHES:p.add_argument('--'+x)
    p.add_argument('--extract',action='store_true',help=argparse.SUPPRESS)
    a=p.parse_args()
    bars,centres=optional_checks(a)
    if a.extract:
        dump({'bars':bars,'dca_centres':centres},sys.stdout,indent=2)
    else:
        dump({'cohort':split_check(),'table_1_positive_control':table_control(),'fig_1_lasso':lasso(bars),
              'fig_2_nomogram':nomogram(),'fig_3_dca':dca(centres)},
             sys.stdout,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)
    sys.stdout.write('\n')

if __name__=='__main__':
    main()
