#!/usr/bin/env python3
"""Reproduce published aggregate checks; --online or --raw-dir authenticates public originals.
No patient records enter the analysis. PNG analysis needs NumPy and Pillow only in source mode.
"""
import argparse
import concurrent.futures
import hashlib
from html import unescape
import io
import itertools
import json
import math
from pathlib import Path
import re
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
ADJ = [2.901, 21.462, 2.558]  # CA19-9 high, T3–4, N1–2
ROWS = [
    ['50–69', ['0.963','0.539','1.720','0.898'], None],
    ['≥70', ['0.842','0.442','1.604','0.601'], None],
    ['性别（女）', ['0.650','0.406','1.039','0.071'], None],
    ['PLR150–299', ['1.616','1.008','2.592','0.046'], ['1.186','0.716','1.963','0.507']],
    ['PLR≥300', ['3.879','1.757','8.565','<0.001'], ['1.205','0.518','2.801','0.664']],
    ['TB升高', ['1.547','0.960','2.491','0.072'], None],
    ['CA19-9升高', ['3.748','2.282','6.156','<0.001'], ['2.901','1.683','5.001','<0.001']],
    ['CEA升高', ['2.809','1.645','4.797','<0.001'], ['1.227','0.677','2.223','0.499']],
    ['神经侵犯', ['3.519','2.123','5.834','<0.001'], ['1.633','0.844','3.159','0.145']],
    ['脉管癌栓', ['2.556','1.520','2.498','<0.001'], ['0.696','0.373','1.300','0.255']],
    ['T3~T4分期', ['40.760','9.878','168.200','<0.001'], ['21.462','4.856','94.856','<0.001']],
    ['N1~N2分期', ['9.057','5.071','16.180','<0.001'], ['2.558','1.361','4.807','0.003']],
    ['低/中低分化', ['2.853','1.804','4.513','<0.001'], ['1.348','0.778','2.338','0.287']],
    ['NLR2.5–4.9', ['1.399','0.835','2.343','0.202'], None],
    ['NLR≥5.0', ['1.683','0.939','3.014','0.080'], None]
]
FU_N = [234,138,49,65]
FU = {
    '性别': {'stat':1.34,'rows':[[75,52,16,21],[159,86,33,44]]},
    '病理分型': {'stat':11.50,'rows':[[193,95,42,50],[39,42,7,15]]},
    '组织学分化': {'stat':15.44,'rows':[[82,70,25,33],[120,51,20,30],[24,13,2,2]]},
    '血管侵犯': {'stat':119.69,'rows':[[0,0,7,22],[234,138,42,43]]},
    '神经浸润': {'stat':38.95,'rows':[[14,11,13,19],[220,127,36,46]]},
    'T分期': {'stat':255.57,'rows':[[18,13,1,1],[216,124,40,21],[0,1,8,43]]},
    'N分期': {'stat':25.34,'rows':[[171,73,29,31],[44,44,16,21],[19,21,4,13]]},
}
# Frozen raster readings: x increases rightward; y downward, zero-based.
# Top score, CA, T, N, total score: [row, first dark x, last dark x].
AXES = [[45,182,900],[150,182,388],[253,182,900],[358,182,405],[461,182,900]]
P_TICKS = [
    [376,470.5,530,576,614,649.5,685,721.5,767],
    [314.5,410,469,515,554,589,624,661,706],
    [276.5,372,431,477,515.5,551,586,623,668],
]
# The printed x ticks at 0 and 1; y of the printed 'treat none' zero line;
# centre of local search; sample x; y calibration using two labeled ticks;
# the inner crossing bracket and a grey treatment-all sample y (both re-read online).
DCA = [
    dict(t=1,x0=130,x1=616.5,y_axis_x=115,y0=218,roi=419,sample_x=227,
         y_calibration=[[.6,25],[0.,218]],bracket=[415,421],sample_y=59.5),
    dict(t=2,x0=798,x1=1290,y_axis_x=788,y0=178,roi=937,sample_x=850,
         y_calibration=[[.05,124],[-.05,234.5]],bracket=[934,940],sample_y=73.5),
    dict(t=3,x0=1471,x1=1963,y_axis_x=1461,y0=201,roi=1738,sample_x=1573,
         y_calibration=[[.05,169],[-.05,234.5]],bracket=[1734,1741],sample_y=79.5),
]

def rnd(x):
    return round(float(x),10)

def ibox(v,d=0.0005):
    return (v-d,v+d)

def pdiff(interval1,interval2):
    return max(interval1[0],interval2[0])<=min(interval1[1],interval2[1])

def wald(row):
    h,l,u=map(float,row[:3])
    hbox,lbox,ubox=map(ibox,(h,l,u))
    gl,gu=math.sqrt(lbox[0]*ubox[0]),math.sqrt(lbox[1]*ubox[1])
    se=lambda low,high:(math.log(high)-math.log(low))/(2*1.959963984540054)
    w=lambda hh,low,high:math.erfc(abs(math.log(hh))/se(low,high)/math.sqrt(2))
    ps=[w(*a) for a in itertools.product(hbox,lbox,ubox)]
    return dict(published=row,estimate_between_rounded_bounds=hbox[1]>=lbox[0] and hbox[0]<=ubox[1],
        log_wald_centre=rnd(math.sqrt(l*u)),hazard_log_symmetric_after_rounding=pdiff(hbox,(gl,gu)),
        p_at_printed_HR_and_span=float(format(w(h,l,u),'.9g')),
        CI_implied_p_range=[float(format(p,'.9g')) for p in (min(ps),max(ps))],
        printed_p_marginally_compatible=(min(ps)<.001 if row[3]=="<0.001" else pdiff((min(ps),max(ps)),ibox(float(row[3])))))

def points(x0,x,x1):
    return 100*(x-x0)/(x1-x0)

def model_points():
    _,x0,x1=AXES[0]
    y,tx0,tx1=AXES[-1]
    pobs=[points(x0,AXES[i][-1],x1) for i in (1,2,3)]
    pth=[100*math.log(h)/math.log(ADJ[1]) for h in ADJ]
    obsbox=[]
    theo=[]
    for i,(a,h) in enumerate(zip(pobs,ADJ)):
        x=x0+(x1-x0)*a/100
        vv=[points(*v) for v in itertools.product(ibox(x0,3),ibox(x,3),ibox(x1,3))]
        obsbox.append([rnd(min(vv)),rnd(max(vv))])
        vs=[100] if i==1 else [100*math.log(m)/math.log(t) for m,t in itertools.product(ibox(h),ibox(ADJ[1]))]
        theo.append([rnd(min(vs)),rnd(max(vs))])
    fits=[]
    for c in P_TICKS:
        x=[1.8*points(tx0,v,tx1) for v in c]
        y=[math.log(-math.log(p/10)) for p in range(9,0,-1)]
        xm=sum(x)/9
        ym=sum(y)/9
        b=sum((xx-xm)*(yy-ym) for xx,yy in zip(x,y))/sum((xx-xm)**2 for xx in x)
        a=ym-b*xm
        # Analytic extent by allowing each of the two .9/.1 ticks and both 0/180 x anchors ±3 px.
        ext=[(y[-1]-y[0])*(xR-xL)/(180*(u-l)) for l,u,xL,xR in itertools.product(
            ibox(c[0],3),ibox(c[-1],3),ibox(tx0,3),ibox(tx1,3))]
        fits.append(dict(log_hazard_slope_per_point=rnd(b),log_hazard_intercept=rnd(a),
                         x_points=list(map(rnd,x)),max_abs_log_hazard_residual=rnd(max(abs(yy-(a+b*xx)) for xx,yy in zip(x,y))),
                         HR_implied_by_100_points=rnd(math.exp(100*b)),
                         HR_range_extreme_tick_pair_pm3px=[rnd(math.exp(100*min(ext))),rnd(math.exp(100*max(ext)))],
                         implied_RFS_for_CA_only_and_N_only=[rnd(math.exp(-math.exp(a+b*v))) for v in (pobs[0],pobs[2])]))
    return dict(order=['CA19-9 high','T3–4','N1–2'],top_total_axes=AXES,
                published_Table1_HR=ADJ,from_Table1_log_HR_scaled_to_T100=list(map(rnd,pth)),
                table_HR_rounding_envelopes=theo,figure_points=list(map(rnd,pobs)),figure_points_envelopes_pm3px=obsbox,
                figure_CA_max_below_N_min=obsbox[0][1]<obsbox[2][0],
                Table1_CA_min_above_N_max=theo[0][0]>theo[2][1],calibration_tick_x=P_TICKS,
                complementary_log_log_RFS=fits)
def nb(q,t,scale=1):
    return scale*(q-(1-q)*t/(1-t))

def dca_panel(p):
    a,b=p['x0'],p['x1']
    t=(p['sample_x']-a)/(b-a)
    xy=[(v-a)/(b-a) for v in p['bracket']]
    bb=[(v-x0)/(x1-x0) for v,x0,x1 in itertools.product(
         (p['bracket'][0]-3,p['bracket'][1]+3),ibox(a,2),ibox(b,2))]
    (hi,yhi),(lo,ylo)=p['y_calibration']
    def from_ticks(x0,x1,x,y1,y2,y):
        s=(x-x0)/(x1-x0)
        net=hi+(lo-hi)*(y-y1)/(y2-y1)
        return s,net,s+(1-s)*net
    net=from_ticks(a,b,p['sample_x'],yhi,ylo,p['sample_y'])
    qvalues=[from_ticks(*v)[2] for v in itertools.product(ibox(a,2),ibox(b,2),ibox(p['sample_x'],1),
                                                         ibox(yhi,2),ibox(ylo,2),ibox(p['sample_y'],3))]
    return {**p,'crossing_in_raw_bracket':[rnd(x) for x in xy],'crossing_pm_x_tick_2_pixel_inner_3':[rnd(min(bb)),rnd(max(bb))],
            'sample_threshold_and_raw_NB':[rnd(x) for x in net[:2]],'prevalence_inferred_from_NB_at_sample':rnd(net[2]),
            'sample_prevalence_interval':[rnd(min(qvalues)),rnd(max(qvalues))],
            'zero_and_nonzero_formula_overlap':pdiff((min(qvalues),max(qvalues)),(min(bb),max(bb)))}

def monotone_possible(bounds):
    assert all(v[0]<=v[1] for v in bounds)
    floor=-1
    for lo,hi in bounds:
        floor=max(floor,lo)
        if floor>hi:return False
    return True

def decision_curves():
    pp=list(map(dca_panel,DCA))
    rr=[x['crossing_pm_x_tick_2_pixel_inner_3'] for x in pp]
    z=[]
    for flip in itertools.product([False,True],repeat=3):
        box=[(1-hi,1-lo) if f else (lo,hi) for (lo,hi),f in zip(rr,flip)]
        z.append(dict(flip_event_label=flip,
                      cumulative_recurrence_nondecreasing_possible=monotone_possible(box)))
    grid=[q/118 for q in range(79)]
    npos=[[round(q*118) for q in grid if low<=q<=high] for low,high in rr]
    bt=[(3,4,10),(5,3,10),(6,2,10)] # diagnosed by t, known negative through t, total examined, synthetic
    missing=[x/(x+y) for x,y,total in bt]
    assert missing==sorted(missing)
    ctrl={str(q):[rnd(nb(q,q,s)) for s in (0.4,1.0,1.8)] for q in (.21,.44,.71)}
    assert all(val==[0,0,0] for val in ctrl.values())
    return dict(panels=pp,within_fixed_cohort_all_recurrence_possible=monotone_possible(rr),
        within_fixed_cohort_all_RFS_possible=monotone_possible(rr[::-1]),sign_switch_sensitivity=z,
        crude_event_counts_if_exactly_118_complete_cases_up_to_78_events=npos,
        synthetic_control=dict(scaled_zeroes=ctrl,known_status_count_triples=bt,known_status_positive_fraction=missing))

def chisq(data):
    r=list(map(sum,data))
    c=list(map(sum,zip(*data)))
    n=sum(r)
    return sum((o-e)**2/e for i,row in enumerate(data) for j,o in enumerate(row) if (e:=r[i]*c[j]/n)>0)
def fu_controls():
    d={}
    for k,info in FU.items():
        source=info['rows']
        calc=chisq(source)
        d[k]={**info,'per_type_analysed':list(map(sum,zip(*source))), 'Pearson_uncorrected':rnd(calc),
              'Pearson_rounded_matches':round(calc,2)==info['stat']}
    return dict(group_totals=FU_N,stage_totals=list(map(sum,FU['T分期']['rows'])),
                four_type_Pearson_tests=d,number_matching=sum(x['Pearson_rounded_matches'] for x in d.values()),
                comparison_lineage=dict(Fu_n=sum(FU_N),Zhang_parent=1059,Zhang_Tis_T1=81,
                    Zhang_types=[345,331,122,180],Zhang_type_subtotal=sum([345,331,122,180]),
                    Zhang_medians_months=[48,21,16,11],Fu_medians_months=[44.7,18.5,17.0,10.0],
                    institution_fund_reference='XJTU1AF-CRF-2018-022'))

def parse_tables(data):
    tabs=[]
    for source in re.findall(r'<table class="table mag-abstract-t_Body".*?</table>',data.decode('utf8'),re.S):
        tab=[]
        for r in re.findall(r'<tr[^>]*>(.*?)</tr>',source,re.S):
            tab.append([' '.join(unescape(re.sub(r'<[^>]+>','',c)).split()) for c in re.findall(r'<t[dh](?:\s[^>]*)?>(.*?)</t[dh]>',r,re.S)])
        if tab not in tabs:tabs.append(tab)
    return tabs
def verify_html(s, f):
    [tb]=parse_tables(s)
    all_rows=[r for r in tb if len(r)==7 and r[1]]
    assert len(all_rows)==len(ROWS)
    for i,(row,(_,uni,multi)) in enumerate(zip(all_rows,ROWS)):
        assert [row[1],*row[2].split('~'),row[3]]==uni,(i,row)
        assert ([row[4],*row[5].split('~'),row[6]] if row[4] else None)==multi,(i,row)
    assert all(term in s.decode('utf8') for term in ('118例','复发78例','0.828','0.90、0.97、0.99'))
    ts, ts2 = parse_tables(f)
    ix={r[0]:r for r in ts}
    prefix=lambda label:next(r for r in ts if r[0].startswith(label))
    for k in FU:
        assert float(prefix(k)[5].split('=')[-1])==FU[k]['stat'],k
    for col in range(1,5):
        def count(label):return int(re.match(r'\d+',ix[label][col])[0])
        for name, labels in [('病理分型',['腺癌','非腺癌']),('组织学分化',['低分化','中分化','高分化']),
                             ('T分期',['T2','T3','T4']),('N分期',['N0','N1','N2'])]:
            assert [count(x) for x in labels]==[row[col-1] for row in FU[name]['rows']]
        for label in ('血管侵犯','神经浸润'):
            assert int(re.match(r'\d+',prefix(label)[col])[0])==FU[label]['rows'][0][col-1]
        assert list(map(int,prefix('性别')[col].split('/')))==[row[col-1] for row in FU['性别']['rows']]
    subcounts=[int(x[1]) for x in ts2 if x[1] and x[1].isdigit()]
    assert [sum(subcounts[i:i+2]) for i in range(0,8,2)]==FU_N
    assert 'XJTU1AF-CRF-2018-022' in f.decode('utf8')
def runs(ii):
    out=[]
    for j in map(int,ii):
        if out and j==out[-1][-1]+1:out[-1].append(j)
        else:out.append([j])
    return out
def verify_images(f1,f4):
    import numpy as np
    from PIL import Image
    def gray(b):
        return np.asarray(Image.open(io.BytesIO(b)).convert("RGB")).mean(2)
    a=gray(f1)
    assert a.shape==(824,957)
    for y,x0,x1 in AXES:
        r=max(runs(np.flatnonzero((a[y]<160)&(np.arange(a.shape[1])>=170))),key=len)
        assert [r[0],r[-1]]==[x0,x1],(y,r[0],r[-1])
    for y,ticks in zip((566,674,779),P_TICKS):
        r=runs(np.flatnonzero((a[y]<185)&(np.arange(a.shape[1])>=260)&(np.arange(a.shape[1])<=785)))
        z=list(map(float,map(np.median,r)))
        assert z==ticks,(y,z)
    a=gray(f4)
    assert a.shape==(363,2019)
    for p in DCA:
        x0,x1=p['x0'],p['x1']
        xt=runs(np.flatnonzero((a[244]<165)&(np.arange(a.shape[1])>=x0-1)&(np.arange(a.shape[1])<=x1+1)))
        assert len(xt)==6 and [np.median(xt[0]),np.median(xt[-1])]==[x0,x1],(p['t'],xt)
        assert (a[p['y0'],round(x1)-110:round(x1)-18]<25).mean()>.85
        for _,yt in p['y_calibration']:
            yy,xx=round(yt),p['y_axis_x']
            assert (a[yy-1:yy+2,xx-15:xx]<175).sum(1).max()>=8
        near=lambda x,eps:np.flatnonzero((abs(a[:,x]-150)<=eps)&(abs(np.arange(a.shape[0])-p['y0'])<62))
        for eps in (1,2,4):
            pairs=[(x,float(np.median(v))) for x in range(p['roi']-36,p['roi']+18) if len(v:=near(x,eps))]
            hi=max(x for x,y in pairs if y<p['y0']-3)
            lo=min(x for x,y in pairs if y>p['y0']+3)
            # Crossing can obscure grey pixels; the frozen bracket includes the nearest clean
            # grey columns on each side. Exact checks allow adjacent-channel antialiasing ±1 px.
            assert abs(hi-p['bracket'][0])<=1 and abs(lo-p['bracket'][1])<=1,(p['t'],eps,hi,lo)
            x=p['sample_x']
            sy=np.flatnonzero((abs(a[:,x]-150)<=eps)&(np.arange(a.shape[0])>=30)&(np.arange(a.shape[0])<150))
            assert float(np.median(sy))==p['sample_y'],(p['t'],eps,sy.tolist())
def provenance_checks(opt):
    src=json.loads((HERE/'sources.json').read_text())
    def get(key):
        obj=src['primary_snapshots'][key]
        if opt.raw_dir:
            b=(opt.raw_dir/key).read_bytes()
        else:
            for attempt in range(2):
                try:
                    with urlopen(Request(obj['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=14) as r:
                        b=r.read()
                    break
                except OSError:
                    if attempt:raise
        if key.endswith('.png'):
            assert hashlib.sha256(b).hexdigest()==obj['sha256'],key
        return b
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        a,b,c,d=pool.map(get,('tan.html','fu.html','tan-f1.png','tan-f4.png'))
    verify_html(a,b)
    verify_images(c,d)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group()
    g.add_argument('--raw-dir',type=Path)
    g.add_argument('--online',action='store_true')
    opt=p.parse_args()
    if opt.online or opt.raw_dir:provenance_checks(opt)
    rows=[dict(variable=n,univ=wald(u),**({'multiv':wald(m)} if m else {})) for n,u,m in ROWS]
    fits=[r[k] for r in rows for k in ('univ','multiv') if k in r]
    h,l,u=(float(x) for x in ROWS[9][1][:3])
    print(json.dumps({
         'primary_DCA':decision_curves(),
         'primary_nomogram':model_points(),
         'primary_Cox_Table1':dict(rows=rows,number_of_HR_CIs=len(fits),
             interval_contains_HR_count=sum(x['estimate_between_rounded_bounds'] for x in fits),
             log_symmetry_compatible_count=sum(x['hazard_log_symmetric_after_rounding'] for x in fits),
             Wald_P_marginally_compatible_count=sum(x['printed_p_marginally_compatible'] for x in fits),
             emboli_univ_HR_minus_upper=rnd(h-u),upper_if_HR_and_lower_fixed=rnd(h*h/l)),
         'Fu_same_issue_positive_controls':fu_controls(),
         },ensure_ascii=False,indent=2))
if __name__=='__main__':
    main()
