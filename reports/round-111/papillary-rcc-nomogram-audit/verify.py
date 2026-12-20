#!/usr/bin/env python3
"""Replay the published aggregate tables and coordinate checks, without SEER records."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from scipy.stats import chi2

N = [11396, 7977, 3419]
TABLE1 = json.loads(r'''{
 "年龄":[["< 65岁",6357,4433,1914,55.8,55.7,56,"0.738"],["≥65岁",5039,3534,1505,44.2,44.3,44,""]],
 "人种":[["白人",7796,5449,2347,68.4,68.3,68.6,"0.855"],["黑人",3226,2269,957,28.3,28.4,28,""],["其它",374,259,115,3.3,3.2,3.4,""]],
 "性别":[["男",8733,6100,2633,76.6,76.5,77,"0.532"],["女",2663,1877,786,23.4,23.5,23,""]],
 "Fuhrman分级":[["Ⅰ",1403,963,440,12.3,12.1,12.9,"0.136"],["Ⅱ",6004,4169,1835,52.7,52.3,53.7,""],["Ⅲ",3535,2595,1040,31.9,32.5,30.4,""],["Ⅳ",354,250,104,3.3,3.1,3,""]],
 "肿瘤位置":[["左肾",5679,3981,1698,49.8,49.9,49.7,"0.813"],["右肾",5717,3996,1721,50.2,50.1,50.3,""]],
 "T分期":[["T1",8875,6206,2669,77.9,77.8,78.1,"0.915"],["T2",1270,896,374,11.1,11.2,10.9,""],["T3",1209,844,365,10.6,10.6,10.7,""],["T4",42,31,11,0.4,0.4,0.3,""]],
 "N分期":[["N0",10999,7707,3292,96.5,96.6,96.3,"0.494"],["N1",220,146,74,1.9,1.8,2.2,""],["N2",177,124,53,1.6,1.6,1.6,""]],
 "M分期":[["M0",11133,7789,3344,97.7,97.6,97.8,"0.595"],["M1",263,188,75,2.3,2.4,2.2,""]],
 "肿瘤大小(mm)":[["<40",6194,4303,1891,54.4,53.9,55.3,"0.335"],["40~77",3705,2626,1079,32.5,32.9,31.6,""],[">77",1497,1048,449,13.1,13.2,13.1,""]],
 "手术方式":[["未手术",213,138,75,1.9,1.7,2.2,"0.375"],["部分切除",5025,3512,1513,44.1,44,44.3,""],["单纯切除",922,659,263,8.1,8.3,7.7,""],["根治切除",4826,3387,1439,42.3,42.5,42.1,""],["其它方式",410,281,129,3.6,3.5,3.8,""]]
}''')
TABLE2 = json.loads(r'''[
 ["年龄","≥65岁","OS_univ",2.267,2.073,2.479,"<0.001"],
 ["年龄","≥65岁","OS_multiv",2.22,2.028,2.43,"<0.001"],
 ["年龄","≥65岁","CSS_univ",1.845,1.604,2.122,"<0.001"],
 ["年龄","≥65岁","CSS_multiv",1.806,1.567,2.082,"<0.001"],
 ["人种","黑人","OS_univ",0.999,0.906,1.102,"0.987"],
 ["人种","黑人","CSS_univ",0.877,0.747,1.031,"0.112"],
 ["人种","其他","OS_univ",0.885,0.679,1.153,"0.366"],
 ["人种","其他","CSS_univ",1.381,0.986,1.934,"0.061"],
 ["性别","女","OS_univ",0.862,0.775,0.96,"0.007"],
 ["性别","女","OS_multiv",0.81,0.728,0.903,"<0.001"],
 ["性别","女","CSS_univ",0.873,0.737,1.035,"0.117"],
 ["Fuhrman分级","Ⅱ","OS_univ",1.079,0.931,1.252,"0.313"],
 ["Fuhrman分级","Ⅱ","OS_multiv",1.102,0.948,1.28,"0.206"],
 ["Fuhrman分级","Ⅱ","CSS_univ",1.298,0.973,1.731,"0.076"],
 ["Fuhrman分级","Ⅱ","CSS_multiv",1.26,0.941,1.687,"0.121"],
 ["Fuhrman分级","Ⅲ","OS_univ",1.517,1.303,1.766,"<0.001"],
 ["Fuhrman分级","Ⅲ","OS_multiv",1.284,1.096,1.504,"0.002"],
 ["Fuhrman分级","Ⅲ","CSS_univ",2.796,2.105,3.714,"<0.001"],
 ["Fuhrman分级","Ⅲ","CSS_multiv",1.834,1.363,2.468,"<0.001"],
 ["Fuhrman分级","Ⅳ","OS_univ",3.403,2.734,4.236,"<0.001"],
 ["Fuhrman分级","Ⅳ","OS_multiv",1.807,1.428,2.285,"<0.001"],
 ["Fuhrman分级","Ⅳ","CSS_univ",8.997,6.436,12.578,"<0.001"],
 ["Fuhrman分级","Ⅳ","CSS_multiv",2.549,1.77,3.67,"<0.001"],
 ["肿瘤位置","右肾","OS_univ",0.932,0.854,1.017,"0.113"],
 ["肿瘤位置","右肾","CSS_univ",0.845,0.736,0.971,"0.017"],
 ["肿瘤位置","右肾","CSS_multiv",0.889,0.774,1.023,"0.100"],
 ["T分期","T2","OS_univ",1.563,1.374,1.778,"<0.001"],
 ["T分期","T2","OS_multiv",0.752,0.613,0.923,"0.006"],
 ["T分期","T2","CSS_univ",3.067,2.536,3.708,"<0.001"],
 ["T分期","T2","CSS_multiv",1.057,0.797,1.402,"0.702"],
 ["T分期","T3","OS_univ",2.741,2.447,3.071,"<0.001"],
 ["T分期","T3","OS_multiv",1.295,1.112,1.507,"0.001"],
 ["T分期","T3","CSS_univ",6.722,5.737,7.875,"<0.001"],
 ["T分期","T3","CSS_multiv",2.058,1.643,2.578,"<0.001"],
 ["T分期","T4","OS_univ",10.855,7.377,16.059,"<0.001"],
 ["T分期","T4","OS_multiv",1.87,1.229,2.846,"0.003"],
 ["T分期","T4","CSS_univ",30.578,19.852,47.1,"<0.001"],
 ["T分期","T4","CSS_multiv",2.761,1.7,4.485,"<0.001"],
 ["N分期","N1","OS_univ",6.572,5.37,8.042,"<0.001"],
 ["N分期","N1","OS_multiv",2.115,1.667,2.666,"<0.001"],
 ["N分期","N1","CSS_univ",13.908,11.031,17.536,"<0.001"],
 ["N分期","N1","CSS_multiv",2.553,1.937,3.365,"<0.001"],
 ["N分期","N2","OS_univ",8.283,6.792,10.101,"<0.001"],
 ["N分期","N2","OS_multiv",2.646,2.082,3.363,"<0.001"],
 ["N分期","N2","CSS_univ",19.466,15.651,24.211,"<0.001"],
 ["N分期","N2","CSS_multiv",3.155,2.396,4.154,"<0.001"],
 ["M分期","M1","OS_univ",10.61,9.003,12.504,"<0.001"],
 ["M分期","M1","OS_multiv",3.593,2.911,4.435,"<0.001"],
 ["M分期","M1","CSS_univ",23.352,19.391,28.121,"<0.001"],
 ["M分期","M1","CSS_multiv",4.496,3.511,5.758,"<0.001"],
 ["肿瘤大小(mm)","40~77","OS_univ",1.985,1.665,2.366,"<0.001"],
 ["肿瘤大小(mm)","40~77","OS_multiv",1.172,1.054,1.304,"0.003"],
 ["肿瘤大小(mm)","40~77","CSS_univ",1.495,1.353,1.65,"<0.001"],
 ["肿瘤大小(mm)","40~77","CSS_multiv",1.231,1.017,1.49,"0.033"],
 ["肿瘤大小(mm)",">77","OS_univ",6.29,5.3,7.465,"<0.001"],
 ["肿瘤大小(mm)",">77","OS_multiv",1.701,1.401,2.067,"<0.001"],
 ["肿瘤大小(mm)",">77","CSS_univ",2.624,2.34,2.942,"<0.001"],
 ["肿瘤大小(mm)",">77","CSS_multiv",2.134,1.631,2.793,"<0.001"],
 ["手术方式","部分切除","OS_univ",0.15,0.118,0.191,"<0.001"],
 ["手术方式","部分切除","OS_multiv",0.229,0.178,0.294,"<0.001"],
 ["手术方式","部分切除","CSS_univ",0.091,0.062,0.133,"<0.001"],
 ["手术方式","部分切除","CSS_multiv",0.159,0.106,0.239,"<0.001"],
 ["手术方式","单纯切除","OS_univ",0.348,0.268,0.451,"<0.001"],
 ["手术方式","单纯切除","OS_multiv",0.49,0.373,0.644,"<0.001"],
 ["手术方式","单纯切除","CSS_univ",0.301,0.2,0.453,"<0.001"],
 ["手术方式","单纯切除","CSS_multiv",0.418,0.272,0.645,"<0.001"],
 ["手术方式","根治切除","OS_univ",0.403,0.32,0.506,"<0.001"],
 ["手术方式","根治切除","OS_multiv",0.464,0.364,0.592,"<0.001"],
 ["手术方式","根治切除","CSS_univ",0.478,0.338,0.676,"<0.001"],
 ["手术方式","根治切除","CSS_multiv",0.431,0.297,0.625,"<0.001"],
 ["手术方式","其它方式","OS_univ",0.269,0.194,0.373,"<0.001"],
 ["手术方式","其它方式","OS_multiv",0.391,0.28,0.547,"<0.001"],
 ["手术方式","其它方式","CSS_univ",0.161,0.089,0.291,"<0.001"],
 ["手术方式","其它方式","CSS_multiv",0.336,0.183,0.618,"<0.001"]
]''')
Z = 1.959963984540054
PDF_SHA = 'ec22c5df94710fd39dbf1203fd4dd6c8770d7ffdebbe57345ac3434d0500379a'
FIG2_SHA = '246f5d0c9578327c23f1e3894353f11bb2daea02c52d3b914bd1cdcf033e4fb7'
FIG3_SHA = 'cd68da32edc7200e160c9d69922d555f38e25bbcd82078b5085255414b55350c'
TICKS = {
    '年龄': (88, [263, 628], [1, 2.220]),
    '性别_女男': (137, [263, 360], [.810, 1]),
    'Fuhrman分级': (184, [263, 308, 378, 535], [1, 1.102, 1.284, 1.807]),
    'T分期_2_1_3_4': (233, [263, 394, 513, 689], [.752, 1, 1.295, 1.870]),
    'N分期': (281, [263, 607, 710], [1, 2.115, 2.646]),
    'M分期': (330, [263, 854], [1, 3.593]),
    '手术_部分_其他_根治_单纯_未手术': (378, [263, 508, 586, 611, 939], [.229,.391,.464,.490,1]),
    '肿瘤大小': (427, [263, 335, 508], [1, 1.172, 1.701]),
}
CSS_TICKS={
    '年龄':(100,[263,480],[1,1.806]),
    'Fuhrman分级':(153,[263,348,486,609],[1,1.260,1.834,2.549]),
    'T分期':(206,[263,288,530,652],[1,1.057,2.058,2.761]),
    'N分期':(259,[263,611,684],[1,2.553,3.155]),
    'M分期':(311,[263,816],[1,4.496]),
    '手术_部分_其他_单纯_根治_未手术':(363,[263,540,620,630,940],[.159,.336,.418,.431,1]),
    '肿瘤大小':(416,[263,339,539],[1,1.231,2.134]),
}

def source(path, sha):
    data = Path(path).read_bytes()
    assert hashlib.sha256(data).hexdigest() == sha
    return data

def check_pdf(path):
    import fitz
    doc = fitz.open(stream=source(path, PDF_SHA), filetype='pdf')
    assert len(doc) == 8
    compact = [''.join(p.get_text().split()) for p in doc]
    for page, anchors in {
        1: ['2005～2015年间', '随访至2018年01月', '第八版', '对建模组患者'],
        2: ['4433(55.7)', '3535(31.9)', '7977', '3419'],
        3: ['1.495(1.353～1.650)', '6.290(5.300～7.465)', '10.855(7.377～16.059)', '2.115(1.667～2.666)'],
        4: ['对所有纳入案例进行风险分层', '3年CSS', '5年CSS'],
        5: ['图6a为5年OS内部验证', '图6b为5年CSS验证组曲线', '预测概率大于实际概率', '在参考线上方', '3年及5年的OS和CSS吻合良好', 'TNM模型AUC=0.658'],
    }.items():
        assert all(s in compact[page] for s in anchors), (page, anchors)

def check_fig(path, md):
    import io
    from PIL import Image
    cfg={'OS':(FIG2_SHA,(984,660),TICKS,(40,[263,939],[])),
         'CSS':(FIG3_SHA,(984,679),CSS_TICKS,(47,[263,940],[]))}
    sha,size,tt,axis=cfg[md]
    a = Image.open(io.BytesIO(source(path, sha))).convert('L')
    assert a.size == size
    for y, xs, _ in [*tt.values(), axis]:
        for x in xs:
            assert a.getpixel((x,y)) < 195 and any(a.getpixel((x,k))<195 for k in (y-1,y+1)), (x,y)

def pearson(rows):
    margins = [sum(row[k] for row in rows) for k in range(2)]
    n = sum(margins)
    stat = sum((row[k] - (e := sum(row)*margins[k]/n))**2/e
               for row in rows for k in range(2))
    return stat, float(chi2.sf(stat, len(rows)-1))

def table1():
    out = {}
    for title, rows in TABLE1.items():
        inputs = [r[2:4] for r in rows]
        sums = list(map(sum, zip(*(r[1:4] for r in rows))))
        x2, p = pearson(inputs)
        out[title] = dict(sums=sums, Pearson_X2=x2, Pearson_P=p,
                         printed_P=rows[0][-1], same_at_3_decimals=f'{p:.3f}'==rows[0][-1],
                         inconsistent_rows=[
                              {'level': r[0], 'total_count': r[1], 'sum_parts': r[2]+r[3],
                               'percentage_from_table_header': [float(f'{a/b*100:.1f}') for a,b in zip(r[1:4],N)],
                               'printed_percentage': r[4:7]}
                              for r in rows if r[1]!=r[2]+r[3] or any(
                                f'{a/b*100:.1f}'!=f'{c:.1f}' for a,b,c in zip(r[1:4],N,r[4:7]))])
    assert sum(x['same_at_3_decimals'] for x in out.values()) == 10
    alternatives = [{'under65_development': i, 'Pearson_P':pearson([[i,1914],[3534,1505]])[1]} for i in (4433,4443)]
    return dict(groups=out, reconstructed_age=alternatives,
                corrected_from_given_grade_cells={'grade_III':2595+1040,'grade_IV_pct':354/11396*100})

def wald():
    # Complete-case model-based two-sided log-Wald test at the printed rounding.
    # Intersect the strips for beta and the interval endpoints. The P-values use the
    # projection interval for |beta|/SE, a conservative superset when the strips interact.
    flags = []; pf = []; counts = {}
    for var, level, end, h, lo, hi, pr in TABLE2:
        lim = [(math.log(q-.0005), math.log(q+.0005)) for q in (h, lo, hi)]
        lower = math.exp((lim[1][0]+lim[2][0])/2)
        upper = math.exp((lim[1][1]+lim[2][1])/2)
        if upper<h-.0005 or lower>h+.0005:
            flags.append(dict(variable=var,level=level,publication_column=end,HR=h,interval=[lo,hi],
                              possible_Wald_point_estimate=[lower,upper],p_printed=pr))
        sl=(lim[2][0]-lim[1][1])/(2*Z)
        su=(lim[2][1]-lim[1][0])/(2*Z)
        bl,bu=lim[0]
        blo=0 if bl<=0<=bu else min(abs(bl),abs(bu))
        phi=math.erfc(blo/su/2**.5);plo=math.erfc(max(abs(bl),abs(bu))/sl/2**.5)
        if (pr.startswith('<') and plo>=float(pr[1:])) or (not pr.startswith('<') and (plo>float(pr)+.0005 or phi<float(pr)-.0005)):
            pf.append(dict(variable=var,level=level,publication_column=end,p_printed=pr,p_range=[plo,phi]))
        counts[end]=counts.get(end,0)+1
    assert len(flags)==2 and len(TABLE2)==74
    return dict(HR_CIs_scanned=counts,log_Wald_coordinate_mismatches=flags,conservative_p_range_mismatches=pf)

def minimum_events(rows, capacities):
    # For group j vs baseline 0, Var(beta_hat_j) >= 1/d_j+1/d_0
    # in a standard finite unweighted Cox model with inverse-Hessian variance.
    variances=[(math.log((hi+.0005)/(lo-.0005))/(2*Z))**2 for lo,hi in rows]
    least = min((d0+sum(ds),d0,*ds)
       for d0 in range(1,capacities[0]+1)
       if all(v>1/d0 for v in variances)
       for ds in [[math.ceil(1/(v-1/d0)-1e-9) for v in variances]]
       if all(a<=b for a,b in zip(ds,capacities[1:])))
    return dict(min_total=least[0],one_min_counts=list(least[1:]),largest_possible_variances=variances)

def cox_events():
    out = {}
    for var, levels, capacities in [
        ('肿瘤大小(mm)', ['40~77','>77'],[4303,2626,1048]),
        ('年龄',['≥65岁'],[4443,3534]),
    ]:
        for end in ('OS_univ','CSS_univ'):
            rr = [[l,u] for v,s,e,h,l,u,p in TABLE2 if (v==var and s in levels and e==end)]
            out[var+'_'+end] = minimum_events(rr,capacities)
    assert out['肿瘤大小(mm)_OS_univ']['min_total']==744
    assert out['肿瘤大小(mm)_CSS_univ']['min_total']==2008
    return out

def nomogram():
    results={}
    for end,tt,width,rs,contrasts in [
        ('OS',TICKS,676,.229,[('T4_vs_T1',394,689,1.870),('M1_vs_M0',263,854,3.593)]),
        ('CSS',CSS_TICKS,677,.159,[('T4_vs_T1',263,652,2.761),('M1_vs_M0',263,816,4.496)]),
    ]:
        out={}
        scale=math.log(1/rs)
        for k,(y,x,h) in tt.items():
            estimate=[263+width*math.log(z/min(h))/scale for z in h]
            out[k]=dict(base_ordinate_px=y,ticks_px=x,
                        predicted_from_multiv_HR=[round(v,6) for v in estimate],
                        max_error_px=max(abs(a-b) for a,b in zip(x,estimate)))
        all_errors=[(k,i,abs(x-p)) for k,row in out.items() for i,(x,p) in
                    enumerate(zip(row['ticks_px'],row['predicted_from_multiv_HR']))]
        comparison={}
        for name,xa,xb,table in contrasts:
            pts=xb-xa
            bounds={str(delta):[math.exp((pts-2*delta)*math.log(1/(rs+.0005))/(width+2*delta)),
                                math.exp((pts+2*delta)*math.log(1/(rs-.0005))/(width-2*delta))]
                   for delta in [.5,1,1.5,2]}
            comparison[name]=dict(HR_from_graph=math.exp(pts*scale/width),printed_HR=table,
                                  graph_HR_ranges=bounds)
        assert comparison['T4_vs_T1']['graph_HR_ranges']['2'][0] > comparison['T4_vs_T1']['printed_HR']+.0005
        results[end]=dict(rows=out,ticks=len(all_errors),within_1_5px=sum(e<1.5 for _,_,e in all_errors),
                          within_5px=sum(e<5 for _,_,e in all_errors),named_contrasts=comparison)
    assert results['OS']['ticks']==25 and results['OS']['within_1_5px']==23
    assert results['CSS']['ticks']==23 and results['CSS']['within_5px']==22
    return results

def calibration():
    z=[(.70,.65),(.65,.70)]
    return dict(figure6_rendered={'OS_internal_years':[5], 'CSS_held_out_years':[5]},
                reconstructed_sign_controls=[{'S_prediction':x,'S_observation':y,
                    'point_position':'below' if y<x else 'above',
                    'event_risk_difference_pred_minus_obs':(1-x)-(1-y)} for x,y in z],
                figure7_3y_AUC={'OS_nomogram':.717,'OS_TNM':.658,'CSS_nomogram':.823,'CSS_TNM':.791},
                fig4_all_sample_thresholds={'OS':[100,159],'CSS':[93,145]})

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--paper-pdf',help='optional local copy of the official aggregate paper')
    p.add_argument('--figure2-png',help='optional local copy of official Figure 2')
    p.add_argument('--figure3-png',help='optional local copy of official Figure 3')
    a=p.parse_args()
    if a.paper_pdf: check_pdf(a.paper_pdf)
    if a.figure2_png: check_fig(a.figure2_png,'OS')
    if a.figure3_png: check_fig(a.figure3_png,'CSS')
    print(json.dumps(dict(table1=table1(),table2_intervals=wald(),minimum_events=cox_events(),
                          figures_2_3_multiv_score=nomogram(),calibration=calibration()),
                     ensure_ascii=False,indent=2,sort_keys=True))
