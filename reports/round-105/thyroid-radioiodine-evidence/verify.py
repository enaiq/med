#!/usr/bin/env python3
"""Recompute the public aggregate evidence and optionally verify PDF, registry and forest source anchors."""
import argparse
import hashlib
import json
import math
import re
import subprocess
import unicodedata
from pathlib import Path
from statistics import NormalDist

HERE=Path(__file__).resolve().parent
V=json.loads((HERE/'source-values.json').read_text())
Y,E,I=(V[k] for k in ('yang_pdf','estimabl2','ion'))
NORMAL=NormalDist()
Z95=NORMAL.inv_cdf(.975)

def risk(a,n,b,m):
    return (a/n)/(b/m)

def ratio(log_ratio,se):
    return [math.exp(log_ratio), math.exp(log_ratio-Z95*se), math.exp(log_ratio+Z95*se),
            2*NORMAL.cdf(-abs(log_ratio/se))]

def mh(rows, cc=False):
    vals=[list(x) for x in rows if x[0]+x[2]]
    if cc:
        vals=[(a+.5,n+1,b+.5,m+1) if min(a,n-a,b,m-b)==0 else (a,n,b,m) for a,n,b,m in vals]
    r=sum(a*m/(n+m) for a,n,b,m in vals)
    s=sum(b*n/(n+m) for a,n,b,m in vals)
    q=sum((n*m*(a+b)-a*b*(n+m))/(n+m)**2 for a,n,b,m in vals)
    return {'rr_l95_u95_p':ratio(math.log(r/s),math.sqrt(q/(r*s))),
            'row_weights':[b*n/(n+m)/s for a,n,b,m in vals]}

def iv(rows):
    w=[1/s**2 for h,s in rows]
    return {'hr_l95_u95_p':ratio(sum(h*t for (h,_),t in zip(rows,w))/sum(w),1/math.sqrt(sum(w))),
            'study_weights':[t/sum(w) for t in w]}

def add(rows):
    return list(map(sum,zip(*rows)))

def normalized(s):
    return re.sub(r'\s+',' ',unicodedata.normalize('NFKC',s).replace('·','.').replace('⁃','-').replace('–','-')).strip()

def source_check(raw,figure_ocr=False):
    src=json.loads((HERE/'sources.json').read_text())
    for rec in src['files']:
        path=raw/rec['file']
        got=hashlib.sha256(path.read_bytes()).hexdigest()
        assert got==rec['sha256'],(path,got,rec['sha256'])
    for loc in src['text_anchors']:
        f=raw/loc['file']; a=str(loc['page'])
        got=normalized(subprocess.check_output(['pdftotext','-layout','-f',a,'-l',a,str(f),'-'],text=True))
        assert all(normalized(x) in got for x in loc['tokens']),(f,a,[x for x in loc['tokens'] if normalized(x) not in got])
    for name,key in [('estim.json','estimabl2'),('ion.json','ion')]:
        x=json.loads((raw/name).read_text())['protocolSection']
        assert x['identificationModule']['nctId']==V[key]['registry']
        terms=x['outcomesModule']['primaryOutcomes']
        assert ('3 years' in terms[0]['measure'] if key=='estimabl2' else 'Disease-free thyroid specific survival' in terms[1]['measure'])
    if figure_ocr:
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            prefix=Path(d)/'image'
            subprocess.run(['pdfimages','-f','5','-l','6','-png',str(raw/'yang.pdf'),str(prefix)],check=True)
            hit=[]
            for img in sorted(Path(d).glob('image*')):
                if img.stat().st_size<2500: continue
                got=normalized(subprocess.check_output(['tesseract',str(img),'stdout','--psm','6'],text=True,stderr=subprocess.DEVNULL))
                for group in src['image_ocr_anchors']:
                    if all(normalized(token) in got for token in group):
                        hit.append(group[0])
            assert sorted(hit)==sorted(g[0] for g in src['image_ocr_anchors']),hit

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--raw-dir',type=Path)
    parser.add_argument('--figure-ocr',action='store_true')
    p=parser.parse_args()
    if p.raw_dir:source_check(p.raw_dir,p.figure_ocr)
    nE=[n-y for n,y in zip(E['five_year_evaluable'],E['five_year_event_free'])]
    assert nE==add([E['five_year_structural_functional'],E['five_year_biochemical']])==[18,24]
    assert add([E['five_year_uptake_retreated'],E['five_year_abnormal_corroborated_bed'],E['five_year_abnormal_corroborated_nodes']])==[5,6]
    assert add(I['itt_confirmed_recurrence_sites'])==I['itt_recurrence']
    f4s,f4b=Y['fig4_rows']
    a,b=I['appendix_page9_abnormal_scan']
    assert f4s[1]==[a,I['itt'][0],b,I['itt'][1]]
    bio=add(I['appendix_page10_biochemical_rows'])
    assert bio==[f4b[1][0],f4b[1][2]]
    assert add(sum(Y['fig4_rows'],[]))==Y['fig4_bottom']
    varying=[[max(row[i] for row in I['appendix_page10_biochemical_rows']),bio[i]] for i in range(2)]
    q=Y['fig3_rows']
    l3=add(sum(q,[]))
    assert l3==Y['fig3_bottom']
    assert add(q[0])[::2]==add([add(y) for y in q[1:]])[::2]
    assert all(add(rows)[1::2]==[642,638] for rows in q)
    ioe=Y['fig2'][1]
    mapped=[round(1/a,2) for a in ratio(*ioe)[:3]]
    assert [mapped[0],mapped[2],mapped[1]]==I['itt_hr_90_no_r_before_r']
    cox=[]
    for (h,s),n in zip(Y['fig2'],[sum(nE),sum(I['itt_recurrence'])]):
        cox.append({'events':n,'min_required':math.ceil(4/s**2),'max_information':n/4,
                    'least_ordinary_se':2/math.sqrt(n),'printed_se':s,
                    'row_hr_l95_u95_p':ratio(h,s)})
    assert [r['min_required'] for r in cox]==[435,24]
    g=iv(Y['fig2'])
    assert [round(x,2) for x in g['hr_l95_u95_p']]==[.96,.80,1.15,.67]
    pp=[(name,a+c,b+d) for name,a,c,b,d in I['table3_aes_by_grade']]
    assert [(str(x),y,z) for x,y,z in Y['table2_aes']]==pp
    af=pp[0][1:]
    def estimates(c,n):
        a,b=c; x,y=n
        return {'counts':list(c),'n':n,'percents':[100*a/x,100*b/y],'rr':risk(a,x,b,y)}
    l={'fig4':{'published_structural_rows':mh(f4s),
               'ion_abnormal_scan':estimates(I['appendix_page9_abnormal_scan'],I['itt']),
               'ion_confirmed_recurrence':estimates(I['itt_recurrence'],I['itt']),
               'structural_replace_only_ion_row':mh([f4s[0],[I['itt_recurrence'][0],I['itt'][0],I['itt_recurrence'][1],I['itt'][1]]]),
               'biochemical_row_sum_counts':bio,'biochemical_union_marginal_bounds_per_arm':varying,
               'published_biochemical_rows':mh(f4b),'cross_endpoint_bottom':mh(f4s+f4b),
               'bottom_event_person_slots':Y['fig4_bottom']},
       'fig2':{'cox_information':cox,'ioN_reciprocal_re_rounds_to_reported_90_ci':[mapped[0],mapped[2],mapped[1]],
               'inverse_variance':g,'original_ion_wald_se_from_95_limits_rounding':math.log(2.18/.32)/(2*Z95),
               'ion_90_interval_implied_se':math.log(1.87/.38)/(2*NORMAL.inv_cdf(.95)),
               'ion_90_interval_implied_se_bounds_with_0_005_endpoint_rounding':[math.log(1.865/.385)/(2*NORMAL.inv_cdf(.95)),math.log(1.875/.375)/(2*NORMAL.inv_cdf(.95))],
               'ion_90_interval_as_95_implied_se':math.log(1.87/.38)/(2*Z95)},
       'fig3':{'overall_event_person_slots':l3,'denominator_multiplier':4,'event_numerator_multiplier':2,
               'total_recurrence_subgroup':mh(q[0]),'line_structure_with_single_zero_correction':mh(sum(q,[]),True)},
       'table1':{'estimabl2_printed_multifocal':estimates(Y['table1_esti_multifocal'],E['randomized']),
                 'estimabl2_original_multifocal':estimates(E['five_year_multifocal'],E['randomized']),
                 'ion_printed_central_dissection':estimates(Y['table1_ion_neck_dissection'],I['itt']),
                 'ion_original_central_dissection':estimates(I['neck_dissection'],I['itt']),
                 'ion_multifocal_exact_positive_control':Y['table1_ion_multifocal']==I['multifocal']},
       'table2':{'matched_numerators':len(pp),'printed_itt':estimates(af,I['itt']),'source_pp':estimates(af,I['pp']),
                 'dysgeusia_printed_itt':estimates(pp[11][1:],I['itt']),
                 'dysgeusia_source_pp':estimates(pp[11][1:],I['pp'])},
       'primary_trial_controls':{'estim5_composite_by_arm':nE,'estim5_evaluable':sum(E['five_year_evaluable']),
                  'estim5_unadjusted_no_rai_minus_rai_pp':100*(E['five_year_event_free'][1]/E['five_year_evaluable'][1]-E['five_year_event_free'][0]/E['five_year_evaluable'][0]),
                  'ion_itt_5y_regression_standardization':I['itt_5y_regression_standardized_difference_no_r_before_r']}}
    print(json.dumps(l,ensure_ascii=False,indent=2))

if __name__=='__main__': main()
