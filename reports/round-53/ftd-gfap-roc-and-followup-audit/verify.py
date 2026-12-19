#!/usr/bin/env python3
"""Aggregate audit of Zhu et al., 2021. Public figures and mathematically bounded tests."""
import argparse
import hashlib
import io
from itertools import product
import json
import math
from pathlib import Path
import re
import tarfile
import urllib.request
import xml.etree.ElementTree as ET

import fitz
import numpy as np
from PIL import Image
from scipy.stats import norm, t

HERE=Path(__file__).resolve().parent

# Literal printed cells from the public high-resolution Figure 2.
# Upper triangle row order (01,02,03,04,12,13,14,23,24,34).
LABELS=['pGFAP','pNfL','Combination','Basic model','Panel']
PAIRS=[(i,j) for i in range(len(LABELS)) for j in range(i+1,len(LABELS))]
MATRICES={
 '2a':(['.61','.04','.92','.009','.002','.35','.0001','.2','.13','.003'],
       ['.61','.04','.92','.009','.002','.35','.0001','.2','.13','.003']),
 '2b':(['.24','.02','.02','.002','.51','.26','.03','.33','.03','.08'],
       ['.24','.02','.02','.002','.51','.26','.03','.33','.03','.08']),
 '2c':(['.0003','.6','.14','.07','.0001','.02','<.0001','.12','.11','.0007'],
       ['.0003','.6','.14','.07','.0001','.02','<.0001','.33','.03','.0007']),
}
FIG3_TABLE=[
 ['All Group','0.53','<0.0001'],
 ['FTD','0.49','<0.0001'],
 ['AD','0.35','=0.007'],
 ['CN','0.4','=0.0001'],
]


def read_inputs(folder,offline):
    folder.mkdir(parents=True,exist_ok=True)
    o={}
    for tag,q in json.loads((HERE/'sources.json').read_text())['replay'].items():
        f=folder/q['file']
        if not f.exists():
            if offline:
                raise FileNotFoundError(f)
            tmp=f.with_suffix(f.suffix+'.part')
            req=urllib.request.Request(q['url'],headers={'User-Agent':'MedAggregateAudit/1.0'})
            with urllib.request.urlopen(req,timeout=75) as src,tmp.open('wb') as g:
                while b:=src.read(2**20):
                    g.write(b)
            tmp.replace(f)
        with f.open('rb') as g:
            d=hashlib.file_digest(g,'sha256').hexdigest()
        if d!=q['sha256']:
            raise ValueError(f'Source file changed: {f.name} ({d})')
        o[tag]=f
    return o


def xml40(x):
    return ' '.join((''.join(x.itertext())).split())


def xml_checks(inp):
    x=ET.parse(inp['xml'])
    p=[xml40(z) for z in x.iter('p')]
    assert any('subset of 45 FTD patients' in z and 'FTD-FRS' in z for z in p)
    assert any(re.search(r'pGFAP: AUC 0\.7 \[95%CI 0\.61[–-]0\.71\]',z) for z in p)
    assert any('0.96 [95%CI 0.93–1]' in z for z in p)
    assert any('pGFAP concentrations were associated with lower FTD-FRS' in z and '0.046' in z for z in p)
    assert any('2.26 in AD, both P < 0.001' in z for z in p)
    abs_p=xml40(x.find('.//abstract'))
    assert '2.26' in abs_p and '0.005' in abs_p
    body=' '.join(p)
    assert 'DeLong' in body and '0.4.9' in body and '1.16.2' in body
    corr=' '.join(xml40(z) for z in ET.parse(inp['correction']).iter('p'))
    assert 'funding information' in corr and '965422' in corr
    with fitz.open(inp['preprint']) as doc:
        prep=' '.join(' '.join(z.get_text().split()) for z in doc)
    assert '0.61-0.71' in prep and 'both p<0.001' in prep and 'p=0.046' in prep
    return {'FTD_FRS_paper_availability_n':45,'FTD_FRS_body_r':-.28,'FTD_FRS_body_p':.046,
            'correction_scope':'Research funding attribution','preprint_has_same_body_fig2_upper_CI_and_FTD_FRS_and_Cox_P_strings':True}


def rlib(inp):
    def read(a,member):
        with tarfile.open(a) as tar:
            return tar.extractfile(member).read().decode('utf-8')
    p=read(inp['proc'],'pROC/R/roc.test.R')
    assert 'alternative = c("two.sided", "less", "greater")' in p
    assert 'delong.paired.test(roc1, roc2)' in p
    pc=read(inp['proc'],'pROC/R/ci.auc.R')
    assert 'method <- "delong"' in pc
    s=read(inp['survminer'],'survminer/R/ggsurvtable.R')
    assert 'survsummary$cum.n.censor' in s and 'survsummary$n.risk' in s
    z=read(inp['survminer'],'survminer/R/utilities.R')
    assert 'cum.n.censor = unlist(by(survsummary$n.censor, strata, cumsum))' in z
    return {'pROC_default_tail':'two.sided','survminer_parenthetical_cumulative_censor_confirmed':True}


def matrix_audit():
    out={}
    for fig,(upper,lower) in MATRICES.items():
        out[fig]={'mirror_pairs':len(upper),
                  'mirrors_agree':sum(a==b for a,b in zip(upper,lower)),
                  'unequal':[{'models':[LABELS[i],LABELS[j]],'upper':a,'lower':b,
                              'same_position_2b_lower':MATRICES['2b'][1][k]}
                             for k,((i,j),a,b) in enumerate(zip(PAIRS,upper,lower)) if a!=b]}
    assert [out[k]['mirrors_agree'] for k in MATRICES]==[10,10,8]
    assert all(t['lower']==t['same_position_2b_lower'] for t in out['2c']['unequal'])
    # Optional statistical compatibility bound. If both printed intervals are the same DeLong
    # fits used for the comparison, their endpoints are theta ± z(.975)*SE. By Cauchy's inequality,
    # SE(theta1-theta2) <= SE1+SE2. Minimize the resulting |z| over endpoint-rounding boxes.
    z=norm.ppf(.975)
    corners=[]
    for la,ua,lb,ub in product([.605,.615],[.785,.795],[.505,.515],[.705,.715]):
        delta=((la+ua)-(lb+ub))/2
        se=(ua-la+ub-lb)/(2*z)
        corners.append((delta/se,delta,se,[la,ua,lb,ub]))
    worst=min(corners)
    return {'mirror_check':out,
            'figure_label_versus_body':
             {'2a_GFAP_CI_figure':[.61,.79],'2a_GFAP_CI_body':[.61,.71],
              '2a_NfL_CI_both':[.51,.71],'2c_panel_CI_figure':[.93,.1],'2c_panel_CI_body':[.93,1]},
            '2a_single_biomarker_DeLong_conditional_bound':
             {'printed_pairwise_p':.61,'max_compatible_two_sided_p':float(2*norm.sf(worst[0])),
              'min_abs_z':float(worst[0]),'endpoint_corner':worst[3]}}


def raw_image(doc,page,wh):
    with fitz.open(doc) as d:
        a,=[r for r in d[page-1].get_images() if tuple(r[2:4])==wh]
        x=d.extract_image(a[0])['image']
    return np.asarray(Image.open(io.BytesIO(x)).convert('RGB')).astype(int)


def fig3_table(inp):
    a=raw_image(inp['pdf'],7,(1961,1815))
    # Only the numeric row ink, not its intentionally shared format/header, is compared.
    q=a[541:568,277:886].max(2)<105
    out={}
    for panel,(x,y) in {'3a_self':(277,541),'3e':(250,1754),'3b':(1184,541),
                        '3c':(277,1143),'3d':(1184,1143)}.items():
        c=[]
        for dx,dy in product(range(-5,6),repeat=2):
            img=a[y+dy:y+dy+q.shape[0],x+dx:x+dx+q.shape[1]].max(2)<105
            i=int((q&img).sum());u=int((q|img).sum())
            c.append((i/u,dx,dy,i,u))
        v,dx,dy,i,u=max(c)
        out[panel]={'numeric_ink_IoU':v,'registration_dx_dy_native_px':[dx,dy],'intersection_px':i,'union_px':u}
    assert .75<out['3e']['numeric_ink_IoU']<.82
    assert max(out[q]['numeric_ink_IoU'] for q in ['3b','3c','3d'])<.34
    return {'3a_and_3e_same_printed_cells':[dict(zip(['group','rho','p'],r)) for r in FIG3_TABLE],
            '3e_printed_target_is_FTD_FRS_within_FTD':'Figure 3e heading and body',
            'pixel_numeric_ink':out,
            'roi_reference_3a_xywh_px':[277,541,609,27]}


def km_steps(inp):
    a=raw_image(inp['pdf'],8,(1961,1146))
    groups=['low','middle','high']
    conf={}
    for cohort,orig,ns,y_guess,last_at_risk,last_cens,first_cens in [
        ('FTD',151,[24,23,23],[166,230,320],[0,0,0],[19,8,7],[3,2,3]),
        ('AD',1140,[17,18,19],[405,156,552],[1,2,0],[7,8,3],[0,1,0]),
    ]:
        details={}
        for k, (g,n,y) in enumerate(zip(groups,ns,y_guess)):
            r,gr,b=a[:,:,0],a[:,:,1],a[:,:,2]
            bits=[(r-gr>55)&(r-b>55),(gr-r>70)&(gr-b>55),(b-r>68)&(b-gr>38)][k]
            yy,xx=np.nonzero(bits[y-11:y+12,orig+8:orig+49])
            assert len(yy)>=45
            med=float(np.median(yy+y-11))
            assert abs(med-y)<=1.5
            at0=bits[int(round(med))-2:int(round(med))+3,orig-5:orig+14].sum(0)
            first=int(np.where(at0>=2)[0][0])+orig-5
            d_hat=n*(med-80)/(771-80)
            ds=[n*(j-i)/(z-i) for j,i,z in product([med-2,med+2],[78,82],[769,773])]
            expected=[v for v in range(n+1) if min(ds)-.1<=v<=max(ds)+.1]
            assert len(expected)==1 and abs(first-orig)<=6
            details[g]={'n_at_risk_year0':n,'censor_year0':first_cens[k],
                'event_equivalent_standard_single_jump':expected[0],
                'start_plateau_y_px':med,'first_plateau_origin_dx_px':first-orig,
                'estimated_event_count_bound_from_reading': [min(ds)-.1,max(ds)+.1]}
        conf[cohort]={'groups':details,'sum_at_risk_year0':sum(ns),
                      'sum_at_risk_last_printed':sum(last_at_risk),
                      'last_printed_year':10 if cohort=='FTD' else 8,
                      'sum_censored_last_printed':sum(last_cens),
                      'censored_by_tertile_last_printed':last_cens,
                      'event_equivalent_first_step':sum(q['event_equivalent_standard_single_jump'] for q in details.values())}
    assert [conf[n]['event_equivalent_first_step'] for n in ['FTD','AD']]==[16,23]
    return conf


def stats_bounds():
    beta=math.log(2.265)
    z=norm.isf(.0005)
    fn=lambda n:float(2*norm.sf(beta*math.sqrt(n)/2))
    means={}
    for k in [0,1]:
        def p(r,n):
            df=n-k-2
            return float(2*t.sf(abs(r)*math.sqrt(df/(1-r*r)),df))
        mn=next(n for n in range(45,100) if p(.285,n)<.0465)
        means[str(k)]={'P_at_r_0_28_n45':p(.28,45),'P_floor_allowing_r_rounding_to_0_28_n45':p(.285,45),
                       'min_n_for_r_and_p_with_rounding':mn}
    return {'cox_high_vs_low_1df_standard_bound':
            {'printed_HR':2.26,'upper_HR_rounding_for_bound':2.265,
             'earliest_possible_event_count_at_p_0_001':math.ceil((2*z/beta)**2),
             'P_floor_using_full_AD_n56':fn(56),'P_floor_using_Fig5b_n54':fn(54),
             'P_floor_if_same_Fig5b_risk_set_with_18_permanent_censors_D36':fn(36)},
            'conditional_FTD_FRS_t_approximation_by_adjustment_df':means}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=HERE/'source_cache')
    p.add_argument('--offline',action='store_true')
    a=p.parse_args()
    inp=read_inputs(a.cache,a.offline)
    out={'publication_and_versions':xml_checks(inp),'software_anchors':rlib(inp),
         'figure_3':fig3_table(inp),'figure_2':matrix_audit(),
         'figure_5':km_steps(inp),'statistical_bounds':stats_bounds()}
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=='__main__':
    main()
