#!/usr/bin/env python3
"""Verify the public Figure 1d ROC legend in DOI 10.1186/s40035-024-00451-8.
Three official inputs; no subject-level data are required or output.
Python >=3.10, numpy, Pillow, PyMuPDF. Use --source-dir for frozen files.
"""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from itertools import product
import json,re
from pathlib import Path
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET

import fitz
import numpy as np
from PIL import Image

A='https://pmc-oa-opendata.s3.amazonaws.com/PMC11606142.1/'
P='https://media.springernature.com/full/springer-static/image/art%3A10.1186%2Fs40035-024-00451-8/MediaObjects/'
FILES={
   'xml':('PMC11606142.1.xml',A,46300,'819b838cbfd21f31a4058eba54240b998653d9506608f11d44bb1c3f735e5e02'),
   'supp':('40035_2024_451_MOESM1_ESM.pdf',A,1667356,'87cb68cd786810e440d1bc3d9b096e26dc0f0a32a6fe6abd641dd9e5f0430614'),
   'fig':('40035_2024_451_Fig1_HTML.png',P,521322,'b0e085a94df8318b3ad811b19cc0ba8f24399f8f8801ff8a140414df3e9651cb')
}
D_AXIS=(958,1325,1000,633)
F_AXIS=(958,1325,1649,1282.5)
TOL=.0065
N_CTL=37
LABELS=['red','orange','yellow','gray']


def get(t,d):
    k,(n,u,nb,h)=t
    if d:
        b=(d/n).read_bytes()
    else:
        for j in range(3):
            try:
                with urlopen(Request(u+n,headers={'User-Agent':'Mozilla/5.0'}),timeout=15) as a:b=a.read()
                break
            except OSError:
                if j==2:raise
    assert len(b)==nb and sha256(b).hexdigest()==h,n
    return k,b


def source_checks(xml,supp):
    x=ET.fromstring(xml)
    paras=[' '.join(''.join(p.itertext()).split()) for p in x.findall('.//p')]
    s=fitz.open(stream=supp,filetype='pdf')
    t=lambda i:' '.join(s[i].get_text().strip().split())
    cont=' '.join(''.join(p.itertext()) for p in x.findall('.//fig/caption'))
    p3=t(2); p8=t(7);p10=t(9);p11=t(10)
    q={
       'main_figure_1d_AD_dementia_best_point_published_0p74': any('AUC of 0.74' in u and 'ADD comparison' in u for u in paras),
       'main_caption_Cohort_I_control_preAD_ADMCI_ADD':bool(re.search(r'37 CON,\s*14 preAD,\s*28 AD-MCI and 29 ADD',cont)),
       'main_caption_Cohort_II_CONTROL_ADMCI_ADD_nonAD':bool(re.search(r'18 CON,\s*23 AD-MCI,\s*10 ADD and 17 non-AD MCI',cont)),
       'published_supplement_table_S2_exact_Cohort_I_size': 'Sample size 37 14 28 29 108' in p8,
       'published_supplement_table_S2_exact_Cohort_II_size':'Sample size 18 23 10 17 68' in p8,
       'supplement_backward_selection_with_age_and_sex_initial':'stepwise backward elimination' in p3 and 'age, and sex' in p3,
       'S6_residual_and_model_degrees': 'on 150 degrees of freedom' in p11 and 'on 6 and 150 DF' in p11,
       'S6_age_beta_SE_t':'0.012913 0.002847 4.536' in p10,
    }
    assert all(q.values()),q
    return q


def masks(fig):
    z=np.asarray(Image.open(BytesIO(fig)).convert('RGB')).astype('int32')
    assert z.shape==(1803,1594,3)
    r,g,b=np.moveaxis(z,-1,0)
    m={
        'red':(r>=190)&(r-g>110)&(r-b>110)&(g<75),
        'yellow':(r>175)&(g>175)&(abs(r-g)<30)&(np.minimum(r,g)-b>100),
        'orange':(r>=195)&(g>=99)&(g<=153)&(r-g>=65)&(g-b>=80),
        'gray':(abs(r-g)<=3)&(abs(g-b)<=3)&(r>45)&(r<149),
    }
    return m


def trace(mask,j,n,axis):
    x0,x1,y0,y1=axis
    f=(j+.5)/n
    x=round(x0+(x1-x0)*f)
    lo=round(y1-2)
    hi=round(y0+1) if f<.76 else round(y0-.84*(y0-y1))
    q=[]
    for i in range(x-1,x+2):
        yy=np.where(mask[lo:hi,i])[0]+lo
        if len(yy):
            q.append(float(np.median(yy)))
    return x,(float((y0-np.median(q))/(y0-y1)) if q else None)


def raw_dp(obs,dens):
    def bounds(col,n):
        vis=[]
        for val in obs[col]:
            if val is None:vis.append(None);continue
            cand=[x for x in range(n+1) if abs(val-x/n)<TOL]
            assert cand,(col,n,val)
            vis.append(tuple(cand))
        return [(max([0]+[min(z) for z in vis[:i+1] if z is not None]),
                 min([n]+[max(z) for z in vis[i:] if z is not None]))
                for i in range(len(vis))]
    rr=[bounds(c,n) for c,n in zip(LABELS,dens)]
    old={(0,0,0):(np.zeros(4,dtype=int),np.zeros(4,dtype=int))}
    for j in range(N_CTL):
        rs=[range(l,h+1) for l,h in [v[j] for v in rr]]
        nxt={}
        for c in product(*rs[:3]):
            t=sum(c)
            if t not in rs[3]:continue
            cc=np.array([*c,t])
            old_state=[(a,b) for state,(a,b) in old.items() if all(x<=y for x,y in zip(state,c))]
            if old_state:
                nxt[c]=(np.min([a for a,b in old_state],axis=0)+cc,
                        np.max([b for a,b in old_state],axis=0)+cc)
        assert nxt,j
        old=nxt
    a=np.min([m for m,x in old.values()],axis=0)
    b=np.max([x for m,x in old.values()],axis=0)
    return a,b,sorted(old)


def approximate_area_envelope(ys):
    # Ordinary monotone ROC, without imposing an integer grid on TPR.
    # Shift every retained horizontal point by .008 along x and .010 along y,
    # then use inside lower/upper monotone staircases.
    lower=[(0.,0.)]
    upper=[]
    for j,v in enumerate(ys):
        if v is None:continue
        x=(j+.5)/len(ys)
        lower.append((min(1.,x+.008),max(0.,v-.010)))
        upper.append((max(0.,x-.008),min(1.,v+.010)))
    lower.append((1.,1.))
    upper=[(0.,0.)]+upper+[(1.,1.)]
    ll=sum((x2-x1)*a for (x1,a),(x2,b) in zip(lower,lower[1:]))
    uu=sum((x2-x1)*b for (x1,a),(x2,b) in zip(upper,upper[1:]))
    return [ll,uu]


def dresults(m):
    traces={c:[trace(m[c],j,N_CTL,D_AXIS) for j in range(N_CTL)] for c in LABELS}
    y={c:[v for x,v in q] for c,q in traces.items()}
    n_good=[29,28,14,71]
    n_legend=[14,28,29,71]
    checks={}
    for c,n,o in zip(LABELS,n_good,n_legend):
        q=[v for v in y[c] if v is not None]
        d=lambda v,n:abs(v-round(v*n)/n)
        checks[c]={'visible_midpoints':len(q),
                   'match_with_legend_positive_size':sum(d(v,o)<TOL for v in q),
                   'match_with_red_yellow_interchanged':sum(d(v,n)<TOL for v in q),
                   'largest_abs_TPR_residual_under_interchange':max(d(v,n) for v in q)}
    assert checks['red']['visible_midpoints']==36 and checks['red']['match_with_legend_positive_size']==5
    assert checks['yellow']['visible_midpoints']==31 and checks['yellow']['match_with_legend_positive_size']==5
    a,b,end=raw_dp(y,n_good)
    auc={c:{'TW_count_sum_min_max':[int(a[i]),int(b[i])],
            'pair_denominator':N_CTL*n,'AUC_min_max':[float(a[i]/(N_CTL*n)),float(b[i]/(N_CTL*n))]}
         for i,(c,n) in enumerate(zip(LABELS,n_good))}
    allobs=[]
    for j in range(N_CTL):
        yy=[y[k][j] for k in LABELS]
        if all(v is not None for v in yy):
            counts=[round(v*n) for v,n in zip(yy,n_good)]
            assert sum(counts[:3])==counts[3]
            allobs.append(j)
    bounds={c:approximate_area_envelope(y[c]) for c in ('red','yellow')}
    assert bounds['red'][0]>.595 and bounds['yellow'][1]<.735
    ex=4
    point={'FPR_grid_midpoint':(ex+.5)/N_CTL,'physical_x_pixel':traces['red'][ex][0],
           'read_TPR_after_rescale':{k:y[k][ex] for k in LABELS},
           'counts_under_swap':{k:round(y[k][ex]*n) for k,n in zip(LABELS,n_good)},
           'pooled_raw_TPR_predicted_by_printed_mapping':sum(y[k][ex]*n for k,n in zip(LABELS[:3],n_legend[:3]))/71,
           'pooled_raw_TPR_predicted_by_swapped_mapping':sum(y[k][ex]*n for k,n in zip(LABELS[:3],n_good[:3]))/71,
          }
    return {'axis_x0_x100_y0_y100':D_AXIS,'visible_TPR_by_FPR_position':y,
      'red_yellow_conservative_full_monotone_area_bounds':bounds,
      'lattice_TPR_tolerance':TOL,'tested_FPR_bins':N_CTL,'lattice_controls':checks,
      'all_four_colours_visible_and_exact_additive_midpoints_count':len(allobs),
      'independent_example_at_bin_4':point,'AUC_bounds_given_empirical_step_ROC_and_tuple_constraints':auc,
      'admissible_final_threshold_aggregate_states_red_orange_yellow':end}


def fcontrol(m):
    # No swaps imposed. ADD red has ten positive cases in Turin.
    n=18; v=[trace(m['red'],i,n,F_AXIS)[1] for i in range(n)]
    f=[None if v is None else round(v*10) for v in v]
    obs=[v for v in v if v is not None]
    assert len(obs)==16 and max(abs(x-round(x*10)/10) for x in obs)<.002
    lo=[];hi=[]
    for i in range(n):
        range_lo=[0]+[x for x in f[:i+1] if x is not None]
        range_hi=[10]+[x for x in f[i:] if x is not None]
        lo.append(max(range_lo));hi.append(min(range_hi))
    orange_pair_n=23*18
    total_pairs=(23+10)*18
    orange_possible=[j for j in range(2*orange_pair_n+1) if .815<=j/(2*orange_pair_n)<.825]
    compatible=[j for j in orange_possible if .815<=(j+2*sum(lo))/(2*total_pairs)<.825]
    assert sum(lo)==sum(hi)==151 and compatible
    return {'reported_RED_ADD_AUC':.84,'visible_midpoints_on_10_positive_sample_grid':len(obs),
          'expected_FPR_control_grid_size':18,'eligible_AUC_unfilled_points_bound':[sum(lo)/180,sum(hi)/180],
          'twice_concordance_of_red':2*sum(lo),
          'orange_twice_concordance_candidates_from_rounded_0p82':orange_possible,
          'orange_twice_concordance_compatible_with_rounded_pooled_0p82':compatible}


def main():
    a=ArgumentParser()
    a.add_argument('--source-dir',type=Path)
    d=a.parse_args().source_dir
    with ThreadPoolExecutor(max_workers=3) as x:s=dict(x.map(lambda t:get(t,d),FILES.items()))
    p=source_checks(s['xml'],s['supp'])
    m=masks(s['fig'])
    out={'DOI':'10.1186/s40035-024-00451-8','source_locator_checks':p,
         'figure_1d_perugia':dresults(m),'figure_1f_turin_untouched_red_control':fcontrol(m),
         'published_ad_stage_sizes':{'Perugia':[37,14,28,29,108],'Turin':[18,23,10,17,68]},
         'printed_legend_AUC_the_report_has_not_reassigned_an_underlying_data_row':{
           'red_preAD':.59,'orange_AD_MCI':.72,'yellow_ADD':.74,'gray_AD_continuum':.70},
         'model_degree_of_freedom_positive_control':{'n':157,'age_plus_five_diagnosis_contrasts':6,
                  'residual_after_intercept':157-6-1},
         'simple_synthetic_pooled_AUC_check_for_common_controls':
           (2*.5+3*1+5*.2)/(2+3+5)}
    print(json.dumps(out,sort_keys=True,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
