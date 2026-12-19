#!/usr/bin/env python3
"""Public aggregate sources only. Python 3.10+, SciPy. For --raw-dir, install Poppler and Pillow."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from html import unescape
from itertools import product
from pathlib import Path
from statistics import median
import json,math,re,subprocess,unicodedata
from xml.etree import ElementTree as ET
from scipy.stats import t

P=ArgumentParser()
P.add_argument('--raw-dir',type=Path)
A=P.parse_args()
H=Path(__file__).resolve().parent
D=json.loads((H/'source-values.json').read_text())
W,C,V,G,J,U=(D[k] for k in ('wang_2022','guidelines','divrik_2006','gontero_2016_table3','hashine_2016','dou_2023'))
Z=1.959963984540054
def p_normal(z):return math.erfc(abs(z)/math.sqrt(2))
def fisher(a,b,c,d):
    n=a+b; m=a+c; M=n+c+d
    w=[math.comb(m,x)*math.comb(M-m,n-x) for x in range(max(0,n-(M-m)),min(n,m)+1)]
    u=math.comb(m,a)*math.comb(M-m,b)
    return float(Fraction(sum(k for k in w if k<=u),sum(w)))
def pearson(a,b,c,d):
    return p_normal(math.sqrt(((a+b+c+d)*(a*d-b*c)**2)/((a+b)*(c+d)*(a+c)*(b+d))))
def candidates(n,p,places):
    q=Fraction(str(p)); delta=Fraction(1,2*10**places)
    return [x for x in range(n+1) if q-delta<=Fraction(100*x,n)<q+delta]
def regression(b,se):
    return {'OR':math.exp(b),'CI':[math.exp(b-Z*se),math.exp(b+Z*se)],'p_Wald':p_normal(b/se)}
def from_counts(M):
    (a,b),(c,d)=M
    return regression(math.log(a*d/(b*c)),math.sqrt(1/a+1/b+1/c+1/d))
def basemean(n, m, s, e):
    A,B=n
    D1,D2=s[0]**2/A,s[1]**2/B
    se=math.sqrt(D1+D2)
    df=(D1+D2)**2/(D1**2/(A-1)+D2**2/(B-1))
    obs=abs(m[0]-m[1])/se
    obs_pool=abs(m[0]-m[1])/math.sqrt(((A-1)*s[0]**2+(B-1)*s[1]**2)/(A+B-2)*(1/A+1/B))
    df_min=min(A-1,B-1)
    diff_min=abs(m[0]-m[1])-2*e
    s1,s2=s[0]+e,s[1]+e
    q=diff_min/math.sqrt(s1**2/A+s2**2/B)
    q_pool=diff_min/math.sqrt(((A-1)*s1**2+(B-1)*s2**2)/(A+B-2)*(1/A+1/B))
    return {'welch_t':obs,'welch_df':df,'welch_p':float(2*t.sf(obs,df)),
            'pooled_p':float(2*t.sf(obs_pool,A+B-2)),
            'rounded_welch_conservative_p_upper':float(2*t.sf(q,df_min)),
            'rounded_pooled_conservative_p_upper':float(2*t.sf(q_pool,A+B-2))}

n1,n2=W['arms'];p1,p2=W['recurrence_2yr_pct']
a_candidates,b_candidates=([[(x,n) for n in range(1,cap+1) for x in candidates(n,p,1)] for cap,p in ((n1,p1),(n2,p2))])
f_all=[(fisher(x,n-x,y,m-y),(x,n,y,m)) for (x,n),(y,m) in product(a_candidates,b_candidates)]
p_all=[(pearson(x,n-x,y,m-y),(x,n,y,m)) for (x,n),(y,m) in product(a_candidates,b_candidates)]
Z1={}
for key,(beta,se,orr,l,u,p) in W['logistic_table2'].items():
    f=regression(beta,se)
    imputed_se=math.log(u/l)/(2*Z)
    Z1[key]={**f,'printed':[beta,se,orr,l,u,p],
        'p_if_printed_OR_and_CI_width_are_same_Wald_model':p_normal(abs(math.log(orr))/imputed_se),
        'center_of_printed_CI':math.sqrt(l*u)}
rep=W['serious_n']
wang={'serious_pct':100*rep/n1,'abstract_denominators_up_to_85':[n for n in range(rep,n1+1) if rep in candidates(n,W['abstract_serious_pct'],1)],
 'full_n_possible_recurrence_counts':[candidates(n1,p1,1),candidates(n2,p2,1)],
 'small_n_fraction_candidates':[a_candidates,b_candidates], 'total_candidate_pairs':len(f_all),
 'fraction_candidate_fisher_min':min(f_all),'fraction_candidate_pearson_min':min(p_all),
 'invasion_pct':[17/85*100,18/76*100],'invasion_fisher':fisher(17,68,18,58),
 'male_fisher':fisher(70,15,63,13),'baseline_t':{k:basemean(W['arms'],v['mean'],v['sd'],v['half_printing_unit']) for k,v in W['baseline'].items()},
 'logistic':Z1}
assert wang['abstract_denominators_up_to_85']==[63]
assert wang['full_n_possible_recurrence_counts']==[[],[]]
assert all(v['rounded_welch_conservative_p_upper']<.05 for v in wang['baseline_t'].values())

G1=G['recurrence_totals'][1]-sum(G['recurrence_yes'][1:])
G2=G['n'][0]-G['recurrence_no'][0]
assert G1==G2==78 and candidates(G['n'][0],G['recurrence_first_yes_pct'],1)==[78]
assert [sum(G['progression_no']),sum(G['progression_yes'])]==G['progression_totals']
assert [a+b for a,b in zip(G['progression_no'],G['progression_yes'])]==G['n']
gont={'first_group_60_count_actual_pct':100*G['recurrence_yes'][0]/G['n'][0],
      'visit_residual_row_and_col':G1,'printed_sum_yes':sum(G['recurrence_yes']),
      'printed_sum_no':sum(G['recurrence_no']),'calibrating_progression_sums':G['progression_totals'],
      're_TUR_known_muscle_groups':G['n'][1]+G['n'][3],
      're_TUR_all_cumulative_crude_percent_lower_bounds':[100*(k[1]+k[3])/C['printed_large_cohort'][1] for k in (G['recurrence_yes'],G['progression_yes'])]}
a,b=V['arm_sizes_repeat_single'];p,q=V['progression_pct_repeat_single']
u,v=(candidates(a,p,2),candidates(b,q,2))
assert u==[3] and v==[8]
r,s=V['recurrence_counts_repeat_single']
assert [round(100*s/b,2),round(100*r/a,2)]==C['printed_recurrence_pct_single_repeat']
assert [q,p]==C['printed_progression_pct_single_repeat']
p_lo,p_hi=[(V['one_year_RFS_repeat_pct']+m*.005)/100 for m in (-1,1)]
km_ses=[100*math.sqrt(p*(1-p)/a) for p in (p_lo,p_hi)]
div={'progression_counts_repeat_single':[u[0],v[0]],'recurrence_pct_repeat_single':[100*r/a,100*s/b],
     'progression_two_sided_fisher':fisher(u[0],a-u[0],v[0],b-v[0]),
     'progression_p_LR_published':V['progression_logrank_p'],
     'one_year_KM_Greenwood_SE_pct_lower_bound_allowing_rounding':min(km_ses),
     'one_year_KM_Greenwood_SE_pct_reported':V['one_year_RFS_repeat_SE_pct']}
hashine={'aggregate_arm_total':sum(J['n_repeat_single']),
         'different_timepoint_percentage_point_difference':round(J['both_arm_DFS_5y_10y_pct'][0]-J['both_arm_DFS_5y_10y_pct'][1],2),
         'raw_comparisons_are_not_two_distinct_treatment_group_rates':True}
dou={'table2_diameter':from_counts(U['tumor_residue_by_diameter']),
     'table2_satellite_positive_control':from_counts(U['satellite_by_residue']),
     'ROC_integer_candidates_if_full_171_ordinary_threshold':[candidates(n,100*p,1) for n,p in zip(U['outcomes_recurrence_no_recurrence'],U['ROC_sensitivity_specificity'])]}
f=W['figure1_render']
R={'wang':wang,'gontero':gont,'divrik':div,'hashine':hashine,'dou':dou,
   'wang_figure1_24m':{'pixel_centers':f['y_centers_24m'],'S_pct':[100*(f['y_at_zero']-y)/(f['y_at_zero']-f['y_at_100']) for y in f['y_centers_24m']],
   'table1_rate_complements_pct':[100-p for p in W['recurrence_2yr_pct']]}}
def flat(s):
    s=unicodedata.normalize('NFKC',s)
    return re.sub(r'\s+','',s).casefold()
def verify_pixels(f,source):
    from PIL import Image
    from io import BytesIO
    b=subprocess.check_output(['pdftoppm','-f',str(f['pdf_page']),'-l',str(f['pdf_page']),'-singlefile','-r',str(f['dpi']),'-png',str(source)])
    pic=Image.open(BytesIO(b)).convert('RGB')
    assert list(pic.size)==f['dimensions']
    x=f['x_center_last']
    y=[[],[]]
    for i in range(x-f['marker_halfwidth'],x+f['marker_halfwidth']+1):
        for j in range(*f['yrange']):
            r,g,b=pic.getpixel((i,j))
            if b>r+55 and g>70:y[0].append(j)
            if r>b+100 and r>140:y[1].append(j)
    m=[median(g) for g in y]
    assert all(abs(a-b)<=1 for a,b in zip(m,f['y_centers_24m'])),m
    return {'color_pixel_count':[len(g) for g in y],'observed_marker_y':m}
if A.raw_dir:
    M=json.loads((H/'sources.json').read_text())
    r={}
    for name,v in M['files'].items():
        src=A.raw_dir/name
        if not src.exists() and v.get('optional'):
            r[name]={'unavailable_optional':True}
            continue
        blob=src.read_bytes()
        h=sha256(blob).hexdigest()
        if 'sha256' in v: assert h==v['sha256'],(name,'hash')
        for rng,ts in v.get('pdf_anchors',{}).items():
            a,sep,z=rng.partition('-')
            lines=subprocess.check_output(['pdftotext','-f',a,'-l',z if sep else a,'-layout',str(src),'-']).decode()
            for q in ts: assert flat(q) in flat(lines),(name,rng,q)
        if v.get('anchors'):
            if src.suffix=='.xml': lines=' '.join(ET.fromstring(blob).itertext())
            elif src.suffix=='.html': lines=unescape(re.sub(r'<[^>]+>','',blob.decode('utf-8-sig')))
            elif src.suffix=='.json': lines=json.dumps(json.loads(blob),ensure_ascii=False)
            else: lines=blob.decode('utf-8-sig')
            for q in v['anchors']: assert flat(q) in flat(lines),(name,q)
        r[name]={'anchors':sum(len(z) for z in v.get('pdf_anchors',{}).values())+len(v.get('anchors',[])),
                 'sha256':h}
    R['raw_checks']=r
    R['raw_figure_check']=verify_pixels(W['figure1_render'],A.raw_dir/'cn2022.pdf')
print(json.dumps(R,ensure_ascii=False,indent=2))
