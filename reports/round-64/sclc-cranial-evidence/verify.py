#!/usr/bin/env python3
"""Audit of published aggregate data only. Python 3.10+; Poppler optional for --raw-dir."""
from argparse import ArgumentParser
from hashlib import sha256
from html import unescape
from itertools import product
import json,math,re,subprocess,unicodedata
from pathlib import Path
from fractions import Fraction
from xml.etree import ElementTree as ET

HERE=Path(__file__).resolve().parent
P=ArgumentParser()
P.add_argument('--raw-dir',type=Path)
A=P.parse_args()
D=json.loads((HERE/'source-values.json').read_text())
E,C,O=(D[k] for k in ('english','chinese','other'))

def pearson(a,b):
    k=len(a)-1
    s=sum(a);t=sum(b);n=s+t
    x=sum((n*u-s*(u+v))**2/(s*t*(u+v)) for u,v in zip(a,b) if u+v)
    p=math.erfc(math.sqrt(x/2))
    if k==3: p+=math.sqrt(2*x/math.pi)*math.exp(-x/2)
    assert k in (1,3)
    return x,p

def fisher(a,b):
    assert len(a)==len(b)==2
    m=a[0]+b[0]; n=a[1]+b[1]; s=sum(a)
    possible=[math.comb(m,x)*math.comb(n,s-x) for x in range(max(0,s-n),min(s,m)+1)]
    obs=math.comb(m,a[0])*math.comb(n,a[1])
    return float(Fraction(sum(y for y in possible if y<=obs),sum(possible)))

def tab(v):
    a,b,p=v
    x,pr=pearson(a,b)
    out={'sum':[sum(a),sum(b)],'published_p':p,'pearson_p':pr,'pearson_x2':x,
         'percent_by_arm':[[round(100*z/sum(w),2) for z in w] for w in (a,b)]}
    if len(a)==2:
        df=abs(a[0]*b[1]-a[1]*b[0]); n=sum(a)+sum(b)
        s=sum(a);t=sum(b);c=a[0]+b[0];d=a[1]+b[1]
        x=n*max(0,df-n/2)**2/(s*t*c*d)
        out.update(fisher_two_sided=fisher(a,b),yates_two_sided=math.erfc(math.sqrt(x/2)))
    return out

R={'baseline_tables':{k:{g:{a:tab(v) for a,v in d[g].items()} for g in ('CR','PR')} for k,d in [('English',E),('Chinese',C)]}}
def candidates(n,p):
    return [x for x in range(n+1) if Fraction(str(p))-Fraction(1,20)<=Fraction(100*x,n)<Fraction(str(p))+Fraction(1,20)]
cnt=[candidates(n,p) for n,p in zip(E['arm_sizes'],E['brain_rates'])]
assert cnt==[[34],[11],[43],[]]
res=E['observed_brain_events_total']-sum(t[0] for t in cnt if t)
dmatch=[n for n in range(res,E['arm_sizes'][-1]+1) if res in candidates(n,E['brain_rates'][-1])]
assert dmatch==[52]
assert [candidates(n,p) for n,p in zip(C['arm_sizes'],C['brain_rates'])]==[[e] for e in C['brain_events']]
ce=C['brain_events'];cn=C['arm_sizes']
R['brain_denominators']={
 'English_rounded_count_solutions':cnt,'residual_if_first_three_are_crude':res,'residual_possible_denominators_up_to_53':dmatch,
 'English_nonPCI_PR_24_of_53_pct':100*res/E['arm_sizes'][-1],
 'Chinese_crude_total':sum(ce),
 'Chinese_crude_pct':[100*e/n for e,n in zip(ce,cn)],
 'Chinese_fisher_CR_PR':[fisher([ce[i],cn[i]-ce[i]],[ce[i+1],cn[i+1]-ce[i+1]]) for i in (0,2)],
 'English_fisher_under_crude_hypothesis_CR_and_PR_n52':[fisher([34,165],[11,18]),fisher([43,296],[24,28])],
 'Wu_19_denominator_63_pct':100*O['Wu2023_total_admitted_responders_noPCI_BM_prePCI_MRI_found'][-1]/O['Wu2023_total_admitted_responders_noPCI_BM_prePCI_MRI_found'][-2]}
def mri(d):
 den=sum(d['arm_sizes'][i] for i in (0,2));num=sum(d['pre_PCI_MRI'])
 return {'screened_before_PCI':num,'PCI':den,'residual':den-num,'pct':100*num/den}
R['pre_PCI_MRI']={ 'English':mri(E),'Chinese':mri(C)}
R['Chinese_parent_counts']={'registration_estimated':O['chest_registry_estimated'],'published_randomized':sum(O['chest_trial_2020_randomized']),'Chinese_retrospective_responder_subgroup':sum(C['arm_sizes']),'English_center_pool':sum(E['arm_sizes'])}

z=1.959963984540054
R['KPS_information_bound']={}
for key,(n,h,l,u,p) in C['KPS_90_versus_80'].items():
 se=math.log(u/l)/(2*z)
 maxse=math.log((u+0.005)/(l-0.005))/(2*z)
 rec={'n_people':n,'published_HR_CI_P':[h,l,u,p], 'se_display':se,'max_se_with_rounding':maxse,
      'smallest_possible_binary_se_if_everyone_had_event':2/math.sqrt(n),
      'events_min_given_rounding':math.ceil(4/maxse**2),
      'conditional_HR_CI_for_10_units_if_per_point':[x**10 for x in (h,l,u)]}
 assert rec['events_min_given_rounding']>n
 R['KPS_information_bound'][key]=rec
h,l,u,p=E['CR_univariate_PCI_HR_CI_P']
se=math.log(u/l)/(2*z)
p_list=[math.erfc(abs(math.log(hh))*2*z/math.log(uu/ll)/math.sqrt(2)) for hh,ll,uu in product((h-.005,h+.005),(l-.005,l+.005),(u-.005,u+.005))]
R['English_CR_cox_contrast']={'printed':[h,l,u,p], 'conditional_wald_p':math.erfc(abs(math.log(h))/se/math.sqrt(2)),
  'conditional_rounding_p_extremes':[min(p_list),max(p_list)],
  'figure_logrank_p':E['CR_Fig1b_logrank_P'],
  'sex_totals_table1':list(map(sum,zip(*E['CR']['sex'][:2]))),'sex_totals_table3':E['CR_Table3_sex'],
  'stage_counts_table1':list(map(sum,zip(*E['CR']['stage'][:2]))),'stage_labels_table3':E['CR_Table3_stage_labels']}
R['published_pairing']={'Auperin_upper_shift':round(O['China2012_Auperin_RR_CI'][2]-O['Auperin_1999_RR_CI_P'][2],3),
 'Slotman_upper_shift':round(O['China2012_Slotman_HR_CI'][2]-O['Slotman_2007_HR_CI_P'][2],3),
 'Auperin_Table2_extensive_total_pct':100*sum(O['Auperin_table2_initial_extensive'])/sum(O['Auperin_table2_arm_total']),
 'Auperin_Table2_limited_count':sum(O['Auperin_table2_arm_total'])-sum(O['Auperin_table2_initial_extensive']),
 'Auperin_Table3_DFS_3yr_treatment_pct':round(sum(O['Auperin_table3_DFS_control_3yr_and_absolute_gain_pct']),2),
 'Auperin_Table3_DFS_3yr_relative_increase_pct':100*O['Auperin_table3_DFS_control_3yr_and_absolute_gain_pct'][1]/O['Auperin_table3_DFS_control_3yr_and_absolute_gain_pct'][0],
 'Auperin_3yr_OS_percentage_point_difference':round(O['Auperin_3yr_OS'][0]-O['Auperin_3yr_OS'][1],3),
 'Slotman_1yr_OS_percentage_point_difference':round(O['Slotman_1y_OS'][0]-O['Slotman_1y_OS'][1],3),
 'Takahashi_interim_predictive_probability':O['Takahashi_interim_predictive_superiority_pct']/100}

def flat(s):
    s=unicodedata.normalize('NFKC',s)
    return re.sub(r'\s+','',s).casefold()
if A.raw_dir:
    M=json.loads((HERE/'sources.json').read_text())
    r={}
    for name,v in M['files'].items():
        f=A.raw_dir/name
        if not f.exists() and v.get('optional_alternate_to') and (A.raw_dir/v['optional_alternate_to']).exists():
            r[name]={'not_fetched_in_this_run':True,'substitute_checked':v['optional_alternate_to']}
            continue
        b=f.read_bytes(); h=sha256(b).hexdigest()
        if 'sha256' in v: assert h==v['sha256'],(name,'hash')
        for lim, rr in v.get('pdf_anchors',{}).items():
            a,sep,c=lim.partition('-')
            s=subprocess.check_output(['pdftotext','-f',a,'-l',c if sep else a,'-layout',str(f),'-']).decode()
            for t in rr: assert flat(t) in flat(s),(name,lim,t)
        if 'anchors' in v:
            if f.suffix=='.xml': s=' '.join(ET.fromstring(b).itertext())
            elif f.suffix=='.html': s=unescape(re.sub(r'<[^>]*>','',b.decode('utf-8-sig')))
            else: s=b.decode()
            for t in v['anchors']: assert flat(t) in flat(s),(name,t)
        r[name]={'anchors':sum(len(q) for q in v.get('pdf_anchors',{}).values())+len(v.get('anchors',[])),
                 'checked_sha256':h if 'sha256' in v else None}
    R['raw_checks']=r
print(json.dumps(R,ensure_ascii=False,indent=2))
