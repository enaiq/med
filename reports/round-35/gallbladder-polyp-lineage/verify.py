#!/usr/bin/env python3
"""Recompute the published aggregate comparisons. Raw mode anchors the source transcriptions."""
from pathlib import Path
import argparse, hashlib, json, math, re, subprocess, unicodedata
from xml.etree import ElementTree as ET

HERE=Path(__file__).resolve().parent
data=json.loads((HERE/'source-values.json').read_text())
pubs=json.loads((HERE/'sources.json').read_text())
p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
a=p.parse_args()
def normalize(s):
    return unicodedata.normalize('NFKC',s).replace('􀆰','.').replace('．','.').replace('−','-').replace('－','-')
def getpdf(x,page=None):
    args=['pdftotext','-layout']
    if page: args+=['-f',str(page),'-l',str(page)]
    return normalize(subprocess.check_output(args+[str(x),'-'],text=True))
def compact(s):
    return re.sub(r'\s+','',normalize(s))
if a.raw_dir is not None:
    for f,v in pubs['snapshots'].items():
        assert hashlib.sha256((a.raw_dir/f).read_bytes()).hexdigest()==v['sha256'], f
    ztext=getpdf(a.raw_dir/'zhang.pdf')
    t3=getpdf(a.raw_dir/'zhang.pdf',8)
    t4=getpdf(a.raw_dir/'zhang.pdf',9)
    for line in (
      '10 1 243 28','11 2 113 27','12 3 103 31','CEA','459 例胆囊息肉患者癌胚抗原缺失 324','CA19⁃9 缺失 348','360 例',
      '<1 1 267 55','57','29'
    ):
        assert compact(line) in compact(ztext if line in ('CEA','360 例') else t3),line
    for line in ('-2.505 -0.863 8.431 0.082 0.015 ~ 0.443','-1.087 0.272 15.975 0.337 0.198 ~ 0.575',
                 '1.307 0.316 17.056 3.694','0.520 0.335 2.409 1.682','25、27、100、0、26、72、98','43%、53%、70%'):
        assert compact(line) in compact(t4),line
    for line in ('72.6%','对2 272例'):
        assert compact(line) in compact((a.raw_dir/'wu.html').read_text()),line
    jp=(a.raw_dir/'li-rendered.md').read_text()
    for row in ['| 10 | 228 | 15','| 11 | 97 | 16','| 12 | 86 | 17','| 单发 | 291 | 22','384 | 20','44 | 12','97 | 16']:
        assert compact(row) in compact(jp),row
    cg=getpdf(a.raw_dir/'consensus.pdf')
    assert compact('对于最大径>10 mm') in compact(cg)
    assert compact('6 个月内 PLG 增大>2 mm') in compact(cg)
    sh=getpdf(a.raw_dir/'sun.pdf')
    assert '645/41' in compact(sh) and '41(2.9%)' in compact(sh)
    js=ET.parse(a.raw_dir/'kaiser.xml')
    tab=js.findall('.//table-wrap')[1]
    s=' '.join(tab.itertext())
    assert '128.2' in s and '33.4' in s
    assert '507' in ''.join(js.getroot().itertext()) and '1549' in compact(''.join(js.getroot().itertext())).replace(',','')
    assert '588 cases' in (a.raw_dir/'zhang21.xml').read_text()

def rho(a,b):
    return sum((x-sum(a)/len(a))*(y-sum(b)/len(b)) for x,y in zip(a,b))
def fit_line(a,b):
    scale=rho(a,b)/rho(a,a)
    return sum(b)/len(b)-scale*sum(a)/len(a), scale
def share(a,b): return a/b
def or2(a,b,c,d): return a*d/(b*c)
def p_pearson_2x2(a,b,c,d):
    n=a+b+c+d
    x=n*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return x,math.erfc(math.sqrt(x/2))
def pct(x,y): return 100*x/y
def logistic(x):return 1/(1+math.exp(-x))
def logit(p):return math.log(p/(1-p))

z=data['zhang2020']; l=data['li2025']; c=data['chattopadhyay2005']; s=data['sun2019']; k=data['kaiser2020']; bayes=data['li2023_bayes']
n=z['table3_diameter_n_pos']
n0=sum(j[0] for j in n.values())
m2,m3=[tuple(n0-missing for missing in z['table'+n+'_ten_twelve_missing_cea_ca199']) for n in ('2','3')]
assert m2==(99,111) and m3==(135,111)
nsmax=min(m3); limit=4/math.sqrt(nsmax)
wald={}
for name,(b,se,w,o,lo,hi) in z['table4_beta_se_wald_or_lcl_ucl'].items():
    se_positive=abs(se)
    wald[name]={'display':[b,se,w,o,lo,hi],'exp_beta':math.exp(b),
      'Wald':(b/se)**2,'CI_using_positive_se':[math.exp(b-1.96*se_positive),math.exp(b+1.96*se_positive)],
      'minimum_n_given_largest_rounded_SE':math.ceil(16/(se_positive+0.0005)**2),'below_bound':se_positive+0.0005<limit}
tp=z['fig1_points_text']
maxx=z['fig1_points_axis_pixels_0_100']
xp={name:(x-maxx[0])*100/(maxx[1]-maxx[0]) for name,x in z['fig1_predictor_tick_x'].items()}
b0,b1=fit_line([(x-maxx[0])*300/(maxx[1]-maxx[0]) for x,p in z['fig1_risk_axis_ticks']],
               [logit(p) for x,p in z['fig1_risk_axis_ticks']])
rates={key:[logistic(b0+b1*(tp['diameter-'+str(mm)]+base)) for mm in (10,11,12)]
       for key,base in [('multiple_pedunculated_low_markers',0),('single_broad_base',tp['single']+tp['broad-base'])]}
odds_ratio_12_vs_11=math.exp(z['table4_beta_se_wald_or_lcl_ucl']['diameter-12'][0]-z['table4_beta_se_wald_or_lcl_ucl']['diameter-11'][0])
new_d={mm:[sum(nn),nn[1]] for mm,nn in l['table1_diameter_non_pos'].items()}
same_mm={mm:[old[0],old[1],new_d[mm][1]] for mm,old in n.items() if old[0]==new_d[mm][0]}
mn=l['table1_multiplicity_non_pos']
mb=l['table1_base_non_pos']
test_li={}
for cohort,(tn,fn,fp,tpred) in l['table2_tn_fn_fp_tp'].items():
    total=tn+fn+fp+tpred
    test_li[cohort]={'n':total,'sensitivity':share(tpred,fn+tpred),
      'specificity':share(tn,tn+fp),'accuracy':share(tn+tpred,total),
      'ppv':share(tpred,fp+tpred),'n_neoplasia':fn+tpred}
ct={}
for key,op in [('gt10',lambda x:x>10),('ge10',lambda x:x>=10),('gt15',lambda x:x>15)]:
    tn=tot=positives=0
    for d,N,C in c['table1_size_total_cancer']:
        if op(d): tot+=N;positives+=C
        else: tn+=N-C
    ct[key]={'count':[positives,tot],'pct':pct(positives,tot),'sensitivity':positives/3,'specificity':tn/20}
journal_pct={}
for name in ('preop','path'):
    tab=z['table1_'+name+'_size_10_12_and_13plus']
    numer=sum(row[0] for row in tab);denom=sum(map(sum,tab))
    journal_pct[name]=[numer,denom,pct(numer,denom)]
asrt=data['zhang2021_abstract']
ans={
 'zhang2020':{'marker_counts':{'table2':m2,'table3':m3},'n_complete_case_upper':nsmax,
   'ml_se_lower_bound':limit,'table4_rowwise':wald,'fig1_scores_digitized':xp,
   'logit_fit':[b0,b1],'fit_predicted_risks_using_text_scores':rates,
   'table4_odds_ratio_12_vs_11':odds_ratio_12_vs_11,
   'pathology_confirmed_malignancy_n_and_rate':{label:[cts[-1],sum(cts),share(cts[-1],sum(cts))] for label,cts in z['table2_pathology'].items()},
   'non_neoplastic_pct_among_ge10_by_source_size':journal_pct},
 'li2025':{'same_diameter_denominator_old_new_positive':same_mm,
   'old_and_new_shown_n_training_10_15':[asrt['subgroups'][1],sum(x[0] for x in new_d.values())],
   'classification_risk_counts':test_li,
   'diagnosed_neoplasia_2020_2025_by_single_multiple':{'2020':{x:pct(pos,den) for x,(den,pos) in z['table3_multiplicity_n_pos'].items()},
   '2025':{x:pct(pos,non+pos) for x,(non,pos) in mn.items()}},
   'multiplicity_chi2_p':p_pearson_2x2(*mn['single'],*mn['multiple']),
   'base_chi2_p':p_pearson_2x2(*mb['pedunculated'],*mb['broad']),
   'base_if_Z_p':math.erfc(l['table1_base_printed_Z_and_P'][0]/math.sqrt(2))},
 'independent_reads':{'bayes_accuracy_witness':[pct(524,640),pct(98,119)],'bayes_abstract_and_graphical_abstract_cutoff_months':[bayes['abstract_month_last'],bayes['fig_abstract_month_last']],'chattopadhyay_size_threshold':ct,'sun_blood_flow_pct':pct(s['blood_flow_n'],s['cohort_n']),
   'kaiser_polyps_cancer_cumulative_pct':[pct(*x) for x in k['with_without_polyps_cancers_and_n']],
   'kaiser_zero_event_followup_context':[k['evolved_ge10_n'],k['evolved_ge10_post_growth_person_years'],k['evolved_ge10_post_growth_cancers']]}
}
assert len(same_mm)==3 and sum(x['below_bound'] for x in wald.values())==4
assert abs(test_li['test']['accuracy']-.68)<.005
assert ct['ge10']['pct']==50 and ct['gt10']['pct']==75 and ct['gt15']['pct']==100
print(json.dumps(ans,ensure_ascii=False,indent=2))
