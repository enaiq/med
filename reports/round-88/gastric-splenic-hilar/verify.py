#!/usr/bin/env python3
"""Recompute aggregate checks and verify publishers' public sources."""
import argparse, hashlib, html, itertools, json, math, re, subprocess, unicodedata
import xml.etree.ElementTree as ET
from decimal import Decimal, ROUND_HALF_UP
from html.parser import HTMLParser
from pathlib import Path
from statistics import median

base=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
args=p.parse_args()
d=json.loads((base/'source-values.json').read_text())
f=d['fuges'];fig=d['figure2'];r=d['rtypes'];j=d['jcog'];t=d['tvi']
a,b=f['mitt'];n=a+b
def rnd(x,q='0.1'):
    return float(Decimal(str(x)).quantize(Decimal(q),rounding=ROUND_HALF_UP))
def fisher(u,v,m,n):
    s=u+v
    w=[math.comb(m,i)*math.comb(n,s-i) for i in range(max(0,s-n),min(m,s)+1)]
    k=math.comb(m,u)*math.comb(n,v)
    assert sum(w)==math.comb(m+n,s)
    return sum(x for x in w if x<=k)/sum(w)
def chisq(u,v,m,n):
    e=(u+v)/(m+n)
    q=(u/m-v/n)**2/(e*(1-e)*(1/m+1/n))
    return math.erfc(math.sqrt(q/2))
def pair_sds(x,y,sd,n):
    m=(x+y)/2
    return math.sqrt(((n-2)*sd[0]**2/2+(n-2)*sd[1]**2/2+n*((x-m)**2+(y-m)**2)/2)/(n-1))
initial=[sum(g) for g in f['position_2023']]
followup=[sum(g) for g in f['position_2024']]
assert initial==f['mitt'] and followup==[323,263]
last_count_options=[x for x in range(a+1) if rnd(100*x/a)==f['position_pct_2024'][0][-1]]
assert last_count_options==[18] and a-sum(f['position_2024'][0][:-1])==18
means=[sum(f[k])/2 for k in ['arm_means_2023','arm_means_2024']]
pooled_sds=[pair_sds(*f[k],f['arm_sd'],sum(f['mitt'])) for k in ['arm_means_2023','arm_means_2024']]
res={'mitt_reconstructed':[x-y for x,y in zip(f['assignment'],f['excluded'])],
     'baseline':{'position_column_sums_2023':initial,'position_column_sums_2024':followup,'only_count_matching_pct_and_column':last_count_options,'if_78_then_pct':100*78/a,
     'male_pct_526':100*sum(f['male'])/n,'male_pct_536':100*sum(f['male'])/sum(f['assignment']),
     'pooled_means':means,'pooled_sd_positive_control':pooled_sds,
     'mean_rounded_source_interval_2024':[round(means[1]-.05,3),round(means[1]+.05,3)],
     'published_overall_interval':[round(f['overall_age']-.05,3),round(f['overall_age']+.05,3)]},
     'power_arithmetic':{'planned_retained_if_exact_20pct_dropout':f['planning']['each_planned']*(1-f['planning']['expected_dropout']),
     'required_randomized_per_arm_at_that_rate':math.ceil(f['planning']['each_needed']/(1-f['planning']['expected_dropout'])),
     '20pct_as_add_on_unrounded':f['planning']['each_needed']*(1+f['planning']['expected_dropout']),
     'largest_loss_fraction_that_retains_224_of_268':1-f['planning']['each_needed']/f['planning']['each_planned']},
     'tvi':{'if_using_metastatic_case_count':t['n_positive']*t['survival_positive_pct']/100,
            'using_metastatic_percentage':100*t['n_positive']/t['arm_size']*t['survival_positive_pct']/100}}
assert rnd(res['tvi']['using_metastatic_percentage'])==t['reported_index']
def pct(y,y0,y100):
    return 100*(y0-y)/(y0-y100)
def color_interval(y):
    return [fn(pct(y+dy,fig['row_0']+d0,fig['row_100']+d100)
          for dy,d0,d100 in itertools.product((-fig['center_uncertainty'],fig['center_uncertainty']),
                                             (-fig['row_uncertainty'],fig['row_uncertainty']),
                                             (-fig['row_uncertainty'],fig['row_uncertainty']))) for fn in (min,max)]
res['figure2']={}
for v,k in zip(fig['panels'],['df5y','os5y']):
    y=v['d2_y']
    printed=f[k][1]
    risk=v['no_at_risk_d2'][-1]
    cap=math.floor((printed+0.05)*b/100)
    control=pct(y,fig['row_0'],fig['row_100'])
    res['figure2'][v['label']]={
        'followup_near60_pixel_control':control,'control_coordinate_sensitivity':color_interval(y),
        'publication_control':printed,'curve_minus_publication_control_pp':control-printed,
        'near60_pixel_exp':pct(v['d2_plus_y'],fig['row_0'],fig['row_100']),'publication_exp':f[k][0],
        'control_r60_and_ratio_percent':[risk,100*risk/b],'max_risk_after_t_given_rounded_S':cap,
        'minimum_boundary_events_needed_if_same_risk_table_and_text':risk-cap}
cases={}
for key,printed in r['p_chisq'].items():
    u,v=r[key]
    cases[key]={'pearson_all':chisq(u,v,a,b),'fisher_all':fisher(u,v,a,b),'printed':printed}
u,v=r['gastric_cancer_death']
cases['gastric_cancer_death']['pearson_among_deaths']=chisq(u,v,*r['all_cause_death'])
cases['gastric_cancer_death']['fisher_among_deaths']=fisher(u,v,*r['all_cause_death'])
res['table2']={'reported_os_difference':r['reported_os_difference_tbl'],
    'footnote_OS_difference_D2_minus_D2plus':(f['os5y'][1]-f['os5y'][0])/100,
    'mortality_difference_D2_minus_D2plus':(f['os5y'][0]-f['os5y'][1])/100,
    'first_recurrence_parts_sum':[sum(r[k][i] for k in ('local','splenic_hilar','peritoneum','liver','multiple_sites','other_uncertain')) for i in (0,1)],
    'counts_and_tests':cases}
assert res['table2']['first_recurrence_parts_sum']==r['total_rec']
assert rnd(cases['gastric_cancer_death']['pearson_among_deaths'],'0.01')==.21
assert rnd(cases['gastric_cancer_death']['pearson_all'],'0.01')==.02
res['jcog']={}
for k,(u,v) in j['event_num'].items():
    m,n=j['assigned']
    pct_j=[100*u/m,100*v/n]
    assert [rnd(p) for p in pct_j]==j['jp_pct'][k]
    res['jcog'][k]={'pct':pct_j,'printed_cn_pct':j['printed_cn_pct'][k],
        'printed_exaggeration_pp':[z-x for x,z in zip(pct_j,j['printed_cn_pct'][k])],
        'pearson':chisq(u,v,m,n),'fisher':fisher(u,v,m,n)}
res['jcog']['noninferiority']={'original_level':j['ni_ci_level'],'margin':j['ni_bound'],'upper':j['ni_ci'][1],'p':j['published_ni_p'],
    'os5y_splenectomy_then_preserve':j['published_os5y'],'cn_sequential_os':j['printed_cn_os5y']}

class HTML(HTMLParser):
    def __init__(self,s):
        super().__init__();self.seq=[];self.feed(s)
    def handle_data(self,s):self.seq.append(s)
def norm(s):
    return re.sub(r'[\s\u0007\u200b\u00ad]+','',unicodedata.normalize('NFKC',html.unescape(s)).casefold()).replace('−','-').replace('–','-')
if args.raw_dir:
    checks={}
    ss=json.loads((base/'sources.json').read_text())
    for z in ss['pinned']:
        fn=args.raw_dir/z['file']; buf=fn.read_bytes()
        assert hashlib.sha256(buf).hexdigest()==z['sha256'],fn.name
        typ=z['type']
        if typ=='pdf':
            cmd=['pdftotext','-layout']
            if 'range' in z:
                cmd+=['-f',str(z['range'][0]),'-l',str(z['range'][1])]
            txt=subprocess.check_output(cmd+[str(fn),'-'],text=True)
        elif typ=='xml':
            txt=' '.join(ET.fromstring(buf).itertext())
        elif typ=='json':
            q=json.loads(buf)
            if fn.name.endswith('2015.json'):
                txt=' '.join(HTML(q['message']['abstract']).seq)
            elif fn.name=='trial.json':
                section=q['protocolSection']
                assert section['outcomesModule']['primaryOutcomes'][0]['measure']==f['registered_primary']
                assert section['outcomesModule']['primaryOutcomes'][0]['timeFrame']=='36 months'
                assert section['designModule']['enrollmentInfo']=={'count':536,'type':'ESTIMATED'}
                txt=json.dumps(section,ensure_ascii=False)
            else:
                txt=json.dumps(q,ensure_ascii=False)
        elif typ=='jpeg':
            assert buf[:3]==b'\xff\xd8\xff'
            try:
                from PIL import Image
            except ImportError:
                checks[fn.name]='digest verified; optional Pillow unavailable'
            else:
                im=Image.open(fn).convert('RGB')
                assert list(im.size)==fig['image_xy']
                for p2 in fig['panels']:
                    for dx in (15,50):
                        obs={'d2':[],'d2_plus':[]}
                        for x in range(p2['last_x']-dx-6,p2['last_x']-dx+7):
                            for y in range(420,660):
                                rr,gg,bb=im.getpixel((x,y))
                                if max(rr,gg,bb)<80 and rr<37: obs['d2'].append(y)
                                if rr>180 and gg<125 and bb<100: obs['d2_plus'].append(y)
                        assert all(median(v)==p2[k+'_y'] for k,v in obs.items())
                checks[fn.name]='size and eight tail center reads'
            continue
        else:
            txt=' '.join(HTML(buf.decode('utf-8')).seq)
        miss=[x for x in z['anchors'] if norm(x) not in norm(txt)]
        assert not miss,(fn.name,miss)
        checks[fn.name]=len(z['anchors'])
    res['raw_checks']=checks
print(json.dumps(res,indent=2,ensure_ascii=False,sort_keys=True))
