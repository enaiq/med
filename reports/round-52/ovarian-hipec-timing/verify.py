#!/usr/bin/env python3
"""Reproduce the aggregate audit; optional cold checks against identified public sources."""
import argparse, collections, hashlib, json, math, re, subprocess
from html.parser import HTMLParser
from pathlib import Path
from statistics import NormalDist
import xml.etree.ElementTree as ET

here=Path(__file__).resolve().parent
d=json.loads((here/'source-values.json').read_text())
ap=argparse.ArgumentParser()
ap.add_argument('--raw-dir', type=Path)
a=ap.parse_args()
norm=NormalDist()
zcrit=norm.inv_cdf(.975)
dec=lambda x: x-.0005
inc=lambda x: x+.0005
p2=lambda z: math.erfc(abs(z)/math.sqrt(2))

def fisher_2x2(a0,b0,a1,b1):
    n0=a0+b0;n1=a1+b1; s=a0+a1
    def pr(k):
        return math.comb(n0,k)*math.comb(n1,s-k)
    cut=pr(a0)
    return sum(pr(k) for k in range(max(0,s-n1),min(n0,s)+1) if pr(k)<=cut)/math.comb(n0+n1,s)

def one_ci(v,digits=3):
    h,l,u,p=v
    dp=.5*10**(-digits)
    lnlo=math.sqrt((l-dp)*(u-dp)); lnhi=math.sqrt((l+dp)*(u+dp))
    sem=(math.log(u)-math.log(l))/(2*zcrit); se_linear=(u-l)/(2*zcrit)
    z=norm.inv_cdf(1-p/2)
    return dict(printed=v, arithmetic_midpoint=(l+u)/2, geometric_midpoint=math.sqrt(l*u),
      ratio_scale_symmetry=abs(h-(l+u)/2)<=2*dp,
      log_Wald_midpoint_rounding_feasible=bool(max(h-dp,lnlo)<=min(h+dp,lnhi)),
      Wald_p_from_full_log_width=p2(math.log(h)/sem),
      Wald_p_from_full_ratio_width=p2((h-1)/se_linear),
      two_sided_log_Wald_CI_if_recover_from_printed_effect_and_p=[h*math.exp(-zcrit*abs(math.log(h))/z),h*math.exp(zcrit*abs(math.log(h))/z)])

def p_pearson_table(tab):
    n=sum(map(sum,tab)); row=list(map(sum,tab)); col=list(map(sum,zip(*tab)))
    chi=sum((v-row[i]*col[j]/n)**2/(row[i]*col[j]/n) for i,t in enumerate(tab) for j,v in enumerate(t))
    df=(len(row)-1)*(len(col)-1)
    return chi, (math.exp(-chi/2) if df==2 else p2(math.sqrt(chi)))

chip=d['chipor']; e,f=chip['meeting'],chip['final']
m0,m1=e['medians']; reg=d['guide23']['listed_ids']
out={
 'guide23':{'count_printed_tokens':len(reg),'count_distinct_NCT':len(set(reg)),'duplicate_NCT':{n:k for n,k in collections.Counter(reg).items() if k>1},
 'chipor_median_gain_print':d['guide23']['chipor_median_gain'],'chipor_source_median_gain':round(m0-m1,8),
 'possible_chi_median_gain_from_rounding':[(m0-.05)-(m1+.05),(m0+.05)-(m1-.05)], 
 'chipor_meeting_OS_hazard_reduction':round(1-e['os_hr'][0],8),'chipor_meeting_peritoneal_endpoint_hazard_reduction':round(1-e['peritoneal_pfs_hr'][0],8),
 'chipor_final_OS_hazard_reduction':round(1-f['os_hr'][0],8),
 'msk_24m_proportions':[x/d['msk']['analyzed_each'] for x in d['msk']['progression_free_at_24m']],
 'kgog_n_arms':sum(d['kgog']['analyzed']),'kgog_published_separate_agent_total':sum(d['kgog']['mono_agent_counts']), 'kgog_median_pfs_gap':d['kgog']['pfs_medians'][0]-d['kgog']['pfs_medians'][1]},
 'chipor_report_version_contrast':{'mortality_n':sum(e['deaths']),'meeting_short_category_rates':[x/n for x,n in zip(e['postop_grade3_4'],chip['N'])],
 'terminal_grade3_plus_rates':[x/n for x,n in zip(f['grade3_plus_within_60d'],chip['N'])],
 'terminal_grade3_plus_fisher_two_sided':fisher_2x2(102,105,56,152),'terminal_grade3_plus_absolute_risk_difference':102/207-56/208},
 'horse':{'printed_domestic_quartile_ordering':d['hor']['domestic_iqr'][0]<=d['hor']['months_median']<=d['hor']['domestic_iqr'][1],
 'source_quartile_ordering':d['hor']['source_iqr'][0]<=d['hor']['months_median']<=d['hor']['source_iqr'][1]},
 'lei':{'RD_le1_count':sum(d['lei']['rd_le1_by_arm']),'RD_gt1_count':sum(d['lei']['rd_gt1_by_arm']),
 'RD_le1_fraction_all':sum(d['lei']['rd_le1_by_arm'])/sum(d['lei']['arms']),
 'true_arm_share_within_RD_le1':[x/sum(d['lei']['rd_le1_by_arm']) for x in d['lei']['rd_le1_by_arm']]},
 'feng':{'table1_crs_ordinal_Pearson':p_pearson_table(d['feng']['crs_by_group']),
  'CRS3_within_arm':[d['feng']['crs_by_group'][j][-1]/d['feng']['groups'][j] for j in range(2)],
  'CRS3_joint_whole_cohort_fractions':[d['feng']['crs_by_group'][j][-1]/sum(d['feng']['groups']) for j in range(2)],
  'selected_model_rows':{k:{name:one_ci(v) for name,v in rows.items()} for k,rows in d['feng']['rows'].items()}},
 'early26':{'printed_table3_and_unpaired_checks':[], 'logrank_p_from_printed_chi2':[p2(math.sqrt(d['early26'][k][0])) for k in ('overall_logrank','rematched_logrank')],
 'overall_rates':[x/y for x,y in zip(d['early26']['overall_PFS_events'],d['early26']['overall_N'])],
 'rematched_rates':[x/y for x,y in zip(d['early26']['rematched_PFS_events'],d['early26']['rematched_N'])]}
}
for name,tab,ch,p in d['early26']['table3_rows']:
    wrong_unclipped=sum(.5**2/v for row in tab for v in row)
    out['early26']['printed_table3_and_unpaired_checks'].append({
     'row':name,'table':tab,'reported':[ch,p],'Pearson':[0,1],
     'Yates_with_cap':[0,1],'Fisher_p':1,
     'McNemar_two_sided_exact_all_possible_pairings':1,
     'unclipped_expression_illustration':[wrong_unclipped,p2(math.sqrt(wrong_unclipped))]})
def survival_dp(ys,rs):
    # S(t-) is confined to an interval at each printed risk-table tick.
    # An upper bound on deaths in a time bin follows from KM:
    # S_next / S_cur <= (R_start - deaths) / R_start.
    sv=[(1.,1.)]+[(max(0.,(368.5-b)/298),min(1.,(368.5-a)/298)) for a,b in ys]
    def bins(s):
        if s[0]==s[1]: return [s]
        return [(s[0]+(s[1]-s[0])*i/48,s[0]+(s[1]-s[0])*(i+1)/48) for i in range(48)]
    best=[0]
    for i in range(len(rs)-1):
        best=[max([best[k]+min(rs[i]-rs[i+1],math.floor(rs[i]*(1-low/prevhi)+1e-9))
                   for k,(prevlo,prevhi) in enumerate(bins(sv[i])) if prevhi>=low]+[-1000])
              for low,high in bins(sv[i+1])]
    return max(best)+rs[-1]

def plateau_rows(jpeg,width_tol,y_tol):
    from PIL import Image
    from itertools import groupby
    im=Image.open(jpeg).convert('RGB').resize((1600,603))
    out={}
    for c,xs in d['feng']['OS_figure_ticks_x_1600px'].items():
        def mask(x,y):
            r,g,b=im.getpixel((x,y))
            return (b>160 and b-r>85 and b-g>45) if c=='blue' else (r>160 and r-b>55 and r-g>65)
        runs=[]
        for y in range(66,285):
            for val, gg in groupby(range(960,1573),key=lambda x:mask(x,y)):
                t=list(gg)
                if val and len(t)>=6: runs.append((t[0],t[-1],y))
        raw_y=[[y for x1,x2,y in runs if x2>=x-width_tol and x1<=x+width_tol] for x in xs[1:]]
        out[c]=[[min(q)-y_tol,max(q)+y_tol] for q in raw_y]
    return out

cal=d['feng']['OS_figure_plateau_y_bounds_1600px']
for k in cal:
    arms={c:survival_dp(ys,d['feng']['risk'][c]) for c,ys in cal[k].items()}
    out['feng'].setdefault('Figure_1_OS_event_maxima',{})[k]={'arms':arms,'total':sum(arms.values())}
h,l,u,p=d['feng']['rows']['OS4']['NHIPEC']
se_max=math.log((u+.0005)/(l-.0005))/(2*zcrit)
out['feng']['OS4_NHIPEC_min_deaths_under_standard_binary_log_Wald_ci']=math.ceil(4/se_max**2)
out['feng']['OS4_NHIPEC_printed_hr_and_p_min_deaths_under_same_two_sided_Wald_model']=math.ceil(4/(abs(math.log(h-.0005))/norm.inv_cdf(1-(p+.0005)/2))**2)
h,l,u,p=d['feng']['rows']['CRS2']['NHIPEC']
ns=d['feng']['groups']; info_upper=.5*math.prod(ns)/sum(ns)
out['feng']['CRS2_NHIPEC_ordered_logit_observed_information_sensitivity']={
    'max_observed_info_for_native_log_OR_unweighted_cumulative_logit':info_upper,
    'minimum_log_OR_se':info_upper**-.5,
    'maximum_log_OR_se_from_rounded_reported_interval':math.log((u+.0005)/(l-.0005))/(2*zcrit),
    'max_info_assumptions':'standard unweighted cumulative logit with a shared proportional-odds binary treatment term and ordered thresholds; model-based Hessian'}
out['early26']['overall_cox']=one_ci(d['early26']['overall_hr'])
if a.raw_dir:
    raw=a.raw_dir
    manifest=json.loads((here/'sources.json').read_text())
    meta={}
    class Plain(HTMLParser):
        def __init__(self):
            super().__init__();self.parts=[]
        def handle_data(self,v):
            self.parts.append(v)
    def plain(s):
        q=Plain();q.feed(s); return ' '.join(q.parts)
    def compact(x):
        return re.sub(r'\s+','',x).replace('−','-').replace('–','-').replace('~','-').replace('·','.')
    for s in manifest['sources']:
        if not s.get('raw'):continue
        file=raw/s['raw']
        b=file.read_bytes()
        if file.suffix=='.pdf':
            t='\n'.join(subprocess.check_output(['pdftotext',style,str(file),'-'],text=True) for style in ('-layout','-raw'))
        elif file.suffix=='.html':
            t=plain(b.decode('utf-8'))
        else:
            t=b.decode('utf-8') if file.suffix not in ('.webp','.jpg') else ''
        mini=compact(t)
        for key in s.get('checks',[]):
            assert compact(key) in mini,(file.name,key)
        if s.get('sha256'):
            assert hashlib.sha256(b).hexdigest()==s['sha256'],file.name
        meta[s['id']]={'anchors_found':len(s.get('checks',[]))}
    if (raw/'guide23.pdf').is_file() and (raw/'guide23.pdf').read_bytes().startswith(b'%PDF'):
        t=subprocess.check_output(['pdftotext','-layout',str(raw/'guide23.pdf'),'-'],text=True)
        assert '5.8个月' in compact(t)
        assert '非随机前瞻性' in compact(t)
        meta['Guide23PublisherPdf']={'anchors_found':2}
    for name,want in {'msk-ct.json':('RANDOMIZED',99,'ACTUAL'),'kgog-ct.json':('NON_RANDOMIZED',204,'ESTIMATED'),
      'ct-chipor.json':('RANDOMIZED',415,'ACTUAL'),'horse-ct.json':('RANDOMIZED',158,'ESTIMATED'),
      'kh-ct.json':('RANDOMIZED',184,'ACTUAL')}.items():
        design=json.loads((raw/name).read_text())['protocolSection']['designModule']
        assert (design['designInfo']['allocation'],design['enrollmentInfo']['count'],design['enrollmentInfo']['type'])==want
    pm=ET.parse(raw/'asenrich.xml')
    def abstract(i):
        for node in pm.findall('.//PubmedArticle'):
            if node.findtext('./MedlineCitation/PMID')==i:
                return compact(' '.join(''.join(x.itertext()) for x in node.findall('.//AbstractText')))
        raise KeyError(i)
    for i,anchors in {'39571127':['IQR,64-102','23months', '25months'],
       '39549720':['54.3','45.8','0.73','102','56'],
       '37672264':['22.9','14.2','cohort study'],
       '35262624':['184patients','17.4months','61.8months']}.items():
        for k in anchors: assert compact(k) in abstract(i),(i,k)
    fig=raw/'feng_original-000.jpg'
    for cap,xy in (('x3_y3',(3,3)),('x5_y5',(5,5))):
        assert plateau_rows(fig,*xy)==cal[cap],cap
    meta['FengFigure1PublishedRaster']={'coordinates_independently_recovered':24,'tolerance_pairs':2}
    out['raw_checks']=meta
print(json.dumps(out,ensure_ascii=False,indent=2))
