#!/usr/bin/env python3
"""Rebuild published aggregate comparisons; no participant records."""
import argparse
import hashlib
import html
import json
import math
import re
from pathlib import Path
from statistics import NormalDist
import xml.etree.ElementTree as ET

here=Path(__file__).resolve().parent
d=json.loads((here/'source-values.json').read_text())
ap=argparse.ArgumentParser()
ap.add_argument('--raw-dir',type=Path)
arg=ap.parse_args()
coh=d['precursor']; t=d['dysplasia_trial']; g=d['general_trial']
nd=NormalDist(); crit=nd.inv_cdf(.975)
def sq(x):return x*x

def raw_check(p):
    for s in json.loads((here/'sources.json').read_text()):
        if 'file' in s:
            content=(p/s['file']).read_bytes()
            assert len(content)==s['bytes'] and hashlib.sha256(content).hexdigest()==s['sha256'],s['file']
    e=ET.parse(p/'precursor_original.xml')
    def extract(tree,pmid): 
        art=next(a for a in tree.findall('.//PubmedArticle') if a.findtext('./MedlineCitation/PMID')==pmid)
        return ' '.join(''.join(x.itertext()) for x in art.findall('.//AbstractText'))
    q=extract(e,'8082069')
    for k in ('682 participants','3.5 years','52 (7.6%)','2.2 (0.7-7.5)','15.8 (5.9-42.2)','72.6 (29.8-176.9)'):assert k in q,k
    q=extract(e,'8261860')
    for k in ('323 deaths','2,127 deaths','1307 cases','5 1/4 years','3,318 individuals','6 years'):assert k in q,k
    full=ET.parse(p/'initial_pubmed.xml')
    for pm, ks in [('8360931',('1298 cases','2127 deaths','29,584')),('8360932',('324 deaths','167 occurred in the control','157 occurred in the supplement','6-year'))]:
        q=extract(full,pm)
        for k in ks:assert k in q,k
    e2=json.loads((p/'epmc2023.json').read_text())['resultList']['result'][0]
    assert '7 years of intervention' in ' '.join(e2['abstractText'].split())
    e3=json.loads((p/'epmc2022.json').read_text())['resultList']['result'][0]
    assert '6 years' in ' '.join(e3['abstractText'].split())
    if (p/'fan_plan.xml').is_file():
        q=extract(ET.parse(p/'fan_plan.xml'),'15647178')
        assert all(x in q for x in ('682','114','13.5','2.9 (1.6-5.2)','9.8 (5.3-18.3)','28.3 (15.3-52.3)'))
    q=extract(e,'19318634')
    assert 'P = .047' in q and '[corrected]' in q
    for f in ('clin-2020.html','clin-2019.html'):
        q=html.unescape(re.sub(r'<[^>]+>','', (p/f).read_text()))
        assert all(s in q for s in ('13.5','2.9','9.8','28.3','23.7%','76例')),f
        c=re.sub(r'\s+','',q)
        if f=='clin-2020.html':
            assert '重度异型增生(HGIN)者癌变风险显著高于轻、中度异型增生(LGIN)者' in c
            assert '13.5年随访癌变率75%' in c
            assert '18人进展为食管癌(23.7%)' in c
        else:
            assert 'LGIN）相当于轻、中度异型增生' in c
            assert '有18例进展为食管癌（23.7%）' in c

if arg.raw_dir:raw_check(arg.raw_dir)

def get_number(s):
    m=re.match(r'^\s*(\d+(?:\.\d+)?|\.\d+)\s*$',s)
    return float(m.group(1)) if m else None
def parse_hr(s):
    x=' '.join(s.split())
    m=re.match(r'^([0-9.]+) \(([0-9.]+)\s*[–—-]\s*([0-9.]+)\)',x)
    if not m: return None
    return tuple(map(float,m.groups()))
def clip(poly,a,b,c):
    # Keep a*x+b*y <= c for x=log(HR), y=standard error.
    out=[]
    for x,y in zip(poly,poly[1:]+poly[:1]):
        fx=a*x[0]+b*x[1]-c;fy=a*y[0]+b*y[1]-c
        if fx<=1e-13:out.append(x)
        if (fx<0 and fy>0) or (fx>0 and fy<0):
            z=fx/(fx-fy)
            out.append((x[0]+z*(y[0]-x[0]),x[1]+z*(y[1]-x[1])))
    return out
def fit_wald(h,l,u,p=None):
    if not (0<l<=h<=u):return {'valid':False,'status':'point_outside_displayed_bounds_or_reversed'}
    # Basis: independent rounding of point, each 95% log-symmetric interval endpoint and two-sided P to two decimals.
    hl,hu=math.log(h-.005),math.log(h+.005)
    ll,lu=math.log(l-.005),math.log(l+.005)
    ul,uu=math.log(u-.005),math.log(u+.005)
    ymin=max(0.0,(ul-lu)/(2*crit)); ymax=(uu-ll)/(2*crit)
    if ymax<ymin:return {'valid':False,'status':'rounding_no_symmetric_ci'}
    poly=[(hl,ymin),(hu,ymin),(hu,ymax),(hl,ymax)]
    for a,b,c in [(1,-crit,lu),(-1,crit,-ll),(1,crit,uu),(-1,-crit,-ul)]:
        if poly:poly=clip(poly,a,b,c)
    if not poly:return {'valid':False,'status':'rounding_no_symmetric_ci'}
    if p is None:return {'valid':True,'status':'interval_compatible'}
    zlo=nd.inv_cdf(1-min(1.,p+.005)/2)
    zhi=nd.inv_cdf(1-max(0.,p-.005)/2) if p>.005 else math.inf
    for sign in (1,-1):
        v=clip(poly,-sign,zlo,0)
        if math.isfinite(zhi) and v:v=clip(v,sign,-zhi,0)
        if v:return {'valid':True,'status':'interval_p_compatible'}
    return {'valid':False,'status':'rounding_no_p_compatible'}

lines=(here/'fan-tables.txt').read_text().splitlines()
spl=lines.index('[T3]')
two=[list(map(str.strip,l.split('|'))) for l in lines[lines.index('[T2]')+1:spl] if '|' in l and not l.startswith('#')]
three=[list(map(str.strip,l.split('|'))) for l in lines[spl+1:] if '|' in l and not l.startswith('#')]
assert len(two)==10 and all(len(x)==12 for x in two),[len(x) for x in two]
alabels=['overall','women','men','age_lt55','age_ge55']
audit=[]; table2={}; periods={}
for row in two:
    k,n,*cells=row; table2[k]=int(n)
    for j,grou in enumerate(alabels):
        hr=parse_hr(cells[2*j]);p=get_number(cells[2*j+1]);assert hr and p is not None
        q=fit_wald(*hr,p)
        if not q['valid']:audit.append({'row':k,'group':grou,'printed':[*hr,p],**q})
audit3=[]; cat='Total deaths'; periods[cat]=[]; graded3=0
for row in three:
    k,n,*cells=row
    if not k.startswith(('≤','>')):
        cat=k.rstrip(' a').strip()
        periods[cat]=[]
        continue
    assert cat is not None
    periods[cat].append(int(n))
    for j,grou in enumerate(alabels):
        text=cells[j*2]
        if text.strip()=='—':continue
        hr=parse_hr(text)
        if not hr:
            audit3.append({'row':cat,'period':k,'group':grou,'printed':text,'status':'interval_delimiter_or_field_malformed'})
        else:
            z=fit_wald(*hr)
            if not z['valid']:audit3.append({'row':cat,'period':k,'group':grou,'printed':hr,**z})
        graded3+=1
stable=['Total cancers','Cerebrovascular','Heart disease','Other']
assert sum(table2[j] for j in stable)==table2['Total deaths']==2832
assert table2['Esophageal cancer']+table2['Gastric cancer']+table2['Non-UGI cancer']==table2['Total cancers']
assert table2['Gastric cardia cancer']+table2['Gastric noncardia cancer']==table2['Gastric cancer']
for i in (0,1):assert sum(periods[j][i] for j in stable)==periods['Total deaths'][i],periods
assert round(t['fan_narrative_stroke']/table2['Total deaths']*100,1)==t['fan_printed_stroke_percent']
assert sum(t['fan_2023_table1'])==t['randomized']-t['lost']
assert coh['fan_2023_quoted_RR_CI']==coh['dawsey_1994_RR_CI']
assert coh['fan_2023_stated_years']==coh['late_years']
assert sum(t['jnci_arms_deaths'])==t['jnci_1993_deaths']

l,u=.79,1.43; h=1.21
se=(math.log(u)-math.log(l))/(2*crit)
z=math.log(h)/se
assert coh['cn_lgin_label_2019_2020'][:2]==[coh['wang_grades_cases'][0],coh['wang_grades_denominators'][0]]
C=sum(coh['wang_grades_cases'][:2]);N=sum(coh['wang_grades_denominators'][:2])
sN=coh['wang_grades_denominators'][2]
matches_75=[k for k in range(sN+1) if round(100*k/sN)==coh['cn_2020_other_paragraph_severe_printed_pct']]
assert matches_75==[]
result={
 'precursor':{
  'domestic_lgin_cited_mild_only_pct':100*coh['wang_grades_cases'][0]/coh['wang_grades_denominators'][0],
  'domestic_lgin_pooled_mild_moderate_cases_and_n':[C,N],
  'domestic_lgin_pooled_mild_moderate_pct':100*C/N,
  'domestic_lgin_pooled_minus_applied_mild_pct_pts':100*(C/N-coh['wang_grades_cases'][0]/coh['wang_grades_denominators'][0]),
  'severe_integer_numerator_matching_printed_75_pct_on_n23':matches_75,
  'cis_pct':100*coh['wang_CIS']['cases']/coh['wang_CIS']['denominator'],
  'source_crude_percent_early_then_late':[coh['early_cases']/coh['participants']*100,coh['late_cases']/coh['participants']*100],
  'late_over_early_RR_by_grade':[b[0]/a[0] for a,b in zip(coh['dawsey_1994_RR_CI'],coh['wang_2005_RR_CI'])],
  'fan_claimed_horizon_minus_source_years':coh['fan_2023_stated_years']-coh['early_years'],
  'wang_late_grade_percent':[x/y*100 for x,y in zip(coh['wang_grades_cases'],coh['wang_grades_denominators'])]
 },
 'dysplasia':{
  'early_domestic_and_jnci_death_counts':[t['domestic_1993_deaths'],t['jnci_1993_deaths']],
  'table2_exhaustive_causes_n':[table2[j] for j in stable],
  'table2_arithmetic_total':sum(table2[j] for j in stable),
  'same_table_swapping_narrative_stroke_total':sum(table2[j] for j in stable)+t['fan_narrative_stroke']-table2['Cerebrovascular'],
  'stroke_percent_day_end_from_narrative_then_table':[t['fan_narrative_stroke']/2832*100,table2['Cerebrovascular']/2832*100],
  'tab2_minus_tab3_period_sum':{j:table2[j]-sum(periods[j]) for j in stable+['Total deaths']},
  'published_log_wald_crosscheck_older_gastric':{'CI_geometric_center':math.sqrt(l*u),'P_if_printed_HR_and_CI_width':math.erfc(z/math.sqrt(2)), 'center_bounds_if_rounding':[math.sqrt((l-.005)*(u-.005)),math.sqrt((l+.005)*(u+.005))]},
  'table2_tested_cells':len(two)*5,
  'table2_discrepant_under_stated_wald_check':audit,
  'table3_displayed_ci_fields_checked':graded3,
  'table3_discrepant_under_stated_wald_check':audit3,
  'table3_reverse_intervals':sum(x['status']=='point_outside_displayed_bounds_or_reversed' for x in audit3)
 },
 'general':{
  'early_cancer_incidence_domestic_vs_jnci':[g['domestic_1993_incident_cancers'],g['jnci_1993_incident_cancers']],
  'identical_early_deaths':g['original_deaths'],
  'known_prior_correction_percent_threshold':[g['factor_D_2009_original_abstract_p_older'],g['factor_D_2009_corrected_p_older']]
 }
}
print(json.dumps(result,ensure_ascii=False,indent=2))
