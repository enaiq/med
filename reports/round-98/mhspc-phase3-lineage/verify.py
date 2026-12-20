#!/usr/bin/env python3
"""Check published aggregate fields and controls. Optionally check exact public source bytes."""
import argparse
import hashlib
import json
import re
import subprocess
import unicodedata
import xml.etree.ElementTree as ET
from html.parser import HTMLParser
from pathlib import Path
from math import comb, erfc, log, sqrt

HERE=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--raw-dir', type=Path, help='Directory with pinned source files listed in sources.json')
a=p.parse_args()
V=json.loads((HERE/'source-values.json').read_text())
S=json.loads((HERE/'sources.json').read_text())
c25,c26,t,ar,peace,en=(V[k] for k in ('china25','china26','titan2019','arasens2022','peace1_2022','enzamet2019'))

def nd(x):
    x=unicodedata.normalize('NFKC',str(x)).casefold()
    return re.sub(r'[\s\u00ad\u200b\u200c\u200d\u200e\u200f\u0002]','', x).translate(
        str.maketrans({'·':'.','−':'-','–':'-','—':'-','～':'~','［':'[','］':']'}))

def tp(xs):
    return [round(100*x[0]/x[1],6) for x in xs]

def near(x,y,tol):
    return abs(x-y)<=tol

def fisher(a,b,c,d):
    k=a+c; n1=a+b; n2=c+d; n=n1+n2
    ws=comb(n1,a)*comb(n2,c)
    return sum(w for i in range(max(0,k-n2),min(n1,k)+1)
      if (w:=comb(n1,i)*comb(n2,k-i))<=ws)/comb(n,k)

# Published population partitions, test inputs and exact matching across numeric tuples.
assert c25['os24_percent_drug_control_and_p']==t['os24_percent_drug_control_and_p']
assert sum(t['randomized_drug_control'])==1052
assert sum(t['first_os_interim_deaths'])==200
assert sum(ar['randomized_drug_control'])==ar['abstract_primary_analysis_n']==1306
assert [x-y for x,y in zip(ar['randomized_drug_control'],ar['primary_fas_drug_control'])]==[0,1]
assert [x+y for x,y in zip(ar['deaths_drug_control'],ar['censored_drug_control'])]==ar['primary_fas_drug_control']
assert sum(ar['primary_fas_drug_control'])==1305 and sum(ar['safety_as_treated_drug_control'])==1302
assert sum(peace['published_arm_sizes'])==sum(peace['overall_abi_control'])==1172
assert sum(peace['docetaxel_abi_control'])+peace['soc_adt_alone']==1172
assert [x+y for x,y in zip(peace['docetaxel_high_volume_n'],peace['docetaxel_low_volume_n'])]==peace['docetaxel_abi_control']
assert c26['peace1_os_median_years_and_p']==[*peace['overall_os_medians_years'],peace['overall_os_hr_ci_95_1_p'][-1]]
assert c26['peace1_rpfs_median_years_and_hr']==[*peace['overall_rpfs_medians_years'],peace['overall_rpfs_hr_ci_99_9'][0]]
assert c26['peace1_high_volume_doc_os_medians_and_p']==[
    *peace['docetaxel_high_volume_os_medians_years'],peace['docetaxel_high_volume_os_hr_ci_95_1_p'][-1]]
assert c26['peace1_low_volume_doc_os_hazard_ratio_and_p']==[peace['docetaxel_low_volume_os_hr_ci_95_1_p'][i] for i in (0,3)]
assert c26['peace1_os_median_years_and_p']!=[*peace['docetaxel_os_medians_years'],peace['docetaxel_os_hr_ci_95_1_p'][-1]]
assert c26['peace1_rpfs_median_years_and_hr']!=[*peace['docetaxel_rpfs_medians_years'],peace['docetaxel_rpfs_hr_ci_99_9'][0]]
nE,nC=en['early_docetaxel_safety_n']
gE,gC=en['early_docetaxel_neuropathy_grade_2']
hE,hC=en['early_docetaxel_neuropathy_grade_3']
assert round((gE+hE)/nE*100,1)==c25['enzamet_grade_2plus_percent_drug']
vh,vl,vu=ar['visceral_exploratory_hr_ci']
severe=[(g+h,n) for g,h,n in zip(ar['grade3_any'],ar['grade4_any'],ar['safety_as_treated_drug_control'])]
assert [round(x,1) for x in tp(severe)]==c26['arasens_severity_percent_labeled_treatment_related']
assert all(near(x,y,.30) for x,y in zip(ar['digitized_figure1_percent']['48'],ar['km48_reported_percent']))
out={
 'titan_routed_to_arasens':{'numeric_fingerprint':[82.4,73.5,0.005], 'matching_fields':3,
  'randomized_and_interim_deaths':t['randomized_drug_control']+t['first_os_interim_deaths'],
  'absolute_24m_gap_pp':round(t['os24_percent_drug_control_and_p'][0]-t['os24_percent_drug_control_and_p'][1],6)},
 'arasens':{'randomized':sum(ar['randomized_drug_control']),'efficacy':sum(ar['primary_fas_drug_control']),
  'safety':sum(ar['safety_as_treated_drug_control']),'deaths':sum(ar['deaths_drug_control']),
  'placebo_gcp_difference':ar['gcp_exclusion_control'],'risk_at_24m':ar['risk_figure1_24m'],
  'figure1_vector_percent':ar['digitized_figure1_percent'],'grade3_or_4_any_ae_counts':severe,
  'grade3_or_4_any_ae_percent':tp(severe),'km48_reported_percent':ar['km48_reported_percent'],'os_hr_ci_registry':ar['registry_os_hr_ci'],
  'visceral_interval_as_pct_reduction':[round(100*(1-vu),6),round(100*(1-vl),6)],
  'visceral_approx_p_from_rounded_ci_not_reported_p':
     round(erfc(abs(log(vh))/(log(vu)-log(vl))*2*1.959963984540054/sqrt(2)),6)},
 'peace1':{'n_enrolled':peace['enrolled'],'n_analyzed':sum(peace['overall_abi_control']),
  'n_docetaxel':sum(peace['docetaxel_abi_control']),'n_adt_alone':peace['soc_adt_alone'],
  'fraction_docetaxel_pct':round(sum(peace['docetaxel_abi_control'])/sum(peace['overall_abi_control'])*100,6),
  'exact_mixed_soc_report_fields':[5.7,4.7,.030,4.5,2.2,.54],
  'correct_doc_soc_fields':[None,4.4,.017,4.5,2.0,.50],
  'matching_fields_mixed_soc':6,
  'matching_fields_doc_soc':sum(a==b for a,b in zip([5.7,4.7,.030,4.5,2.2,.54],[None,4.4,.017,4.5,2.0,.50])),
  'safety_grade_3plus_pct':tp(peace['docetaxel_safety_grade_3plus'])},
 'enzamet':{'grade_2_pct':tp([(gE,nE),(gC,nC)]),
   'grade_3_pct':tp([(hE,nE),(hC,nC)]),
   'grade_2_or_3_pct_if_highest_grade_categories_disjoint':tp([(gE+hE,nE),(gC+hC,nC)]),
   'grade_2_or_3_fisher_two_sided_same_condition':round(fisher(gE+hE,nE-gE-hE,gC+hC,nC-gC-hC),8),
   'grade_2_or_3_pct_bounds_allowing_grade_overlap':[
     tp([(max(gE,hE),nE),(max(gC,hC),nC)]),tp([(gE+hE,nE),(gC+hC,nC)])]}
}

class HTMLText(HTMLParser):
    def __init__(self):super().__init__(convert_charrefs=True);self.t=[]
    def handle_data(self,d):self.t.append(d)

def srcbytes(root,item):
    b=(root/item['file']).read_bytes()
    assert len(b)==item['size_bytes'] and hashlib.sha256(b).hexdigest()==item['sha256'],item['file']
    return b

def srcscan(root,item):
    b=srcbytes(root,item)
    if item['format']=='PDF':
        return {pg:nd(subprocess.check_output(['pdftotext','-f',str(pg),'-l',str(pg),'-layout',
                                    str(root/item['file']),'-']).decode()) for pg in
                {a['page'] for a in item['anchors']}}
    if item['format']=='XML':
        return {0:nd(' '.join(ET.fromstring(b).itertext()))}
    if item['format']=='HTML':
        h=HTMLText();h.feed(b.decode());return {0:nd(' '.join(h.t)+' '+b.decode())}
    return {0:nd(b.decode())}

def extract_curves(f):
    import fitz
    d=fitz.open(f); page=d[ar['figure1_pdf_page_one_based']-1]
    x0,x60,y100,y0=92.65730286,358.54510498,345.18258667,500.68920898
    candidate=[q for q in page.get_drawings() if len(q['items'])>100 and 344<q['rect'].y0<346]
    high,low=sorted(candidate,key=lambda q:q['rect'].y1)
    points={}
    for m in (23.75,24,24.25,48):
        x=x0+(x60-x0)*m/60
        values=[]
        for path in (high,low):
            a=[]
            for v in path['items']:
                if v[0]!='l': continue
                u,w=v[1:]; dx=w.x-u.x
                if abs(dx)>1e-8 and min(u.x,w.x)<=x<=max(u.x,w.x):
                    a.append(round((y0-u.y-(w.y-u.y)*(x-u.x)/dx)/(y0-y100)*100,6))
            assert len(a)==1,(f,m,a)
            values.append(a[0])
        points[str(m)]=values
    # Distinct printed rows, paired to each 3-month axis tick by nearest x centre.
    w=page.get_text('words')
    risk=[]
    for y in (538.68,546.72):
        b=[]
        for m in ar['figure1_risk_months']:
            x=x0+(x60-x0)*m/60
            words=[z for z in w if abs(z[1]-y)<.2 and z[4].isdigit() and abs((z[0]+z[2])/2-x)<.7]
            assert len(words)==1,(m,y,words)
            b.append(int(words[0][4]))
        risk.append(b)
    assert risk==[ar['figure1_risk_drug'],ar['figure1_risk_control']]
    assert all(near(x,y,.30) for x,y in zip(points['48'],ar['km48_reported_percent']))
    return {'curve_percent_when_read_from_vector':points,'risk_cells_reproduced':sum(map(len,risk))}

if a.raw_dir:
    source_checks={}
    for item in S['sources']:
        scanned=srcscan(a.raw_dir,item)
        hits=[]
        for v in item['anchors']:
            missing=[needle for needle in v['needles'] if nd(needle) not in scanned[v.get('page',0)]]
            assert not missing,(item['file'],v.get('page',0),missing)
            hits.extend(v['needles'])
        source_checks[item['id']]={'hash_ok':True,'anchor_count':len(hits)}
    reg={}
    for name in ('arasens','titan','peace','enza'):
        j=json.loads((a.raw_dir/f'{name}-ctg.json').read_bytes())
        q=j['protocolSection']
        reg[name]={'nct':q['identificationModule']['nctId'],'enrollment':q['designModule']['enrollmentInfo']['count']}
    assert reg=={'arasens':{'nct':ar['nct'],'enrollment':1306},'titan':{'nct':t['nct'],'enrollment':1052},
        'peace':{'nct':peace['nct'],'enrollment':1173},'enza':{'nct':en['nct'],'enrollment':1125}}
    o=json.loads((a.raw_dir/'arasens-ctg.json').read_bytes())['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][0]
    assert [int(c['categories'][0]['measurements'][i]['value']) for i in (0,1) for c in o['classes']]==[229,422,304,350]
    assert [float(o['analyses'][0][k]) for k in ('paramValue','ciLowerLimit','ciUpperLimit')]==ar['registry_os_hr_ci']
    a1=extract_curves(a.raw_dir/'arasens-final.pdf')
    a2=extract_curves(a.raw_dir/'arasens-ucl.pdf')
    assert a1==a2 and a1['curve_percent_when_read_from_vector']==ar['digitized_figure1_percent']
    out['raw_checks']={'sources':source_checks,'clinicaltrials':reg,'both_arasens_pdf_carriers_agree':a1}
print(json.dumps(out,ensure_ascii=False,indent=2))
