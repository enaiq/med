#!/usr/bin/env python3
"""Reproduce the annotated figures from public aggregate counts; optional raw verification."""
import argparse
import hashlib
import json
import math
import re
import subprocess
import unicodedata
import xml.etree.ElementTree as ET
from html.parser import HTMLParser
from pathlib import Path
from statistics import NormalDist
from zipfile import ZipFile

HERE=Path(__file__).resolve().parent
V=json.loads((HERE/'source-values.json').read_text())
Z=NormalDist().inv_cdf(.975)

def wmean(v,w):
    return sum(a*b for a,b in zip(v,w))/sum(w)

def summarize(y,v,center=None,ratio=False):
    w=[1/t for t in v]
    if center is None: center=wmean(y,w)
    q=sum(wi*(yi-center)**2 for wi,yi in zip(w,y))
    df=len(y)-1
    tau=max(0.,(q-df)/(sum(w)-sum(wi**2 for wi in w)/sum(w))) if df else 0.
    wr=[1/(x+tau) for x in v]
    u=wmean(y,wr)
    se=1/math.sqrt(sum(wr))
    est=(u,u-Z*se,u+Z*se)
    one=[(a,a-Z*math.sqrt(b),a+Z*math.sqrt(b)) for a,b in zip(y,v)]
    convert=lambda e:list(map(math.exp,e)) if ratio else list(e)
    return {'effect_95ci':convert(est),'study_95ci':[convert(e) for e in one],
            'weights_percent':[100*wi/sum(wr) for wi in wr],'Q':q,'df':df,
            'I2_percent':max(0.,100*(q-df)/q) if q>0 else 0.,'tau2':tau,
            'z':u/se,'p_2sided':math.erfc(abs(u/se)/math.sqrt(2))}

def corrected(a,n,b,m):
    h=.5 if min(a,n-a,b,m-b)==0 else 0.
    return a+h,n+2*h,b+h,m+2*h

def rd(rows):
    effects=[a/n-b/m for a,n,b,m in rows]
    y=[corrected(*x) for x in rows]
    variances=[a/n*(1-a/n)/n+b/m*(1-b/m)/m for a,n,b,m in y]
    mh=wmean(effects,[n*m/(n+m) for _,n,_,m in rows])
    return summarize(effects,variances,mh)

def rr(rows):
    out=[corrected(*x) for x in rows if x[0] or x[2]]
    effects=[math.log((a/n)/(b/m)) for a,n,b,m in out]
    variances=[1/a-1/n+1/b-1/m for a,n,b,m in out]
    return summarize(effects,variances,ratio=True)

def get_pair(table,i,j):
    a,b=table[str(i)],table[str(j)]
    return [a[3],a[2],b[3],b[2]]

def calculations():
    mat=V['de_matos_figure2']
    rows=list(mat['rows'].values())
    m=rd(rows)
    assert [round(x,2) for x in m['effect_95ci']]==mat['print']['rd_ci']
    assert [round(w,1) for w in m['weights_percent']]==mat['print']['weights_percent']
    assert round(m['Q'],2)==mat['print']['Q'] and round(m['tau2'],2)==mat['print']['tau2']
    assert round(m['z'],2)==mat['print']['Z'] and round(m['p_2sided'],4)==mat['print']['P']
    out={'de_matos_figure2':{
        'printed_input_reanalysis':m,
        'figure_arms_n':[sum(x[1] for x in rows),sum(x[3] for x in rows)],
        'figure_arms_events':[sum(x[0] for x in rows),sum(x[2] for x in rows)],
        'table1_reported_study_totals_sum':sum(mat['table1_stated_row_headcounts']),
        'table1_reported_arm_totals_sum':sum(mat['table1_arm_sums']),
        'pouw_events_figure_vs_source':[sum(rows[5][::2]),mat['source_pouw']['total_successes']],
        'li_source_CED_vs_figure_RD':[rd([mat['source_li']['outcome_ced']]),rd([rows[3]])],
        'li_source_HGD_only_CED_RD':rd([mat['source_li']['outcome_ced_HGD']]),
        'source_specific_sensitivity':[]
    }}
    for p in mat['source_pouw']['success_cases_conditioning_only_on_group_sizes']:
        new=[*rows]
        new[5]=p
        only=rd(new)
        new[3]=mat['source_li']['outcome_ced']
        li_all=rd(new)
        new[3]=mat['source_li']['outcome_ced_HGD']
        out['de_matos_figure2']['source_specific_sensitivity'].append({'assumed_pouw_table':p,'only_Pouw_replaced':only,
            'Li_and_Pouw_replaced':li_all,'Li_HGD_and_Pouw_replaced':rd(new)})
    d=V['plos_zhang_s1']; t=d['workbook_rows']
    z={}
    for field in ('forest_ablation_apc_vs_surveillance','forest_progression_apc_vs_surveillance'):
        labels=d[field]
        values=[get_pair(t,i,j) for _,i,j in labels]
        z[field]={'values':dict(zip([r[0] for r in labels],values)),'reconstruction':rr(values)}
    assert [round(x,2) for x in z['forest_ablation_apc_vs_surveillance']['reconstruction']['effect_95ci']]==[4.39,1.85,10.41]
    assert [round(x,2) for x in z['forest_progression_apc_vs_surveillance']['reconstruction']['effect_95ci']]==[.18,.05,.71]
    n=sum(d['table_2_australian_four_reports'].values())
    source=sum(d['source_original_distinct_n'].values())
    z['australia_table_2_total_slots_vs_distinct_source_bound']=[n,source,n-source]
    prog=list(z['forest_progression_apc_vs_surveillance']['values'].values())
    w=z['forest_progression_apc_vs_surveillance']['reconstruction']['weights_percent']
    z['progression_subgroup_weights_sie_plus_bright_percent']=w[0]+w[2]
    z['progression_only_sie_and_independent_manner']=rr(prog[:2])
    z['progression_only_matched_earlier_surgery_bright_and_independent_manner']=rr(prog[1:])
    ab=list(z['forest_ablation_apc_vs_surveillance']['values'].values())
    z['ablation_remove_pooled_longer_and_keep_early_surgery_only_latest']=rr([ab[1],ab[3],ab[4]])
    medical=[ab[1][i]+ab[4][i] for i in range(4)]
    z['ablation_distinct_trials_collapse_medical_strata']={'late_surgery':rr([ab[3],medical]),'early_surgery':rr([ab[2],medical])}
    z['pivotal_Phoa_composite_RR_workbook_vs_original']=[rr([get_pair(t,45,46)]),rr([d['source_phoa']['combined_progression_primary']])]
    z['Phoa_documented_allowed_different_estimands']={k:rr([x]) for k,x in d['source_phoa'].items() if 'eradication' in k}
    z['phoa_AD_only_rates_percent']=[100/68,600/68]
    z['positive_control_barret_RR']=rr([d['positive_control_barret_progression']])
    matches={}
    for name,((i,j),vals) in d['source_misattributed_pairs'].items():
        found=get_pair(t,i,j)
        assert vals==found
        matches[name]={'public_workbook_rows':[i,j],'source_exact':found,'recorded_study':t[str(i)][0]}
    z['three_source_fingerprints']=matches
    out['plos_zhang_s1']=z
    c=V['china_scope']
    out['china_scope_checks']={
        'Phoa_2014_randomized_rfa_surveillance_total':sum(c['2020_phoa_original_randomized_each']),
        'Phoa_2014_consensus_total_as_fraction_of_real':c['2020_phoa_total_stated']/sum(c['2020_phoa_original_randomized_each']),
        'Curvers_expert_confirmed_of_community_LGD':c['curvers_specialist_confirmed_lgd']/c['curvers_community_lgd'],
        'Singh_EAC_and_composite_annual_percent':[c['singh_annual_adenocarcinoma_percent'],c['singh_annual_combined_percent']],
        'Kahn_composite_percent_rfa_surveillance':[100*c['kahn_group'][0]/c['kahn_group'][1],100*c['kahn_group'][2]/c['kahn_group'][3]],
        'Pouw_revisit_crossover_n':c['pouw2020_surveillance_crossover']}
    return out

class Text(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True); self.out=[]
    def handle_data(self,s): self.out.append(s)

def clean(s):
    s=unicodedata.normalize('NFKC',s).replace('–','-').replace('−','-').replace('—','-').replace('·','.')
    return re.sub(r'\s+',' ',s).strip().casefold()

def raw_text(p):
    if p.suffix=='.pdf':
        return subprocess.check_output(['pdftotext','-layout',str(p),'-']).decode()
    if p.suffix in ('.html','.xml'):
        h=Text();h.feed(p.read_text(errors='replace'));return ' '.join(h.out)
    return p.read_text()

def xlsx_rows(path):
    ns={'x':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    with ZipFile(path) as f:
        names=f.namelist()
        p=f.read('xl/worksheets/sheet1.xml')
        if 'xl/sharedStrings.xml' in names:
            n=ET.fromstring(f.read('xl/sharedStrings.xml'))
            ss=[''.join(n1.itertext()) for n1 in n.findall('x:si',ns)]
        else: ss=[]
        ret={}
        for row in ET.fromstring(p).findall('.//x:row',ns):
            vals={}
            for cell in row.findall('x:c',ns):
                col=re.sub('[0-9]','',cell.attrib['r'])
                if col not in 'BCDE':continue
                s=cell.findtext('x:v',None,ns)
                t=cell.get('t')
                if t=='s': vals[col]=ss[int(s)]
                elif t=='inlineStr': vals[col]=''.join(cell.findall('x:is',ns)[0].itertext())
                elif s is not None: vals[col]=int(float(s))
            if all(k in vals for k in 'BCDE'):ret[row.attrib['r']]=[vals[k] for k in 'BCDE']
        return ret

def check_raw(folder):
    s=json.loads((HERE/'sources.json').read_text()); result={}
    for r in s['local']:
        p=folder/r['file']
        sha=hashlib.sha256(p.read_bytes()).hexdigest()
        if r.get('stable_binary'): assert sha==r['sha256'],(r['file'],sha)
        if r.get('anchors'):
            q=clean(raw_text(p))
            m=[k for k in r['anchors'] if clean(k) not in q]
            assert not m,(r['file'],m)
        result[r['file']]={'sha256':sha,'anchors':len(r.get('anchors',[]))}
    x=xlsx_rows(folder/'zhang24.xlsx')
    expected=V['plos_zhang_s1']['workbook_rows']
    assert all(x[k]==v for k,v in expected.items()),[(i,x.get(i),v) for i,v in expected.items() if x.get(i)!=v]
    result['zhang24.xlsx']['workbook_rows_compared']=len(expected)
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--raw-dir',type=Path)
    a=p.parse_args()
    d=calculations()
    if a.raw_dir: d['raw_checks']=check_raw(a.raw_dir)
    print(json.dumps(d,ensure_ascii=False,indent=2))

