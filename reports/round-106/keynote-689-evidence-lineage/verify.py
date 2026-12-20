#!/usr/bin/env python3
"""Deterministic report of public aggregate contrasts. Optional PDF/HTML/registry validation."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
import unicodedata

HERE=Path(__file__).resolve().parent
V=json.loads((HERE/'source-values.json').read_text())
S=json.loads((HERE/'sources.json').read_text())
T,K,E,F=[V[k] for k in ('trial_689','trial_048','ema','fda_label')]

def pct(x,n):
    return 100*x/n

def rnd(x,d):
    return float(Decimal(str(x)).quantize(Decimal('1').scaleb(-d),rounding=ROUND_HALF_UP))

def allowed_num(n,p,d=0):
    return [i for i in range(n+1) if rnd(100*Decimal(i)/Decimal(n),d)==p]

def allowed_denom(n,p,d=0,limit=714):
    return [i for i in range(n,limit+1) if rnd(100*Decimal(n)/Decimal(i),d)==p]

def vect(sub,a,b):
    return [sub(i,j) for i,j in zip(a,b)]

def page(raw,name,n,ocr=False):
    file=raw/name
    p=str(n)
    if ocr:
        with TemporaryDirectory() as t:
            target=Path(t)/'page'
            subprocess.run(['pdftoppm','-png','-singlefile','-f',p,'-l',p,'-r','160',str(file),str(target)],check=True)
            return subprocess.check_output(['tesseract',str(target.with_suffix('.png')),'stdout','--psm','3'],text=True,stderr=subprocess.DEVNULL)
    return subprocess.check_output(['pdftotext','-layout','-f',p,'-l',p,str(file),'-'],text=True)

class VisibleHTML(HTMLParser):
    def __init__(self):
        super().__init__()
        self.off=0
        self.out=[]
    def handle_starttag(self,tag,attrs):
        self.off+=int(tag in ('script','style'))
    def handle_endtag(self,tag):
        self.off=max(0,self.off-int(tag in ('script','style')))
    def handle_data(self,t):
        if not self.off:
            self.out.append(t)

def clean(s):
    return re.sub(r'\s+',' ',unicodedata.normalize('NFKC',s)).strip()

def check(raw):
    for v in S['frozen_files']:
        f=raw/v['file']
        assert hashlib.sha256(f.read_bytes()).hexdigest()==v['sha256'],f
    for v in S['pdf_anchors']:
        actual=clean(page(raw,v['file'],v['page'],v.get('ocr',False)))
        missing=[k for k in v['tokens'] if clean(k).casefold() not in actual.casefold()]
        assert not missing,(v['file'],v['page'],missing)
    for v in S['html_anchors']:
        p=VisibleHTML()
        p.feed((raw/v['file']).read_text())
        actual=clean(' '.join(p.out))
        assert all(clean(t).casefold() in actual.casefold() for t in v['tokens']),(v['file'],[t for t in v['tokens'] if clean(t).casefold() not in actual.casefold()])
    for f,t in [('key689-reg.json',T),('wrong-reg.json',K)]:
        z=json.loads((raw/f).read_text())
        pr=z['protocolSection']
        assert pr['identificationModule']['nctId']==t['id']
        assert pr['identificationModule']['orgStudyIdInfo']['id']==t['protocol']
        assert pr['designModule']['enrollmentInfo']['count']==t['randomized_n']
        assert len(pr['armsInterventionsModule']['armGroups'])==t['arm_count']
        if t==T:
            oo=z['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
            primary={tuple(int(d['value']) for d in x['denoms'][0]['counts']):x for x in oo if x['type']=='PRIMARY'}
            for i,nn in enumerate([T['n'],E['cps1_table22'],E['cps10_table23']]):
                x=primary[tuple(nn)]
                assert [float(m['value']) for m in x['classes'][0]['categories'][0]['measurements']]==E['efs_med_itt_cps1_cps10'][i]
                assert float(x['analyses'][0]['paramValue'])==E['efs_hr_itt_cps1_cps10'][i]
                assert float(x['analyses'][0]['pValue'])==E['efs_one_p_itt_cps1_cps10'][i]

def main():
    arg=argparse.ArgumentParser()
    arg.add_argument('--raw-dir',type=Path)
    p=arg.parse_args()
    if p.raw_dir:
        check(p.raw_dir)
    assert sum(T['n'])==T['randomized_n']==714 and sum(K['n'])==K['randomized_n']==882
    add=lambda a,b:vect(int.__add__,a,b)
    sub=lambda a,b:vect(int.__sub__,a,b)
    high=E['cps10_table23']
    medium=E['cps_1_to_9_table33']
    low=E['cps_below_1_table33']
    missing=E['cps_missing_from_known_partition']
    printed=E['cps10_table22_print']
    assert add(high,medium)==E['cps1_table22']
    assert add(low,medium)==E['cps_below_10_known_table33']
    assert add(add(low,medium),add(high,missing))==T['n']
    assert sum(high)==printed[2]==465 and sum(printed[:2])==474
    assert allowed_num(234,13.7,1)==[32] and allowed_num(243,13.7,1)==[]
    pp2=[rnd(2*x,3) for x in E['efs_one_p_itt_cps1_cps10']]
    assert pp2==V['nejm']['efs_two_sided_p_itt_cps1_cps10']
    assert all(x<y for x,y in zip(E['efs_one_p_itt_cps1_cps10'],E['efs_one_boundary_itt_cps1_cps10']))
    assert E['os_one_p_itt_cps1_cps10'][-1]>E['os_cps10_alpha']
    n1,n0=E['adjuvant_total'];a=F['adverse_reactions_section_treatment'];b=F['adverse_reactions_section_control']
    pt=F['clinical_section_reported_pct_treatment'];pc=F['clinical_section_reported_pct_control']
    assert sum(a)==n1 and sum(b)==n0
    assert [a[0]+a[2],b[0]]==E['rt_with_cisplatin']
    assert [a[1]+a[3],b[1]]==E['rt_without_cisplatin']
    assert add(E['rt_with_cisplatin'],E['rt_without_cisplatin'])==E['adjuvant_with_rt']
    D1=[allowed_denom(x,q,int(q==.4)) for x,q in zip(a,pt)]
    D0=[allowed_denom(x,q) for x,q in zip(b,pc)]
    assert not set(D1[0]).intersection(D1[1]) and not set(D0[0]).intersection(D0[1])
    # A documented, arithmetic-only example of a *different* subgroup whose margins can fit the displayed percentages.
    witness=[[92,150,7,13,1],[135,126]]
    wg=[sum(y) for y in witness]
    assert all(0<=x<=y for u,v in zip(witness,[a,b]) for x,y in zip(u,v))
    assert [rnd(pct(x,wg[0]),int(q==.4)) for x,q in zip(witness[0],pt)]==pt
    assert [rnd(pct(x,wg[1]),0) for x in witness[1]]==pc
    assert [rnd(pct(g,b),0) for g,b in zip(wg,E['cps1_table22'])]==[76,78]
    out={
        'registry_identity':{'correct_689':T,'distinct_048':K,'difference_randomized_n':K['randomized_n']-T['randomized_n'],
                             'historical_wrong_label_releases':S['historical_pdf_versions'],
                             'later_updates':S['label_update_versions']},
        'ema_cps_table':{'as_printed_arm_sum':sum(printed[:2]),'published_total':printed[2],
                         'recovered_arms_from_positive_minus_middle':sub(E['cps1_table22'],medium),
                         'missing':missing,'rate_465_over_714':pct(465,714),'higher_arm_from_adjacent_efficacy':high,
                         'possible_mpr_numerators_at_13_7_percent':{'n_234':allowed_num(234,13.7,1),'n_243':allowed_num(243,13.7,1)}},
        'adjuvant':{'fda_count_sections':{'treatment':a,'control':b},
                   'recovered_percent':{'treatment':[pct(x,n1) for x in a],'control':[pct(x,n0) for x in b]},
                   'fda_efficacy_section_percent':{'treatment':pt,'control':pc},
                   'treatment_common_denom_ranges_first_two':[[min(x),max(x)] for x in D1[:2]],
                   'control_common_denom_ranges':[[min(x),max(x)] for x in D0],
                   'recorded_cisplatin_rt':E['rt_with_cisplatin'],'recorded_rt_without_cisplatin':E['rt_without_cisplatin'],
                   'rt_without_cisplatin_total':sum(E['rt_without_cisplatin']),
                   'adjuvant_not_received_rt':sum(E['adjuvant_total'])-sum(E['adjuvant_with_rt']),
                   'different_selected_denominator_arithmetic_witness_not_a_patient_assignment':witness},
        'normal_controls':{'efs_trial_arm_n':T['n'],'cps_positive_n':E['cps1_table22'],'cps_high_n':high,
            'two_sided_p_reproduced_from_p_one':pp2,
            'efs_36month_abs_percentage_point_differences':[round(a-b,2) for a,b in E['efs_36m_itt_cps1_cps10']],
            'os_high_population_p_value_and_boundary':[E['os_one_p_itt_cps1_cps10'][-1],E['os_cps10_alpha']],
            'os_lower_threshold_groups_formal_gate_open':False,
            'regulator_preexisting_efs_sensitivity':E['efs_cps1_original_rule_sensitivity']}
    }
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=='__main__':
    main()
