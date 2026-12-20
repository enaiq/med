#!/usr/bin/env python3
"""Endometrial trial table/unit/provenance checks, from published aggregate inputs."""
import argparse, hashlib, json, re, subprocess, unicodedata
import xml.etree.ElementTree as ET
from math import comb,sqrt
from pathlib import Path
here=Path(__file__).resolve().parent
pa=argparse.ArgumentParser(); pa.add_argument('--raw-dir',type=Path)
raw=pa.parse_args().raw_dir
v=json.loads((here/'source-values.json').read_text())
doc,g,kn,ga,cap,at=(v[i] for i in ('chen_ai_2026','gy18','keynote028','garnet','cap04','attend_control'))

def rounded_interval(value,d):
    return value-.5*10**(-d),value+.5*10**(-d)
def fits(actual,printed,d=1):
    lo,hi=rounded_interval(printed,d)
    return lo<=actual<hi
def exact_binom_tail(p,n,k,right):
    return sum(comb(n,j)*p**j*(1-p)**(n-j) for j in (range(k,n+1) if right else range(k+1)))
def bisect_tail(n,k,right,target):
    a,b=0.,1.
    for _ in range(66):
        m=(a+b)*.5
        q=exact_binom_tail(m,n,k,right)
        if (q<target)==right:a=m
        else:b=m
    return (a+b)*.5
def cp(k,n):
    return (100*bisect_tail(n,k,True,.025) if k else 0.,
       100*bisect_tail(n,k,False,.025) if k<n else 100.)
def orr(k,n):
    return [round(x,6) for x in [100*k/n,*cp(k,n)]]
def solutions(trio,nmax):
    out=[]
    low,high=rounded_interval(trio[0],1)
    for n in range(1,nmax+1):
        for k in range(max(0,int(low*n/100)-1),min(n,int(high*n/100)+1)+1):
            if (fits(100*k/n,trio[0]) and all(fits(x,y) for x,y in zip(cp(k,n),trio[1:]))):
                out.append([k,n])
    return out
def logcenter_interval(lo,hi):
    return [round(sqrt(a*b),8) for a,b in zip(rounded_interval(lo,2),rounded_interval(hi,2))]

assert doc['gy18_pmmr_median_months_and_hr']==doc['gy18_pmmr_12month_cell']==[*g['nejm_pmmr_investigator_pfs'],g['nejm_pmmr_hr_ci'][0]]
assert g['nejm_pmmr_investigator_pfs'][0]>12 and doc['gy18_pmmr_12month_cell'][0]<50
assert doc['gy18_dmmr_12month_percent_and_hr']==[*g['nejm_dmmr_12month_percent'],g['nejm_dmmr_hazard_ci'][0]]
assert g['cn23_guideline_pmmr_pfs_and_hr']==[*g['sgo2023_pmmr_median'],g['sgo2023_pmmr_hr_ci'][0]]
assert g['cog_2025_yearbook_pmmr_pfs_and_hr_ci']==[*g['ema_pmmr_investigator_pfs'],g['nejm_pmmr_hr_ci'][0],*g['ema_pmmr_investigator_hr_ci'][1:]]
assert g['cog_2025_yearbook_dmmr_hr_ci']==g['ema_dmmr_hr_ci']
assert doc['cap04_phase']==1 and cap['trial_phase']==2 and doc['cap04_n']==sum(cap['pmmr_dmmr_missing'])==cap['all_treated']
assert doc['cap04_results_pmmr_pfs_overall_pfs_overall_os_months']==cap['pmmr_pfs_overall_pfs_overall_os_months']
assert sum(g['nejm_figure1_remain'])==816 and g['nejm_figure1_remain'][0]+sum(g['nejm_pmmr_available_for_efficacy'])==g['ctg_actual_enrollment']
assert sum(g['nejm_pmmr_randomized'])==g['nejm_figure1_remain'][1]
assert [a-b for a,b in zip(g['nejm_pmmr_randomized'],g['nejm_pmmr_available_for_efficacy'])]==[2,1]
assert [a-b[0] for a,b in zip(g['nejm_pmmr_available_for_efficacy'],g['nejm_pmmr_fig2b_risk'])]==[3,3]
assert [a-b for a,b in zip(at['randomized'],at['withdrawn_consent_before_analysis'])]==at['consented_itt']
s1=solutions(doc['tn_kn028_orr_and_ci_pct'],doc['tn_kn028_n_label'])
s2=solutions(doc['tn_garnet_dmmr_orr_and_ci_pct'],doc['tn_garnet_n_total_label'])
assert s1==[[kn['response'],kn['efficacy']]] and s2==[ga['expanded_dmmr_msi_h_response_n']]
assert not any(fits(100*k/kn['screened'],doc['tn_kn028_orr_and_ci_pct'][0]) for k in range(kn['screened']+1))
assert not any(fits(100*k/doc['tn_garnet_dmmr_n_label'],doc['tn_garnet_dmmr_orr_and_ci_pct'][0]) for k in range(doc['tn_garnet_dmmr_n_label']+1))
centers=logcenter_interval(.44,.74)
assert centers[0]>.545 and centers[0]<.57<centers[1]
out={'nrg_pmmr':{
    'median_months_and_hr_duplicated':g['nejm_pmmr_investigator_pfs']+[g['nejm_pmmr_hr_ci'][0]],
    'min_12m_pembro_pct_given_a_median_at_13_1_months_excluding_equality':50,
    'vector_original_12_percent':g['nejm_figure2_digitized_pmmr_12_pct'],
    'vector_dmmr_positive_control':g['nejm_figure2_digitized_dmmr_12_pct'],
    'ema_investigator_12_percent':g['ema_pmmr_investigator_12m'],
    'ema_blind_central_12_percent':g['ema_pmmr_blinded_central_review_12m'],
    'implied_12m_gap_ema_investigator_percentage_points':22.5,
    'duplicated_medians_as_rate_implied_gap_percentage_points':4.4,
    'nejm_randomized_available_fig2b': [sum(g['nejm_pmmr_randomized']),sum(g['nejm_pmmr_available_for_efficacy']),sum(x[0] for x in g['nejm_pmmr_fig2b_risk'])],
    'registry_total_equal_to_combined_nejm_efficacy_sets':813,
    'positive_control_2023_sgo_chinese_guideline':g['cn23_guideline_pmmr_pfs_and_hr']},
 'cog':{'published_hr_ci':g['cog_2025_yearbook_pmmr_pfs_and_hr_ci'][2:],
    'plain_log_wald_center_possible_with_display_rounding':centers,
    'nejm_hr_ci':g['nejm_pmmr_hr_ci'],'ema_nature_hr_ci':g['ema_pmmr_investigator_hr_ci']},
 'keynote028':{'pool_sizes':[kn[k] for k in ('screened','pd_l1_positive','enrolled_and_treated','efficacy')],
    'reported_rate_ci_exact_candidate_k_n':s1,'replicated_pct_ci':orr(kn['response'],kn['efficacy'])},
 'garnet':{'cited_total_endometrial_treated':sum(ga['endometrial_treated_cohorts_a1_a2']),
    'reported_rate_ci_exact_candidate_k_n':s2,
    'strict_pct_ci':orr(*ga['strict_dmmr_response_n']),
    'expanded_pct_ci':orr(*ga['expanded_dmmr_msi_h_response_n'])},
 'cap04':{'phase_comparison':[doc['cap04_phase'],cap['trial_phase']],
     'known_mmr_plus_untyped_closes':sum(cap['pmmr_dmmr_missing'])},
 'attend_control':{'randomized':sum(at['randomized']),'consented_itt':sum(at['consented_itt']),
     'overall_os_medians_and_hr':at['overall_os_medians_and_hr'],'nominal_p':at['nominal_interim_os_p'],
     'met_stopping_boundary':at['stopping_boundary_crossed']}}

def norm(s):
    return re.sub(r'[\s\u00ad\u200b\u200c\u200d\u0002]','',unicodedata.normalize('NFKC',s).casefold()).translate(
       str.maketrans({'·':'.','−':'-','–':'-','—':'-','‒':'-','～':'~'}))
def pdf_curve(path):
    import fitz
    d=fitz.open(path); p=d[7]; x12=180.96875
    def get(y0,y1,width,colours):
        candidates=[z for z in p.get_drawings() if len(z['items'])>=50 and abs(z['width']-width)<.002
          and abs(z['rect'].y0-y1)<30 and z['rect'].x0<176 and z['rect'].x1>177 and
          any(all(abs(a-b)<.003 for a,b in zip(c,z['color'])) for c in colours)]
        family={}
        for v in candidates:
            label='pembro' if v['color'][0]>.6 else 'placebo'
            for z in v['items']:
                if z[0]!='l':continue
                a,b=z[1:]; dx=b.x-a.x
                if min(a.x,b.x)<=x12<=max(a.x,b.x) and abs(dx)>1e-7:
                    family.setdefault(label,[]).append(round(100*(y0-a.y-(b.y-a.y)*(x12-a.x)/dx)/(y0-y1),6))
        assert all(len(family.get(k,[]))==1 for k in ('pembro','placebo')),family
        return [family[k][0] for k in ('pembro','placebo')]
    colors=[(.887,.6175,.2456),(.3624,.5305,.7661)]
    dmmr=get(190.6854,77.2224,1.25,colors)
    pmmr=get(403.6228,290.160,1.079,colors)
    assert pmmr==g['nejm_figure2_digitized_pmmr_12_pct'] and dmmr==g['nejm_figure2_digitized_dmmr_12_pct']
    w=p.get_text('words'); found=[]
    for top in (441.43,459.43):
       row=[]
       for m in g['nejm_pmmr_fig2b_risk_months']:
          x=120.50875+m*30.2292/6
          xs=[int(z[4]) for z in w if abs((z[0]+z[2])/2-x)<.9 and abs(z[1]-top)<6 and z[4].isdigit()]
          assert len(xs)==1,(top,m,xs)
          row.extend(xs)
       found.append(row)
    assert found==g['nejm_pmmr_fig2b_risk'],found
    return {'pmmr':pmmr,'dmmr':dmmr,'risk_cells':sum(map(len,found))}
if raw:
    checked={}
    for a in json.loads((here/'sources.json').read_text())['sources']:
        fp=raw/a['file']; b=fp.read_bytes()
        assert len(b)==a['bytes'] and hashlib.sha256(b).hexdigest()==a['sha256'],fp
        pages={}
        for s in a['anchors']:
            pg=s['page']
            if pg not in pages:
                if a['format']=='PDF':
                    pages[pg]=norm(subprocess.check_output(['pdftotext','-f',str(pg),'-l',str(pg),'-layout',str(fp),'-']).decode())
                elif a['format']=='XML':
                    pages[pg]=norm(' '.join(ET.fromstring(b).itertext()))
                else:pages[pg]=norm(b.decode())
            misses=[x for x in s['tokens'] if norm(x) not in pages[pg]]
            assert not misses,(fp.name,pg,misses)
        checked[a['id']]=sum(len(s['tokens']) for s in a['anchors'])
    r=json.loads((raw/'gy18-ctg.json').read_text())['protocolSection']
    assert (r['identificationModule']['nctId'],r['designModule']['enrollmentInfo']['count'])==(g['nct'],813)
    table=next(z for z in ET.parse(raw/'garnet.xml').iter('table-wrap') if z.attrib.get('id')=='tbl1')
    cols=[[' '.join(''.join(c.itertext()).split()) for c in z] for z in table.iter('tr')]
    assert any('N = 141' in ' '.join(r) and 'N = 143' in ' '.join(r) for r in cols)
    assert any('64, 45.4%' in r and '65, 45.5%' in r for r in cols)
    extracts=json.loads((raw/'indexed-fields.json').read_text())
    original_rows=[r for r in extracts['rows'] if r['loc']=='Table 2 [41]']
    assert len(original_rows)==2 and original_rows[0]['fields']==original_rows[1]['fields']
    assert original_rows[0]['fields'][0]==original_rows[0]['fields'][1]
    out['raw_verification']={'source_anchors':checked,'same_publisher_localized_render_fields':2,
       'nejm_primary_geometry':pdf_curve(raw/'gy18-nejm.pdf')}
print(json.dumps(out,ensure_ascii=False,indent=2))
