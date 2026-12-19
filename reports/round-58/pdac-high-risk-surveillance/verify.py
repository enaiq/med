#!/usr/bin/env python3
"""Public aggregate bounds and optional native-source checks."""
import argparse,hashlib,json,math,re,subprocess,unicodedata
from collections import Counter
from datetime import date
from pathlib import Path
from xml.etree import ElementTree as E
from html.parser import HTMLParser

P=Path(__file__).resolve().parent
A=argparse.ArgumentParser(description=__doc__)
A.add_argument("--raw-dir",type=Path)
a=A.parse_args()
s=json.loads((P/"source-values.json").read_text())
C=s['caps5']; T=s['caps1_to_5']; B=s['blackford']; K=s['klatte'];Y=s['yuan'];J=s['japan']
assert C['baseline_only']+C['with_repeat_surveillance']==C['subjects']
assert C['baseline_only_recent']+C['baseline_only_older']==C['baseline_only']
det=C['screen_detected_pdac_including_baseline'];outside=C['pdac_diagnosed_outside_surveillance']
assert sum(C['stage_fig2_post_op_or_iii_clinical'])==det
assert sum(C['stage_by_table2_TNM_labels'])==det
assert sum(C['stage_grouping_undoing_explicit_IIA_to_IB_only'])==det
assert sum(T['stage1_to4_screen_detected'])+sum(T['stage1_to4_diagnosed_outside'])==T['all_pdac']
assert K['primary_events']+K['second_primary_events']==K['all_events']
assert K['asynchronous_second_primaries']+K['synchronous_second_primary']==K['second_primary_events']
b=math.prod((k-1)/k for k in C['risk_at_two_events'])
e=date.fromisoformat(C['article_published_online'])
max_yrs=(e-date(C['cohort_first_calendar_year'],1,1)).days/365.2425
assert C['fig2_at_risk_pdac_year0_to5'][-1]==0 and max_yrs<T['median_survival_during_vs_outside_years'][0]
PCT=lambda k,n:100*k/n
out={
 'caps5':{
 'reported_160_person_year_inverse_per_1000':1000/C['reported_person_years_per_case'],
 'people_per_detected_including_baseline':C['subjects']/det,
 'person_years_per_detected_including_baseline':C['reported_surveillance_person_years']/det,
 'person_years_per_all_pdac_even_including_outside':C['reported_surveillance_person_years']/(det+outside),
 'person_years_per_repeat_screen_case_conditional_on_named_time':C['reported_surveillance_person_years']/(det-C['pdac_detected_at_baseline']),
 'ascertainment_and_risk':C['fig2_at_risk_pdac_year0_to5'],
 'KM_levels_event_1_and_2':[PCT(6,7),100*b],
 'KM_median_from_published_second_step_years':C['fig2_event_times_years_min_reproducing_rounded'][1],
 'latest_possible_caps5_followup_given_publication_year_bounds':max_yrs,
 'stage_I_surgical_hybrid_label':PCT(sum(C['stage_fig2_post_op_or_iii_clinical'][:2]),det),
 'stage_I_restore_only_explictly_listed_imaging_reclassification':PCT(C['stage_grouping_undoing_explicit_IIA_to_IB_only'][0],det),
 'two_death_risk_labels_in_prose_and_table':[[C['death_stage_IB_report_text_risk'],C['death_stage_IB_source_table_risk']],
    [C['death_stage_III_report_text_risk'],C['death_stage_III_source_table_risk']]]},
 'pooled_caps':{'incidence_per_1000_py':1000*T['all_pdac']/T['surveillance_person_years'],
 'incidence_screen_detected_only_per_1000_py':1000*sum(T['stage1_to4_screen_detected'])/T['surveillance_person_years'],
 'stage_I_pct_screen_detected':PCT(T['stage1_to4_screen_detected'][0],sum(T['stage1_to4_screen_detected'])),
 'stage_I_pct_all_cases':PCT(T['stage1_to4_screen_detected'][0]+T['stage1_to4_diagnosed_outside'][0],T['all_pdac']),
 'stage_IV_outside':PCT(T['stage1_to4_diagnosed_outside'][-1],sum(T['stage1_to4_diagnosed_outside'])),
 'five_year_survival_among_screen_detected_cases':T['five_year_overall_survival_screen_detected'],
 'median_survival_strata_years':T['median_survival_during_vs_outside_years']},
 'blackford':{'stage_I_pct':[PCT(k,n) for k,n in zip(B['stage_I'],[B['high_risk'],B['seer']])],
 'stage_II_pct':[PCT(k,n) for k,n in zip(B['stage_II'],[B['high_risk'],B['seer']])],
 'headline_pct_as_integer_counts_among_26':[k for k in range(B['high_risk']+1) if round(PCT(k,B['high_risk']))==B['key_points_stage_I_pct'][0]],
 'survival_and_death_endpoints_not_complements':[sum(z) for z in zip(B['five_year_OS'],B['five_year_PDAC_death'])]},
 'klatte':{'primary_rate_1000_person_years':1000*K['primary_events']/K['person_years'],'people_with_pdac_pct':PCT(K['primary_events'],K['subjects']),
 'second_primaries_are_additional_events':K['second_primary_events'],'different_clock_among_second_primaries':[K['asynchronous_second_primaries'],K['synchronous_second_primary']],'resectable_at_imaging_pct_of_diagnoses':PCT(K['resectable_at_imaging'],K['all_events'])},
 'yuan':{'kilogram_exact_8_lbs':Y['loss_cutoff_lb']*.45359237,'two_analyses_HR_and_CI':[Y['hazard_ratio_weight_loss_only_age_adjusted'],Y['hazard_ratio_joint_recent_dm_large_loss_age_adjusted']],
 'joint_crude_incidence_ratio_from_exact_counts':(28/17021)/(318/2043907),'within_diabetes_and_no_diabetes_separate':[Y['within_recent_diabetes_weight_loss_8lb_adjusted'],Y['no_diabetes_weight_loss_8lb_age_adjusted']]},
 'japan':{'same_print_two_case_control_marginal_counts':[ [k for k in range(J['cases']+1) if round(PCT(k,J['cases']),1)==pa] for pa in (J['fdr_cases_percent'],J['fdr_controls_percent'])],
          'design':[J['cases'],J['matched_controls']]}}
def norm(t):
    return re.sub(r'\s+','',unicodedata.normalize('NFKC',t).replace('‑','-').replace('–','-').replace('−','-')).lower()
class Words(HTMLParser):
    def __init__(self):super().__init__();self.w=[]
    def handle_data(self,x):self.w.append(x)
def raw_text(p):
    if p.suffix=='.pdf':return subprocess.check_output(['pdftotext','-layout',str(p),'-'],text=True)
    if p.suffix=='.xml':return ' '.join(E.parse(p).getroot().itertext())
    if p.suffix=='.json':return json.dumps(json.loads(p.read_text()),ensure_ascii=False)
    w=p.read_text(encoding='utf-8-sig');h=Words();h.feed(w)
    return ' '.join(h.w)+w
def figure(path):
    from PIL import Image
    im=Image.open(path).convert('RGB')
    assert im.size==(1996,984),im.size
    def is_blue(x,y):
        r,g,b=im.getpixel((x,y))
        return 25<=r<140 and (g-r)>16 and (b-g)>12 and 70<g<195
    def segment_centers(values):
        runs=[]; ar=[]
        for x in values:
            if ar and x>ar[-1]+1:runs.append(ar);ar=[]
            ar.append(x)
        if ar:runs.append(ar)
        return [sum(block)/len(block) for block in runs]
    cols={str(y):segment_centers([x for x in range(1190,1875) if is_blue(x,y)]) for y in (145,300,410)}
    first=min(cols['145'],key=lambda q:abs(q-1266));second=min(cols['300'],key=lambda q:abs(q-1736))
    x0,x5=997.,1959.
    times=[(x-x0)*5/(x5-x0) for x in [first,second]]
    ys=[min(segment_centers([y for y in range(80,510) if is_blue(x,y)]),key=lambda v:abs(v-t)) for x,t in ((1188,104),(1520,193),(1760,459))]
    levels=[100*(725-y)/(725-104) for y in ys]
    assert abs(times[0]-1.4)<.015 and abs(times[1]-3.84)<.02
    assert abs(levels[1]-100*6/7)<.4 and abs(levels[2]-100*3/7)<.4
    return {'pixel_y_of_3_horizontal_segments':ys,'x_pixels_of_2_drops':[first,second],'axis_calibrated_years':times,'axis_calibrated_levels_percent':levels}
def figure4(path):
    from PIL import Image
    im=Image.open(path).convert('RGB')
    assert im.size==(1416,1596),im.size
    def blue(x,y):
        r,g,b=im.getpixel((x,y))
        return 18<r<150 and g-r>15 and b-g>12
    def red(x,y):
        r,g,b=im.getpixel((x,y))
        return 50<r<185 and r-g>30 and r-b>20
    def select(fn,lo,hi,y):
        v=[x for x in range(lo,hi) if fn(x,y)]
        assert v,(lo,hi,y)
        return sum(v)/len(v)
    xzero,xtwenty=383,1375.5
    xblue=select(blue,854,884,990)
    xreds=[select(red,402,426,961),select(red,487,515,1020)]
    year=lambda x:(x-xzero)*20/(xtwenty-xzero)
    y=[y for y in range(772,861) if blue(631,y)]
    assert y
    sy=100*(1298-sum(y)/len(y))/(1298-641)
    o={'blue_median_crossing_x':xblue,'blue_median_year':year(xblue),
       'blue_at_five_year_survival_pct_approx':sy,'red_50_pct_plateau_years':[year(x) for x in xreds],
       'red_plateau_midpoint_year':year(sum(xreds)/2)}
    assert abs(o['blue_median_year']-9.8)<.04 and abs(sy-73.3)<.45
    assert abs(o['red_plateau_midpoint_year']-1.5)<.045
    return o
if a.raw_dir:
    meta=json.loads((P/'sources.json').read_text())['machine_inputs']
    misses={};checks={}
    for v in meta:
        p=a.raw_dir/v['file'];q=hashlib.sha256(p.read_bytes()).hexdigest();tokens=v.get('anchors',[])
        if tokens:
            t=norm(raw_text(p))
            m=[z for z in tokens if norm(z) not in t]
            if m:misses[p.name]=m
        checks[p.name]={'sha256':q,'same_bytes_as_snapshot':q==v['sha256'],'anchors':len(tokens)}
        if p.suffix=='.jpg':
            assert q==v['sha256'],p.name
    assert not misses,misses
    out['figure2B_source_pixel_validation']=figure(a.raw_dir/'caps5-f2.jpg')
    out['figure4C_source_pixel_validation']=figure4(a.raw_dir/'caps5-f4.jpg')
    out['raw_checks']=checks
print(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
