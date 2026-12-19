#!/usr/bin/env python3
"""Recalculate public aggregates. Optional --raw-dir: anchor to cached journal originals.
No individual data, no model fitting, no patient-level reconstruction."""
import argparse, hashlib, json, math, pathlib, re, statistics, subprocess, xml.etree.ElementTree as ET
from fractions import Fraction
from html.parser import HTMLParser

D=pathlib.Path(__file__).resolve().parent
S=json.loads((D/'source-values.json').read_text())
def pct(n,d):return round(100*n/d,9)
def f9(x):return round(x,12)
def normal_tail(z):return 0.5*math.erfc(z/math.sqrt(2))
def stats(x):
    z=statistics.NormalDist().inv_cdf((1+x['ci_level'])/2)
    se=(math.log(x['hi'])-math.log(x['lo']))/(2*z)
    point=math.log(x['hr']); margin=math.log(x['ni_margin'])
    ha=math.log(x['hr']-0.005); hb=math.log(x['hr']+0.005)
    sea=(math.log(x['hi']-0.005)-math.log(x['lo']+0.005))/(2*z)
    seb=(math.log(x['hi']+0.005)-math.log(x['lo']-0.005))/(2*z)
    # Conservative rectangular envelope, not restricting endpoints to exact log symmetry.
    return {'ci_width_for_se':f9(se),'p_two_sided_hr_eq_1':f9(2*normal_tail(-point/se)),
            'p_one_sided_at_ni_margin':f9(normal_tail((margin-point)/se)),
            'p_ni_rounding_envelope':[f9(normal_tail((margin-ha)/sea)),f9(normal_tail((margin-hb)/seb))],
            'p_superiority_rounding_envelope':[f9(2*normal_tail(-ha/sea)),f9(2*normal_tail(-hb/seb))],
            'estimated_one_sided_90_upper':f9(math.exp(point+statistics.NormalDist().inv_cdf(.90)*se)),
            'printed_ci_upper_below_margin':x['hi']<x['ni_margin']}
def metrics(a,b):
    n1,m1,u1,x1=a
    n2,m2,u2,x2=b
    assert n1==m1+u1+x1 and n2==m2+u2+x2
    tp,tn,fp,fn=m2,u1+x1,u2+x2,m1
    return {'n':n1+n2,'two_by_two_tp_tn_fp_fn':[tp,tn,fp,fn],
       'sensitivity_specificity_npv_pct':[pct(tp,tp+fn),pct(tn,tn+fp),pct(tn,tn+fn)],
       'ppv_pct':pct(tp,tp+fp),'accuracy_pct':pct(tp+tn,n1+n2)}
def rround(value10,n):
    # Printed percentage at one decimal: lower bound inclusive, upper exclusive.
    v=Fraction(100,n)
    return Fraction(2*value10-1,20)<=v<Fraction(2*value10+1,20)
def numeric():
    a,b,l,q,x,y,c=(S[k] for k in ('sound','insema','lu_review','li_review','soapet1','soapet2','senomac'))
    s=[a['analysis_omit'],a['analysis_sl_nb']]
    rt=[a['randomized_omit'],a['randomized_sl_nb']]
    J= l['sound_assigned']; jj=b['idfs']; d=a['ddfs']
    fingerprint=['label','years','omit_pct','slnb_pct','hr','lo','hi','ci_level']
    pol=[j for j in ('hr','lo','hi','ci_level') if l['insema_in_same_paragraph'][j]==J[j]]
    assert all(J[k]==jj[k] for k in fingerprint) and len(pol)==4
    assert [rt[0]-a['postrandomization_exclusions_omit'],rt[1]-a['postrandomization_exclusions_sl_nb']]==s
    alls=sum(s); rtall=sum(rt); ni=stats(d)
    n1=b['trial_itt_omit']+b['trial_itt_slnb']; n2=b['trial_pp_omit']+b['trial_pp_slnb']
    n0=b['trial_randomized_omit']+b['trial_randomized_slnb']; np=b['power_pp_omit']+b['power_pp_slnb']
    assert b['trial_randomized_omit']-b['trial_itt_omit']==71
    assert b['trial_randomized_slnb']-b['trial_itt_slnb']==277
    assert sum(b['itt_exclusion'])==n0-n1 and sum(b['pp_exclusion'])==n1-n2
    assert sum(b['first_events_omit'].values())==b['trial_pp_event_omit'] and sum(b['first_events_slnb'].values())==b['trial_pp_event_slnb']
    u=x['ultrasound_table']; sa=metrics(u[0],[sum(i) for i in zip(*u[1:])]); sb=metrics(*x['pet_table']); sc=metrics(*x['joint_table']); rr={'ultrasound':sa,'pet':sb,'combined':sc}
    for k,v in rr.items():
        assert v['n']==x['all_pathology'] and [round(i,1) for i in v['sensitivity_specificity_npv_pct']]==x['table_metrics_printed_pct'][k]
    n=y['pp_after_exclusion']; tl=y['headline_month']
    assert sum(y['exclusion_counts_fig'])==y['first_screened_fig']-n and sum(y['subtype_counts'])==n
    max_r=n
    pr_lrr=[i for i in range(1,max_r+1) if rround(3,i)]
    pr_axi=[i for i in range(1,max_r+1) if rround(7,i)]
    both_time=sum(m<=tl for m in y['axillary_times_m'])
    assert both_time==1 and y['distant_time_m']>tl and (1-((n-2)/n))*100>.35
    sen={k: stats(c[k]) for k in ('rfs_2024','os_2026','bcss_2026')}
    return {
      'sound':{'planned_randomized_analysis':[a['planned'],rtall,alls],'arm_order':['omit','slnb'],'analysis_arms':s,
        'review_n_minus_actual_randomized':l['sound_randomized_label']-rtall,'review_n_minus_analysis':l['sound_randomized_label']-alls,
        'trial_rt_imaging_closure':a['ultrasound_clear']+a['single_doubtful_negative_aspirate'],
        'matches_insema_endpoint_time_and_numeric_fields':fingerprint,
        'same_review_paragraph_reuses_hr_fields':pol,'review_minus_actual_5y_pp':[f9(J['omit_pct']-d['omit_pct']),f9(J['slnb_pct']-d['slnb_pct'])],
        'all_positive_ln_1_to_3_pct':pct(a['sl_nb_arm_all_nodes_positive_1_3'],s[1]),
        'all_positive_ln_4_or_more_pct':pct(a['sl_nb_arm_all_nodes_positive_4_9']+a['sl_nb_arm_all_nodes_positive_10_or_more'],s[1]),
        'positive_sln_1_pct':pct(a['sl_nb_positive_1'],s[1]),
        'positive_sln_any_pct':pct(a['slnb_with_any_positive'],s[1]),
        'first_only_omit_axillary_pct':pct(a['axillary_first_only_omit'],s[0]),
        'cif_5y_omit':a['axillary_cif5_omit_pct'],'wald_reference':ni,
        'hr_pos_her2_neg_all_pct':pct(a['hr_pos_her2_neg_omit']+a['hr_pos_her2_neg_sl_nb'],alls),
        'omit_age_lt50_pct':pct(a['age_under_50_omit'],s[0])},
      'insema':{'planned_pp_pair':[b['power_pp_omit'],b['power_pp_slnb']],'planned_pp':np,
        'planned_randomization_approx':b['power_randomization_approx'],'actual_randomized_itt_pp':[n0,n1,n2],
        'actual_randomized_arms':[b['trial_randomized_omit'],b['trial_randomized_slnb']],'actual_itt_arms':[b['trial_itt_omit'],b['trial_itt_slnb']],
        'actual_pp_arms':[b['trial_pp_omit'],b['trial_pp_slnb']],'article_values_exact_planning_pair':q['reported_randomized']==np and [q['reported_randomized_omit'],q['reported_randomized_slnb']]==[b['power_pp_omit'],b['power_pp_slnb']],
        'review_n_minus_actual_randomized':np-n0, 'actual_pp_minus_planned_pp':n2-np,
        'events_actual_minus_event_driven_target':b['trial_pp_event_omit']+b['trial_pp_event_slnb']-b['power_point_events'],'wald_reference':stats(b['idfs']),
        'first_iDFS_axillary_omit_slnb_pct':[pct(b['axillary_first_omit'],b['trial_pp_omit']),pct(b['axillary_first_slnb'],b['trial_pp_slnb'])],
        'first_iDFS_death_omit_slnb_pct':[pct(b['first_events_omit']['death'],b['trial_pp_omit']),pct(b['first_events_slnb']['death'],b['trial_pp_slnb'])]},
      'soapet1':{'ultrasound_three_class_body_sum':sum(x['ultrasound_body_counts']),'ultrasound_table_sum':sum(row[0] for row in u),
        'usmet_table_minus_body':u[2][0]-x['ultrasound_body_counts'][2],
        'flow_fig_minus_body':x['figure_screened']-x['body_screened'],'flow_post_consent_only':x['figure_screened']-x['withdraw_before_pet'],
        'flow_pathology':x['figure_screened']-x['withdraw_before_pet']-x['no_lymphpet']-sum(x['protocol_exclusions']),
        'pathology_procedure_closure':x['slnb_only']+x['slnb_then_dissection']+x['direct_dissection'],'both_negative_given_us_negative_pct':pct(x['joint_table'][0][0],u[0][0]),
        'both_negative_given_full_pathology_pct':pct(x['joint_table'][0][0],x['all_pathology']),
        'both_negative_any_micro_or_macro_count':x['joint_table'][0][1]+x['joint_table'][0][2],'metrics':rr},
      'soapet2':{'planned_recruited_screen_pp':[y['planned_phase2'],y['recruited_methods'],y['first_screened_fig'],n],
        'clinical_gt2_pct':pct(n-y['preop_size_le2_count'],n),'path_T2_or_T3_pct':pct(n-y['path_T1_count'],n),
        'at_most_LRR_events_by_month36_if_99_7pct_ordinary_KM':1,'axillary_events_by_month36_from_summary':both_time,
        'one_event_effective_risk_if_display_loss_0_3pp':[min(pr_lrr),max(pr_lrr)],
        'one_event_effective_risk_if_display_incidence_0_7pct':[min(pr_axi),max(pr_axi)],
        'those_denominator_sets_intersection_size':len(set(pr_lrr)&set(pr_axi)),
        'smallest_loss_two_events_304_subjects_pct':pct(2,n),'all_followup_crude_axillary_pct':pct(y['axillary_count_whole_followup'],n),
        'confirmed_distant_event_after_36m':y['distant_time_m']>tl,
        'radiotherapy_pct':pct(y['radiation_count'],n),'table3_categories':['SOAPET crude 2/304 over full follow-up is 0.7%; SOUND first event axillary only 5/697 is 0.7%; INSEMA first iDFS event 10/962 is 1.0%','SOUND 5y competing-risk CIF = 0.4%']},
      'senomac':{'pp_sum':c['pp_omit']+c['pp_dissection'],'actual_rt_rates':[pct(*c['nodal_rt_omit']),pct(*c['nodal_rt_dissection'])],
        'event_surplus_os_bcss':[c['os_events_mature']-c['planned_os_deaths'],c['breast_deaths_mature']-c['planned_bcss_deaths']],
        'hr_ci_reference':sen,
        'printed_p_near_superiority_for_both':all(sen[k]['p_superiority_rounding_envelope'][0]<=c[k]['p_adjacent']<=sen[k]['p_superiority_rounding_envelope'][1] for k in ('os_2026','bcss_2026'))}
    }

class Plain(HTMLParser):
    def __init__(self):super().__init__();self.x=[];self.skip=0
    def handle_starttag(self,t,a):
        if t in ('script','style'):self.skip+=1
    def handle_endtag(self,t):
        if t in ('script','style'):self.skip=max(self.skip-1,0)
    def handle_data(self,t):
        if not self.skip:self.x.append(t)

def compact(s):
    return re.sub(r'[\s\u200b\u00ad\ufeff]+','',s).lower().replace('–','-').replace('—','-').replace('−','-')
def decoded(path):
    if path.suffix=='.pdf':
        return [compact(subprocess.check_output(['pdftotext',o,str(path),'-']).decode(errors='replace')) for o in ('-layout','-raw')]
    d=path.read_text(encoding='utf-8-sig',errors='replace')
    p=Plain();p.feed(d);return [compact(' '.join(p.x)),compact(d)]
def rawcheck(folder):
    manifest=json.loads((D/'sources.json').read_text())
    result={}
    for ent in manifest['sources']:
        if 'file' not in ent:continue
        path=folder/ent['file']
        h=hashlib.sha256(path.read_bytes()).hexdigest()
        assert h==ent['sha256'],(path.name,h)
        anchors=ent.get('anchors',[])
        if anchors:
            docs=decoded(path)
            for a in anchors:assert any(compact(a) in body for body in docs),(path.name,a)
        result[path.name]={'sha256':h,'anchors':len(anchors)}
    for tag,detailed in {'sound':(1560,'ESTIMATED','6 months'),'insema':(5505,'ACTUAL','5 years'),'senomac':(2766,'ACTUAL','up to 15 years'),'soapet':(1528,'ESTIMATED','5 years')}.items():
        ps=json.loads((folder/('nct-'+tag+'.json')).read_text())['protocolSection'];e=ps['designModule']['enrollmentInfo']; oats=ps['outcomesModule']['primaryOutcomes']
        assert (e['count'],e['type'])==detailed[:2] and detailed[2] in [i['timeFrame'] for i in oats]
    r=ET.parse(folder/'pub.xml')
    for pm,pieces in {'37733364':['1463','1405','1.54'],'39665649':['5502','4858','1.271'],'41760969':['304','43.5','99.7']}.items():
        entry=next(a for a in r.findall('.//PubmedArticle') if a.findtext('MedlineCitation/PMID')==pm)
        needle=' '.join(''.join(x.itertext()) for x in entry.findall('.//Abstract/AbstractText'))
        assert all(k in needle for k in pieces),(pm,pieces)
    return result
def main():
    p=argparse.ArgumentParser();p.add_argument('--raw-dir',type=pathlib.Path);a=p.parse_args()
    r=numeric();
    if a.raw_dir:r['raw_checks']=rawcheck(a.raw_dir)
    print(json.dumps(r,indent=2,ensure_ascii=False,sort_keys=True))
if __name__=='__main__':main()
