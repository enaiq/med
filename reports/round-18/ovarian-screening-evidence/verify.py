#!/usr/bin/env python3
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

BASE = Path(__file__).resolve().parent
D = json.loads((BASE/'source-values.json').read_text())
ap = argparse.ArgumentParser()
ap.add_argument('--raw-dir', type=Path)
a = ap.parse_args()

def maybe_confirm_raw(locations):
    data=json.loads((BASE/'sources.json').read_text())
    for entry in data:
        if 'file' in entry:
            p=locations/entry['file']
            assert hashlib.sha256(p.read_bytes()).hexdigest()==entry['sha256'], p
    def pdftxt(n,arg=(),mode='-layout'):
        return subprocess.check_output(['pdftotext',mode,*arg,str(locations/n),'-']).decode()
    guide = re.sub(r'\s+', '', pdftxt('consensus.pdf',('-f','2','-l','4'),'-raw'))
    assert all(x in guide for x in ('3563例','胚系突变占84%','最终筛查出19例','敏感度为94.7%','阳性预测值为10.8%','767例','筛查出8例','减少了10.2%','0.12%vs.','4077例女性','11.22'))
    f=ET.parse(locations/'focss.xml')
    def body(tx):return ' '.join(''.join(p.itertext()) for p in tx.findall('.//p'))
    fo=body(f)
    for s in ('4,531 women were recruited','2,362 (66.3%) of 3,563 eligible','remaining 4,348','924 (21.3%)','31 (83.8%) of the 37','13 diagnoses were screen-detected and six were occult','five (38.5%)','five (83.3%)','94.7%','10.8%','149 (3.4%)'):
        assert s in fo,s
    ad=body(ET.parse(locations/'aldo.xml'))
    for s in ('875\u2009women returned a signed consent form','767\u2009women with at least one test','Six were screen-detected','2 were occult cancers','87.5%'):
        assert s in ad,s
    xt=ET.parse(locations/'ukctocs.xml')
    def numerical_cells(tbl, row_type):
        out=[]
        for tr in xt.findall(f'.//table-wrap[@id="{tbl}"]//tr'):
            arr=[''.join(e.itertext()).strip() for e in list(tr)]
            if row_type in arr:
                out.append([int(re.match(r'\d+',x).group()) for x in arr[arr.index(row_type)+1:]])
        return out
    uk=D['ukctocs']
    for label, lower in [('Cases','cases'),('Deaths','deaths')]:
        assert numerical_cells('tbl2',label)==uk['table2_'+lower+'_all']+uk['table2_'+lower+'_invasive']
    ucl=re.sub(r'\s+', ' ', pdftxt('uk_ucl.pdf',('-f','7','-l','7')))
    for s in ('609 (59·9%)','291 (55·7%)','290 (56·1%)','617 (68·1%)','294 (65·0%)','288 (64·7%)'):
        assert s in ucl,s
    supp=re.sub(r'\s+', ' ', pdftxt('uk_appendix.pdf'))
    assert supp.count('452 445 905 1802') >= 2
    r = re.sub(r'\s+', ' ', pdftxt('ramus_ucl.pdf'))
    for s in ('3,236','3,431','2,000','from eight ovarian cancer case-control studies'):
        assert s in r,s
    for pm,fl,ss in [('21642681','plco_pub.xml',('39,105','39,111','212 women','176','118 deaths','100 deaths','6 years','4 years')),('34176681','authority_records.xml',('4077 participants','2823','1254','99.5%','51.5%'))]:
        article=next(x for x in ET.parse(locations/fl).findall('.//PubmedArticle') if x.findtext('MedlineCitation/PMID')==pm)
        ab=' '.join(''.join(p.itertext()) for p in article.findall('.//AbstractText'))
        assert all(s in ab for s in ss),[(s,s in ab) for s in ss]

if a.raw_dir: maybe_confirm_raw(a.raw_dir)

def pct(n,d):return round(n/d*100,8)
g=D['consensus']; f=D['focss']; al=D['aldo']; u=D['ukctocs']; pl=D['plco']; cc=D['ccga3']
assert f['recruited_phase2']-f['withdrew_before_screen']==f['analysed_phase2']
assert f['screen_detected']+f['occult_rrso']==f['within_one_year']
f_lo=.025**(1/f['screen_detected'])
formal_f=f['screen_detected']+round(f_lo*f['occult_rrso'])
assert round(pct(f['brca_carriers_among_followup_cancers'],f['all_invasive_followup']))==g['p205_sec5_focss']['brca_pct']
assert round(pct(formal_f,f['within_one_year']),1)==g['p205_sec5_focss']['sensitivity_pct']
assert round(pct(formal_f,formal_f+f['false_positive_surgery']),1)==g['p205_sec5_focss']['ppv_pct']
assert al['enrolled']-al['ineligible']-al['withdrew_before_test']-al['no_sample']==al['analysed']
assert al['screen_detected']+al['occult_rrso']==al['invasive']
al_lo=.025**(1/al['screen_detected'])
formal_al=al['screen_detected']+round(al_lo*al['occult_rrso'])
assert round(pct(formal_al, al['invasive']),1)==g['p205_sec5_aldo']['sensitivity_pct']
assert round(pct(al['screen_detected'],al['screen_positive_surgery']),1)==g['p205_sec5_aldo']['ppv_pct']
A=u['table2_deaths_all']; E=u['table2_deaths_invasive']; J=u['table2_cases_all']
assert all(sum(x[:4])==x[-1] and sum(x[:5])-x[-1]==x[4]>0 for x in A)
assert all(sum(x[:5])==x[-1] for x in E)
assert all(sum(x[:5])==x[-1] for x in J)
assert sum(x[-1] for x in J)==2055
assert sum(u['participants'])==u['analysed']
late=[v[2]+v[3] for v in J]
rr=(late[1]/u['incidence_personyears'][1])/(late[0]/u['incidence_personyears'][0])
se=math.sqrt(1/late[1]+1/late[0])
ci=[(math.exp(math.log(rr)+z*se)-1)*100 for z in (-1.95996398454,1.95996398454)]
assert round(100*(rr-1),1)==g['p205_sec4_4_ukctocs']['relative_late_case_proportion_pct']
assert [round(j,1) for j in ci]==[-21.3,2.4]
late_shares=[pct(k,v[-1]) for k,v in zip(late,J)]
early=[i+j for i,j in zip(pl['table4_cases_stage1'],pl['table4_cases_stage2'])]
early_all=[pct(k,n) for k,n in zip(early,pl['randomised'])]
assert [round(i,2) for i in early_all]==g['p205_sec4_3_plco']['early_case_proportion_pct']
assert [round(pct(k,n),2) for k,n in zip(pl['cases'],pl['randomised'])]==g['p205_sec4_3_plco']['incidence_pct']
assert [round(pct(k,n),2) for k,n in zip(pl['deaths'],pl['randomised'])]==g['p205_sec4_3_plco']['mortality_pct']
women=cc['women_cancer']+cc['women_non_cancer']
men=cc['men_cancer']+cc['men_non_cancer']
assert women+men==cc['total']==cc['all_cancer']+cc['all_non_cancer']
assert cc['women_cancer']+cc['men_cancer']==cc['all_cancer']
assert round(pct(cc['negative_non_cancer'],cc['all_non_cancer']),1)==g['p207_sec7_ccga3']['specificity_pct']
assert round(pct(cc['ovary_detected'],cc['ovary_total']),1)==g['p207_sec7_ccga3']['ovary_sensitivity_pct']
result={
 'focss': {
  'actual_phase2_analyzed_minus_cited_eligibles':f['analysed_phase2']-f['first_phase_eligible'],
  'whole_known_carriers_pct':pct(f['known_carriers_whole'],f['analysed_phase2']),
  'mutation_among_followup_cancers_pct':pct(f['brca_carriers_among_followup_cancers'],f['all_invasive_followup']),
  'combined_diagnoses_per_personyear_pct':pct(f['within_one_year'],f['personyears']),
  'screen_detection_fraction_among_diagnosed_pct':pct(f['screen_detected'],f['within_one_year']),
  'early_screen_detected_pct':pct(f['early_screen_detected'],f['screen_detected']),
  'early_occult_rrso_pct':pct(f['early_occult_rrso'],f['occult_rrso']),
  'early_all_diagnosed_pct':pct(f['early_occult_rrso']+f['early_screen_detected'],f['within_one_year']),
  'exact_lower_bound_when_all_13_detected_pct':round(100*f_lo,8),
  'model_detected_occult':formal_f-f['screen_detected'],
  'model_sensitivity_pct':pct(formal_f,f['within_one_year']),
  'model_ppv_reconstructed_pct':pct(formal_f,formal_f+f['false_positive_surgery']),
  'observed_surgery_ppv_pct':pct(f['screen_detected'],f['screen_positive_surgery'])},
 'aldo':{'exact_lower_bound_when_all_6_detected_pct':round(100*al_lo,8),'model_detected_occult':formal_al-al['screen_detected'],'model_sensitivity_pct':pct(formal_al,al['invasive']),'observed_surgery_ppv_pct':pct(al['screen_detected'],al['screen_positive_surgery'])},
 'ukctocs': {
  'all_stageIII_IV_counts':late,
  'all_stageIII_IV_pct_among_cases':late_shares,
  'MMS_minus_none_stageIII_IV_case_share_pp':round(late_shares[1]-late_shares[0],7),
  'MMS_late_stage_relative_rate_difference_pct':round((rr-1)*100,8),
  'MMS_late_stage_Poisson_Wald_ci_difference_pct':[round(x,8) for x in ci],
  'printed_all_deaths': [x[-1] for x in A],
  'all_deaths_stage_I_IV_summed':[sum(x[:4]) for x in A],
  'all_deaths_stage_including_unstaged_summed':[sum(x[:5]) for x in A],
  'all_deaths_omitted_from_total':[x[4] for x in A],
  'printed_invasive_deaths':[x[-1] for x in E],
  'invasive_deaths_minus_printed_all':[b[-1]-x[-1] for b,x in zip(E,A)],
  'primary_deaths_by_group':u['table3_primary_deaths'],
  'primary_minus_all_deaths_stage_sum':[b-sum(x[:5]) for b,x in zip(u['table3_primary_deaths'],A)],
  'invasive_case_subgroup_sum_table1':sum(u['table1_invasive_cases']),
  'invasive_case_subgroup_sum_table2':sum(x[-1] for x in u['table2_cases_invasive']),
  'invasive_case_reported':u['reported_invasive_all'],
  'primary_crude_death_pct':[pct(k,n) for k,n in zip(u['table3_primary_deaths'],u['participants'])]},
 'plco':{'early_cases':early,'early_over_randomised_pct':early_all,'early_over_cases_pct':[pct(k,n) for k,n in zip(early,pl['cases'])],'early_over_baseline_ovary_pct':[pct(k,n) for k,n in zip(early,pl['ovary_at_baseline'])]},
 'ccga3':{'women':women,'men':men,'women_pct':pct(women,cc['total']),'case_fraction_pct':pct(cc['all_cancer'],cc['total']),'specificity_pct':pct(cc['negative_non_cancer'],cc['all_non_cancer']),'ovary_sensitivity_pct':pct(cc['ovary_detected'],cc['ovary_total'])},
 'ramus':{'UKFOCSS_source_group_after_qc':D['ramus']['ukfocss_after_qc'],'separate_case_control_post_qc_total':D['ramus']['all_cases_after_qc']+D['ramus']['all_controls_after_qc']}
}
print(json.dumps(result, ensure_ascii=False, indent=2))
