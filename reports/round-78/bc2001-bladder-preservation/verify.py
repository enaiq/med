#!/usr/bin/env python3
"""Reconstruct aggregate trial, citation, and denominator checks."""
import argparse, hashlib, html, json, math, re, subprocess, unicodedata
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from xml.etree import ElementTree as ET

base=Path(__file__).resolve().parent
p=argparse.ArgumentParser(); p.add_argument('--raw-dir',type=Path); args=p.parse_args()
S=json.loads((base/'source-values.json').read_text())
b,q,z,c,m,f=(S[k] for k in ('bc2001','qol','zhong','cbcc','meta','fractions'))
def pct(x,y): return 100*x/y
def rr(x,y,dp=1): return float((Decimal(100*x)/Decimal(y)).quantize(Decimal(1).scaleb(-dp),rounding=ROUND_HALF_UP))
def pearson(e1,e2,n1,n2):
  a,b,c,d=e1,n1-e1,e2,n2-e2
  chi=(n1+n2)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
  return {'chi_square':chi,'p':math.erfc(math.sqrt(chi/2))}
def midpoint(xs): return math.sqrt(math.prod(xs))
X={}
nvol=sum(b['volume_arms']); nchemo=sum(b['chemo_and_rt'])
X['bc2001']={
 'chemotherapy_randomized':nchemo,
 'volume_randomized':nvol,
 'volume_abstract_deficit':nvol-b['volume_abstract'],
 'two_factor_overlap_reconstructed':nchemo+nvol-b['all'],
 'disjoint_chem_only_both_volume_only':[nchemo-b['overlap'],b['overlap'],nvol-b['overlap']],
 'original_volume_NI_positive_by_ITT_and_PP':[i[0]>b['volume_margin'] for i in (b['first_volume_ci_itt'],b['first_volume_ci_pp'])],
 'mature_cystectomy_total':sum(b['mature_cystectomy_causes']),
 'mature_cystectomy_for_disease_pct':pct(b['mature_cystectomy_causes'][0],sum(b['mature_cystectomy_causes'])),
 'all_cause_CIs_include_one':[a<1<g for a,g in (b['first_os_ci'],b['mature_os_ci'])],
 'mature_invasive_then_cystectomy_pct':[pct(k,n) for k,n in zip(b['mature_invasive_subgroups_with_cystectomy'],b['mature_invasive_counts'])]
}
X['qol']={
 'shared_questionnaire_group':sum(q['qol_arms'])-q['any_qol'],
 'volume_over_original_parent_pct':pct(q['year1_responders'][1],b['volume_first_flow']),
 'volume_over_qol_subset_pct':pct(q['year1_responders'][1],q['qol_arms'][1]),
 'chemo_over_qol_subset_pct':pct(q['year1_responders'][0],q['qol_arms'][0]),
 'oncology_events_pct_difference_by_response':q['invasive_or_cystectomy_lost_and_completed_pct'][0]-q['invasive_or_cystectomy_lost_and_completed_pct'][1]}
X['zhong']={
 'local_recurrence':pearson(*z['local_rec'],*z['arms']),
 'distant_metastasis':pearson(*z['distant'],*z['arms']),
 'geometric_means_abstract_and_results_CI':[midpoint(z[v]) for v in ('ci_abstract','results_ci_in_reprint')],
 'upper_implied_by_point_and_lower_standard_log_Wald':z['multivar_rec_hr']**2/z['ci_abstract'][0],
 'discussion_CI_geometric_mean':midpoint(z['discussion_hr_ci_in_reprint'][1:])}
pc=c['mibc_pc']+c['nmibc_pc']
X['cbcc']={
 'table2_mibc_sum':sum(c['table_mibc']),
 'rc_table_proportion':pct(c['rc'],c['mibc']),
 'rc_min_if_all_unknown_extra_mibc_without_rc':pct(c['rc'],c['mibc']+c['unknown']),
 'denominators_matching_printed_59_7':[n for n in range(c['rc'],c['all']+1) if rr(c['rc'],n)==c['abstract_rc_pct']],
 'pc_total_table2_vs_text':[pc,c['discussion_total_pc']],
 'pc_case_shifts_nmibc_mibc':[c['discussion_pc'][0]-c['nmibc_pc'],c['discussion_pc'][1]-c['mibc_pc']],
 'pc_table2_and_text_pct_whole':[pct(pc,c['all']),pct(c['discussion_total_pc'],c['all'])]
}
g=S['ncdb']
pc=sum(g['pc_subgroups']); rc=sum(g['rc_subgroups']); definitive=sum(g['definitive_rt'])
listed=pc+definitive+g['observation']+g['chemo_with_or_without_palliative_rt']
wide=listed+g['palliative_rt']
X['ncdb']={'five_listed_categories':listed,'five_listed_pct':pct(listed,g['N']),
 'wide_non_rc_known':wide,'wide_non_rc_known_pct':pct(wide,g['N']),
 'definitive_non_rc':pc+definitive,'definitive_non_rc_pct':pct(pc+definitive,g['N']),
 'all_inclusive_partition':[rc,wide,g['missing']],
 'aggressive_check':rc+pc+definitive,'nonaggressive_check':wide-pc-definitive}
assert X['ncdb']['aggressive_check']==g['printed_aggressive']
assert X['ncdb']['nonaggressive_check']==g['printed_nonaggressive']
assert sum(X['ncdb']['all_inclusive_partition'])==g['N']
X['meta']={
 'treatment_denominators_sum':sum(m['treatment_n']),
 'treatment_denominators_excess':sum(m['treatment_n'])-m['N'],
 'nac_pct_printed_denominators':[rr(a,n) for a,n in zip(m['nac'],m['treatment_n'])],
 'if_exclusive_rc_residual_n':m['N']-m['treatment_n'][0],
 'if_exclusive_rc_residual_pct':rr(m['nac'][1],m['N']-m['treatment_n'][0])}
X['fractions']={
 'both_marginal_sums':[sum(f['by_trial']),sum(f['by_schedule'])],
 'outcome_known':sum(f['outcomes']),
 'descriptive_crude_risk_ratio_20_over_32':(f['counts'][0]/f['outcomes'][0])/(f['counts'][1]/f['outcomes'][1]),
 'adjusted_relative_hazard_reduction_pct':100*(1-f['aHR']),
 'unadjusted_ci_includes1':f['crude_ci'][0]<1<f['crude_ci'][1]}
assert X['bc2001']['two_factor_overlap_reconstructed']==b['overlap']
assert X['bc2001']['original_volume_NI_positive_by_ITT_and_PP']==[True,False]
assert X['qol']['shared_questionnaire_group']==q['overlap']
assert X['meta']['treatment_denominators_excess']==976
assert X['cbcc']['table2_mibc_sum']==c['mibc']
assert X['cbcc']['rc_min_if_all_unknown_extra_mibc_without_rc']>c['abstract_rc_pct']

def norm(s):
  s=unicodedata.normalize('NFKC',html.unescape(s))
  s=s.replace('−','-').replace('–','-').replace('⁃','-').replace('·','.')
  return re.sub(r'\s+','',s).casefold()

def plain(P):
  if P.suffix=='.pdf':
    return subprocess.check_output(['pdftotext',str(P),'-'],text=True)
  s=P.read_text()
  if P.suffix=='.xml':
    V=ET.fromstring(s)
    return ' '.join(' '.join(x.itertext()) for x in V.findall('.//AbstractText')) if 'pubmed' in P.name else ' '.join(V.itertext())
  s=re.sub(r'<(script|style)\b[^>]*>.*?</\1>',' ',s,flags=re.I|re.S)
  return re.sub('<[^>]+>',' ',s)

if args.raw_dir:
  reg=json.loads((base/'sources.json').read_text())['machine_sources']
  provenance={}
  for name,doc in reg.items():
    P=args.raw_dir/name
    sha=hashlib.sha256(P.read_bytes()).hexdigest()
    assert sha==doc['sha256'],(name,sha)
    L=norm(plain(P))
    miss=[a for a in doc['anchors'] if norm(a) not in L]
    assert not miss,(name,miss)
    provenance[name]={'sha256':sha,'checked_anchors':len(doc['anchors'])}
    if 'figure_page15_sha256_at_122dpi' in doc:
      figure=subprocess.check_output(['pdftoppm','-r','122','-f','15','-l','15','-singlefile','-png',str(P)])
      rh=hashlib.sha256(figure).hexdigest()
      assert rh==doc['figure_page15_sha256_at_122dpi'],(name,rh)
      provenance[name]['full_original_table_panel_png_sha256']=rh
  X['raw_checks']=provenance
print(json.dumps(X,ensure_ascii=False,indent=2,sort_keys=True))
