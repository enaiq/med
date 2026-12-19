#!/usr/bin/env python3
"""Independent reconciliation of published endpoints and MRD denominator/label pairs."""
import argparse,hashlib,html,json,re,subprocess,unicodedata,xml.etree.ElementTree as E
from decimal import Decimal as D,ROUND_HALF_UP
from pathlib import Path
a=argparse.ArgumentParser()
a.add_argument('--raw-dir',type=Path)
arg=a.parse_args()
base=Path(__file__).resolve().parent
X=json.loads((base/'source-values.json').read_text())
def exact_print(k,n,places):
 return float((D(100)*D(k)/D(n)).quantize(D(1).scaleb(-places),rounding=ROUND_HALF_UP))
def risk(n,k): return [m for m in range(n+1) if exact_print(m,n,k[1])==k[0]]
out={'relapse_endpoint_comparisons':{},'mrd_checks':{},'octans_outcomes_months':X['octans_distinct_outcomes'],
 'guideline_2026_named_options_and_cited_randomization':X['china_first_relapsed_2026']}
for name,v in X['china_2024_concordance'].items():
 med=v['published_china_pfs_label']; g=v['original_pfs']; n=v['randomized']; mr=v['mrd_counts']
 out['relapse_endpoint_comparisons'][name]={
  'matched_phase3_identifier':v['nct'],
  'china_cell_matches_original_ttnt_by_arm':[a==b for a,b in zip(med,v['original_ttnt'])],
  'china_cell_matches_original_pfs_by_arm':[a==b for a,b in zip(med,g)],
  'china_labeled_values_minus_original_prior_pfs_months':[round(a-b,3) for a,b in zip(med,g)],
  'descriptive_experimental_minus_control_difference_months':{'pfs':round(g[0]-g[1],3),'ttnt':round(med[0]-med[1],3)},
  'pfs_and_ttnt_median_followup_months':[v['pfs_followup_months'],v['ttnt_followup_months']],
  'original_os_same_numbers_as_separate_china_cell':v['original_os'],
  'mrd_back_calculated_itt_pct':[exact_print(k,t,1) for k,t in zip(mr,n)]
 }
 assert med==v['original_ttnt'] and med!=g
 assert out['relapse_endpoint_comparisons'][name]['mrd_back_calculated_itt_pct']==v['mrd_printed_pct']

for name,v in X['mrd_assay_comparison'].items():
 p=v.get('mrd_pct_china',v.get('mrd_pct_original')); dp=v['print_decimals']
 ns=v['randomized']; candidates=[risk(n,(rate,dp)) for n,rate in zip(ns,p)]
 trial_prefix='fda' if 'fda_method' in v else 'trial'
 t={'randomized_n_by_arm':ns,'published_mrd_pct':p,'integer_candidates_if_full_itt_denominator':candidates,
    'published_original_exponent':v[trial_prefix+'_exponent'],'published_original_method':v[trial_prefix+'_method']}
 if 'china_exponent' in v: t.update({'china_table_exponent':v['china_exponent'],'china_table_method':v['china_method'],
  'ratio_original_to_china_concentration_threshold':10**(v[trial_prefix+'_exponent']-v['china_exponent'])})
 if 'positive_mrd_neg' in v:
  cs=v['positive_mrd_neg']
  assert all(k in ci for k,ci in zip(cs,candidates))
  t['documented_or_integer_reconstructed_mrd_negative_counts']=cs
  t['recalculated_mrd_pct']=[exact_print(k,n,dp) for k,n in zip(cs,ns)]
 if name=='CLARION':
  n0=v['mrd_optional_consent']; n1=v['mrd_at_least_one_after_treatment']; below=v['published_below_strict_threshold']; above=v['published_above_or_equal_strict_threshold']
  between=risk(n0,(v['positive_between_strict_and_fda_threshold_pct_of_consented'],1)); assert len(between)==1
  assert below+above==n1
  pairs=[]
  for left in range(1,n0):
   for k in risk(left,(p[0],1)):
    if 51-k in risk(n0-left,(p[1],1)):pairs.append([k,left,51-k,n0-left])
  t={'randomized_n_by_arm':ns,'published_arm_percent_mrd':p,'china_table_nominal_negative_below':10**v['china_exponent'],'original_trial_strict_negative_below':v['trial_exact_negative_below'],'fda_transferred_threshold':v['fda_transfer_negative_below'],'consented_assay_cohort':n0,'measured':n1,'not_measured':n0-n1,'published_aggregate_strict_negatives':below,'interval_count_between_strict_and_transferred_cutoffs':between[0],'original_aggregate_inferred_negatives_at_fda_cutoff':below+between[0],'conditional_per_arm_integer_solution_count_if_total_is_327_and_negatives_51':len(pairs),'published_strict_percent_consent_denominator':exact_print(below,n0,2),'reconstructed_standard_percent_consent_denominator':exact_print(below+between[0],n0,2),'published_strict_percent_measured_denominator':exact_print(below,n1,2),'reconstructed_standard_percent_measured_denominator':exact_print(below+between[0],n1,2)}
  assert len(pairs)>1 and between[0]==14 and below+between[0]==65
 if 'safety_exposed' in v:
  t['non_matching_safety_denominator_pct']=[exact_print(k,n,dp) for k,n in zip(cs,v['safety_exposed'])]
 out['mrd_checks'][name]=t
assert out['mrd_checks']['CASSIOPEIA_part2']['integer_candidates_if_full_itt_denominator']==[[259],[209]]
assert out['octans_outcomes_months']['TTNT_or_death']!=out['octans_outcomes_months']['duration_of_response']

def normalized(text):
 text=html.unescape(text)
 return re.sub(r'\s+','',unicodedata.normalize('NFKC',text)).casefold().replace('–','-').replace('－','-').replace('−','-').replace('⁻','-')
def stext(node): return ''.join(node.itertext())
if arg.raw_dir:
 checks={}
 for entry in json.loads((base/'sources.json').read_text())['local_sources']:
  path=arg.raw_dir/entry['filename']
  b=path.read_bytes()
  assert hashlib.sha256(b).hexdigest()==entry['sha256'],path.name
  for pages,needed in entry.get('anchors',[]):
   if pages:
    s=subprocess.check_output(['pdftotext','-raw','-f',str(pages[0]),'-l',str(pages[1]),str(path),'-'],stderr=subprocess.DEVNULL).decode('utf-8')
   elif path.suffix=='.xml':
    s=stext(E.fromstring(b))
   else:
    s=b.decode('utf-8')
   text=normalized(s); miss=[n for n in needed if normalized(n) not in text]
   assert not miss,(path.name,pages,miss)
  checks[entry['filename']]={'sha256':entry['sha256'],'field_anchors':sum(len(c[1]) for c in entry.get('anchors',[]))}
 tree=E.parse(arg.raw_dir/'mrdbone.xml')
 tab=tree.find(".//table-wrap[@id='t03']")
 rows=[[stext(c) for c in r] for r in tab.findall('.//tr')]
 assert len(rows)==12 and '（PFS）' in rows[0][2]
 for name,key in [('POLLUX','POLLUX'),('CASTOR','CASTOR')]:
  row=next(r for r in rows if r[0].startswith(name))
  v=X['china_2024_concordance'][key]
  pr=lambda col:list(map(float,re.findall(r'\d+\.\d+',col)))
  assert pr(row[2])==v['original_ttnt'] and pr(row[3])==v['original_os'] and pr(row[5])==v['mrd_printed_pct']
 for name,row in [('CASSIOPEIA_part2',next(r for r in rows if r[0].startswith('CASSIOPEIA') and '第2部分' in r[0])),('CLARION',next(r for r in rows if r[0].startswith('CLARION')))]:
  v=X['mrd_assay_comparison'][name]; cell=normalized(row[4])
  assert normalized(v['china_method']) in cell and str(v['china_exponent']) in cell
  assert list(map(float,re.findall(r'\d+\.\d+',row[5])))==v['mrd_pct_china']
 for name in ['castor','pollux']:
  tree=E.parse(arg.raw_dir/(name+'.xml')); target=X['china_2024_concordance'][name.upper()]
  found=[]
  for p0 in tree.findall('.//body//p'):
   para=normalized(stext(p0))
   if 'timetosubsequent' in para and f"{target['original_ttnt'][0]}v{target['original_ttnt'][1]}months" in para:
    found.append(True)
  assert len(found)==1,(name,len(found))
 for fname,(n,title) in X['study_registry_primary'].items():
  tree=json.loads((arg.raw_dir/fname).read_text())['protocolSection']
  assert tree['designModule']['enrollmentInfo']['count']==n
  titles=[x['measure'] for x in tree['outcomesModule']['primaryOutcomes']]
  assert all(t.startswith(title) for t in titles),(fname,titles)
  if fname=='pollux-reg.json':
   assert 'Time to Subsequent Anticancer Treatment' in [x['measure'] for x in tree['outcomesModule']['secondaryOutcomes']]
   assert [x['label'] for x in tree['armsInterventionsModule']['armGroups']]==[
    'Daratumumab + lenalidomide + dexamethasone','Lenalidomide + dexamethasone']
   records=json.loads((arg.raw_dir/fname).read_text())['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
   q=next(x for x in records if x['title']=='Time to Subsequent Anticancer Treatment')
   vals={z['groupId']:float(z['value']) for c in q['classes'] for cat in c['categories'] for z in cat['measurements']}
   ids=[v['id'] for v in q['groups'] if 'Daratumumab' in v['title']]
   assert len(ids)==1,(ids,q['groups'])
   tr=ids[0]; oth=next(k for k in vals if k!=tr)
   assert [vals[tr],vals[oth]]==X['china_2024_concordance']['POLLUX']['original_ttnt']
 g0=E.parse(arg.raw_dir/'firstrel26.xml')
 match=[q for q in g0.findall('.//p') if 'DRd/IsaRd' in stext(q) and 'POLLUX' in stext(q)]
 assert len(match)==1 and [x.get('rid') for x in match[0].findall('./xref')]==['b34']
 assert '10.1200/JCO.22.00940' in stext(g0.find(".//ref[@id='b34']"))
 mrd=E.parse(arg.raw_dir/'mrdbone.xml')
 assert '10.1186/s13045-020-00911-4' in stext(mrd.find(".//ref[@id='b30']"))
 burgos=E.parse(arg.raw_dir/'burgos20.xml')
 tables=burgos.findall('.//table-wrap')
 shared=X['upstream_burgos_study_order']
 older=next(q for q in tables if all(k in stext(q) for k in shared))
 def trial_order(t):
  return list(dict.fromkeys(re.findall(r'NCT0[0-9]{7}',stext(t))))
 assert trial_order(older)==trial_order(tab)==shared
 out['raw_checks']=checks
 out['structured_direct_checks']={'china_jats_full_table_rows':len(rows),'source_endpoint_paragraphs':2,
 'primary_registry_titles':4,'confirmed_POLLUX_registered_TTNT_and_arm_order':[vals[tr],vals[oth]],
 'domestic_2026_b34_conditions_checked':len(match),'source_table_identity_provenance_count':len(shared)}
print(json.dumps(out,ensure_ascii=False,indent=2))
