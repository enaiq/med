#!/usr/bin/env python3
"""Reproduce the aggregate FLIPI2 and GALLIUM publication comparisons."""
import argparse, hashlib, html, itertools, json, math, re, subprocess, unicodedata
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
p.add_argument('--vector',action='store_true',help='optional PyMuPDF check of the six displayed development-curve endpoints')
a=p.parse_args()
base=Path(__file__).resolve().parent
source=json.loads((base/'source-values.json').read_text())
f,g=source['flipi2'],source['gallium']
def label(k,bins): return 'LMH'[next(i for i, vals in enumerate(bins) if k in vals)]
o=f['original_risk_bins']; c=f['china_2020_table1_and_2022_annex_bins']
patterns=list(itertools.product(range(2),repeat=5))
risk_counts=lambda b: {x:sum(label(sum(y),b)==x for y in patterns) for x in 'LMH'}
trans={(j,k):sum(label(sum(y),o)==j and label(sum(y),c)==k for y in patterns) for j,k in itertools.product('LMH',repeat=2)}
at60={name:{j+k:sum(label(sum(y),o)==j and label(sum(y)+1,b)==k for y in itertools.product(range(2),repeat=4)) for j,k in itertools.product('LMH',repeat=2)} for name,b in [('china_2020_table1_2022_annex',c),('china_elderly_2024',o)]}

def pp5(v): return round(v,8)
fl={
 'formally_possible_feature_patterns':len(patterns),
 'original_class_pattern_counts_LMH':risk_counts(o),
 'annex_class_pattern_counts_LMH':risk_counts(c),
 'classification_transitions_same_five_binary_inputs':{j+k:v for (j,k),v in trans.items() if v},
 'at_age_exactly_60_transition_original_to_each_guideline':at60,
 'training_sample_from_figure':sum(f['train_baseline_counts']),
 'min_train_patients_outside_rituximab_group':sum(f['train_baseline_counts'])-f['candidate_treatment']['systemic_r'],
 'min_train_share_outside_rituximab_group_percent':pp5(100*(sum(f['train_baseline_counts'])-f['candidate_treatment']['systemic_r'])/sum(f['train_baseline_counts'])),
 'validation_sample_from_figure':sum(f['validation_baseline_counts']),
 'candidates_treatment_scope_from_table_1':sum(f['candidate_treatment'].values()),
 'comparison_same_training_groups_claimed_vs_table_3_5y_pfs_points':[pp5(x-y) for x,y in zip(f['china_elderly_2024_claim_r_5y_pfs_percent'],f['train_5y_pfs_percent'])],
 'china_elderly_2024_three_rates_reproduce_orig_5y_os':f['china_elderly_2024_claim_r_5y_pfs_percent']==f['train_5y_os_percent']
}
assert fl['training_sample_from_figure']==832 and fl['validation_sample_from_figure']==231
assert fl['candidates_treatment_scope_from_table_1']==942
assert fl['min_train_patients_outside_rituximab_group']==273
assert fl['classification_transitions_same_five_binary_inputs']=={'LL':1,'ML':5,'MM':10,'HH':16}
assert fl['china_elderly_2024_three_rates_reproduce_orig_5y_os']
def fisher(a,n,b,m):
 d=math.comb(n+m,a+b)
 lo=max(0,a+b-m); hi=min(n,a+b)
 l=[math.comb(n,k)*math.comb(m,a+b-k) for k in range(lo,hi+1)]
 return float(Fraction(sum(x for x in l if x<=l[a-lo]),d))
def pearson(a,n,b,m):
 p=(a+b)/(n+m)
 z=(a/n-b/m)/math.sqrt(p*(1-p)*(1/n+1/m))
 return math.erfc(abs(z)/math.sqrt(2))
def decround(x):
 return float((Decimal(x.numerator)/Decimal(x.denominator)).quantize(Decimal('.1'),rounding=ROUND_HALF_UP))
rows=[]
for i,r in enumerate(g['table3_outcomes_each_cell_g_events_g_total_r_events_r_total']):
 for j,(A,N,B,M) in enumerate(r):
  pt,lo,hi=g['table3_reported_pp_point_lower_upper'][i][j]
  d=100*(Fraction(A,N)-Fraction(B,M))
  item={'endpoint':g['table3_row_order'][i],'chemo':g['backbone_order'][j],'reproduced_pp':pp5(float(d)),
   'point_matches_at_printed_decimal':decround(d)==pt,'published_point_in_interval':lo<=pt<=hi,
   'published_midpoint_pp':pp5((lo+hi)/2)}
  if (i,j)==(3,1):
   sd=100*math.sqrt((A/N)*(1-A/N)/N+(B/M)*(1-B/M)/M)
   item.update({'wald_unstratified_95ci_pp':[pp5(float(d)+v*1.95996398454*sd) for v in [-1,1]],
    'pearson_unstratified_p':pp5(pearson(A,N,B,M)),'fisher_unstratified_p':pp5(fisher(A,N,B,M)),
    'candidate_lower_sign_flip_midpoint_pp':pp5((-lo+hi)/2),
    'interval_minimum_separation_even_with_rounding_pp':pp5(lo-pt-0.1)})
  rows.append(item)
assert len(rows)==12 and all(r['point_matches_at_printed_decimal'] for r in rows)
assert sum(r['published_point_in_interval'] for r in rows)==11
assert rows[10]['endpoint']=='CMR_IRC_Lugano' and not rows[10]['published_point_in_interval']
early=g['early_eoi_mrd_neg_g_r']; later=g['mature_eoi_mrd_pos_g_r']
mrd=lambda x:[pp5(100*k/n) for k,n in x]
gg={
 'chemo_table3_response_compares':rows,
 'ttnt_backbone_sums_total':list(map(sum,zip(*g['table3_ttnt_total_by_backbone']))),
 'ttnt_backbone_sums_events':list(map(sum,zip(*g['table3_ttnt_events_by_backbone']))),
 'ttnt_3y_km_rates_as_printed':g['table3_ttnt_3y_percent_by_backbone'],
 'registry_full_randomization':sum(g['registry_full_rituximab_obinutuzumab_counts']),
 'ema_histology_partition_fl_mzl_other':g['ema_full_histology_partition_fl_mzl_other'],
 'early_2016_end_induction_mrd_negative_percent':mrd(early),
 'early_2016_end_induction_mrd_fisher_two_sided':pp5(fisher(*early[0],*early[1])),
 'mature_2024_end_induction_mrd_negative_percent':mrd([(n-k,n) for k,n in later]),
 'mature_2024_end_induction_mrd_fisher_two_sided':pp5(fisher(*later[0],*later[1]))
}
assert sum(gg['ema_histology_partition_fl_mzl_other'])==gg['registry_full_randomization']==1401
assert gg['ttnt_backbone_sums_events']==g['table2_ttnt_events'] and gg['ttnt_backbone_sums_total']==[601]*2
def norm(s):
 s=html.unescape(s)
 return re.sub(r'\s+','',unicodedata.normalize('NFKC',s)).casefold().replace('–','-').replace('－','-').replace('−','-')
out={'flipi2':fl,'gallium':gg}
if a.raw_dir:
 checks={}
 for entry in json.loads((base/'sources.json').read_text())['locally_frozen']:
  file=a.raw_dir/entry['filename']
  b=file.read_bytes()
  assert hashlib.sha256(b).hexdigest()==entry['sha256'],entry['filename']
  for offsets,need in entry.get('anchors',[]):
   if offsets:
    s=subprocess.check_output(['pdftotext','-raw','-f',str(offsets[0]),'-l',str(offsets[1]),str(file),'-'],stderr=subprocess.DEVNULL).decode('utf-8')
   else: s=b.decode('utf-8')
   t=norm(s)
   miss=[v for v in need if norm(v) not in t]
   assert not miss,(entry['filename'],offsets,miss)
  if entry['filename']=='gallium-nih.json':
   j=json.loads(b)
   mr=j['resultsSection']['participantFlowModule']['periods'][0]['milestones'][0]
   assert mr['type']=='STARTED'
   assert [int(x['numSubjects']) for x in mr['achievements'] if int(x['numSubjects'])]==g['registry_full_rituximab_obinutuzumab_counts']
   assert j['protocolSection']['designModule']['enrollmentInfo']['count']==gg['registry_full_randomization']
  checks[entry['filename']]={'sha256':entry['sha256'],'quoted_anchor_checks':sum(len(x[1]) for x in entry.get('anchors',[]))}
 out['raw_checks']=checks
if a.vector:
 import fitz
 assert a.raw_dir, '--vector requires --raw-dir'
 with fitz.open(a.raw_dir/'federico.pdf') as doc:
  ds=doc[5].get_drawings()
 # The native PDF, page 6, has 1.0 and .2 ticks shared on the two upper panels.
 tick1=ds[4]['rect'].y0; tick02=ds[8]['rect'].y0
 semiper=(tick02-tick1)/0.8
 assert abs(tick1-70.705)<.01 and abs(tick02-166.638)<.01
 curves=[]
 for idx,k in zip(range(67,73),['PFS-0','PFS-1-2','PFS-3-5','OS-0','OS-1-2','OS-3-5']):
  path=ds[idx]
  xy=path['items'][-1][-1]
  assert path['rect'].y0<71 and path['type']=='s'
  assert (xy.x<300)==k.startswith('PFS')
  curves.append({'panel_and_score':k,'rightmost_pdf_x':round(xy.x,3),
   'endpoint_pdf_y':round(xy.y,3),'terminal_vector_percent':round(100*(1-(xy.y-tick1)/semiper),3)})
 checks=[[x['terminal_vector_percent'] for x in curves[:3]],[x['terminal_vector_percent'] for x in curves[3:]]]
 for traced,published in zip(checks,[f['train_5y_pfs_percent'],f['train_5y_os_percent']]):
  assert all(abs(x-y)<.6 for x,y in zip(traced,published))
 out['separate_published_vector_check']=curves
print(json.dumps(out,ensure_ascii=False,indent=2))
