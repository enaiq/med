#!/usr/bin/env python3
"""Aggregate-only fixed-effect and interval reproduction, with optional original-source checks."""
import argparse,hashlib,itertools,json,math,re,subprocess,unicodedata,xml.etree.ElementTree as ET
from pathlib import Path
A=argparse.ArgumentParser()
A.add_argument('--raw-dir',type=Path)
arg=A.parse_args()
D=Path(__file__).resolve().parent
v=json.loads((D/'source-values.json').read_text())
a,m,s,c=(v[k] for k in ('apl15','ma_2016','scclg_2023','chinese_2025'))
Z95=1.959963984540054
Z90=1.6448536269514722
def wp(p,n,q,m): return math.sqrt(p*(1-p)/n+q*(1-q)/m)
def two(z): return math.erfc(abs(z)/math.sqrt(2))
def ratespair(data):
 (x,n),(y,m)=data
 p,q=x/n,y/m
 d,se=p-q,wp(p,n,q,m)
 return {'counts':data,'rates_pct':[100*p,100*q],'difference_pp':100*d,
         'SE_pp':100*se,'symmetric_normal_95_ci_pp':[100*(d-Z95*se),100*(d+Z95*se)],
         'symmetric_normal_90_ci_pp':[100*(d-Z90*se),100*(d+Z90*se)],
         'ordinary_equal_risk_p':two(d/se)}
def fixed(rows):
  w=[1/(se**2) for logh,se in rows]
  total=sum(w)
  t=sum(z*x for z,(x,_) in zip(w,rows))/total
  se=1/math.sqrt(total)
  z=abs(t/se)
  return {'log_hr':t,'se':se,'weights_pct':[100*i/total for i in w],
          'hr_ci':[math.exp(t),math.exp(t-Z95*se),math.exp(t+Z95*se)],
          'z':z,'p_two':two(z)}
def conservative_fixed_rounding(data):
  """All effects are negative. Bound |Z| using independent w and |effect| intervals."""
  h=.005
  w_min=[1/(se+h)**2 for x,se in data]
  w_max=[1/(se-h)**2 for x,se in data]
  zl=sum(i*(abs(x)-h) for i,(x,se) in zip(w_min,data))/math.sqrt(sum(w_max))
  zh=sum(i*(abs(x)+h) for i,(x,se) in zip(w_max,data))/math.sqrt(sum(w_min))
  return [two(zh),two(zl)]
def fisher_two(k,n,j,m):
 N=n+m; K=k+j; d=math.comb(N,K)
 cur=math.comb(n,k)*math.comb(m,j)
 return sum(math.comb(n,x)*math.comb(m,K-x) for x in range(max(0,K-m),min(n,K)+1) if math.comb(n,x)*math.comb(m,K-x)<=cur)/d
rr={
  'ITT_DFS_count_diagnostic':ratespair(a['reported_itt_dfs_counts']),
  'PP_DFS_count_diagnostic':ratespair(a['reported_pp_dfs_counts']),
  'high_risk_DFS_count_diagnostic':ratespair(a['high_risk_itt_dfs_counts'])
}
assert sum(a['randomized'])==128 and sum(n for x,n in a['reported_itt_dfs_counts'])==124
assert [n-i for n,i in zip(a['randomized'],a['induction_deaths'])]==[60,64]
assert a['reported_itt_dfs_difference_ci_pp'][0]<a['reported_itt_dfs_difference_ci_pp'][1]
assert abs(a['reported_pp_dfs_difference_ci_pp'][0]-sum(a['reported_pp_dfs_difference_ci_pp'][1:])/2)>.5
assert all(z['symmetric_normal_95_ci_pp'][0]<0 for z in rr.values())
assert [round(x,1) for x in rr['PP_DFS_count_diagnostic']['symmetric_normal_95_ci_pp']]==[-1.6,5.0]
assert rr['high_risk_DFS_count_diagnostic']['symmetric_normal_95_ci_pp'][0]<a['all_risk_noninferiority_margin_pp']
rr['cardiac_grade34_reported_counts_Fisher_p_both_displayed_denominators']={
    'table3':fisher_two(a['cardiac_grade34_counts'][0],a['cardiac_grade34_denominators_table3'][0],a['cardiac_grade34_counts'][1],a['cardiac_grade34_denominators_table3'][1]),
    'prose':fisher_two(a['cardiac_grade34_counts'][0],a['cardiac_grade34_denominators_prose'][0],a['cardiac_grade34_counts'][1],a['cardiac_grade34_denominators_prose'][1])}
rr['planned_72_randomized_128_and_DFS_124']=[a['old_protocol_planned_total'],sum(a['randomized']),sum(n for x,n in a['reported_itt_dfs_counts'])]
ff={k:fixed(rows) for k,rows in m['figure3_fixed_effect_inputs'].items()}
ffs={k:conservative_fixed_rounding(rows) for k,rows in m['figure3_fixed_effect_inputs'].items()}
assert m['abstract_body_p_for_efs_os']==c['p510_efs_os_p']
assert m['figure3_hr_lo_hi_z_p']['EFS'][-1]==0.0009
assert round(ff['EFS']['p_two'],4)==0.0009 and round(ff['OS']['p_two'],3)==0.009
assert ffs['EFS'][1]<c['p510_efs_os_p'][0]
assert all([round(x,2) for x in ff[k]['hr_ci']]==m['figure3_hr_lo_hi_z_p'][k][:3] for k in ff)
assert s['abstract_randomized_numbers']==list(reversed(s['table1_figure1_randomized_numbers']))
assert s['table2_induction_sets']==s['table1_figure1_randomized_numbers']
assert sum(s['table1_high_risk_numbers'])==57 and sum(s['table1_figure1_randomized_numbers'])==s['all_risk_n']
assert s['all_risk_eight_year_efs']>c['p511_high_risk_and_eight_year_evidence'][1]
n1,n2=s['table1_figure1_randomized_numbers']
p1,p2=s['figure2_five_year_efs']
se=wp(p1,n1,p2,n2)
onep=0.5*two((p1-p2-s['primary_ni_margin_fraction'])/se)
assert round(onep,6)==s['primary_ni_p_printed'] and round(se*Z90,3)==s['five_year_reported_ci_displayed_percent_points'][1]
assert round(se*Z95,3)!=s['five_year_reported_ci_displayed_percent_points'][1]
sc={'abstract_arms_in_print_order':s['abstract_randomized_numbers'],'figure1_and_table1_arms':s['table1_figure1_randomized_numbers'],
    'high_risk_n':sum(s['table1_high_risk_numbers']),'all_risk_n':s['all_risk_n'],'all_risk_eight_year_pct':s['all_risk_eight_year_efs'],
    'positive_safety_stage_sets':[s['table2_induction_sets'],s['table3_consolidation_sets']],
    'diagnostic_independent_binomial_se_fraction':se,'nominal_two_sided_90_ci_half_width_pp':100*se*Z90,
    'nominal_two_sided_95_ci_half_width_pp':100*se*Z95,'margin_one_sided_wald_p':onep,
    'printed_percent_points':s['five_year_reported_ci_displayed_percent_points'],
    'ratio_diagnostic_95_half_width_to_printed':100*se*Z95/s['five_year_reported_ci_displayed_percent_points'][1]}
r={'APL15':rr,'Ma2016':{'fixed_effect_recalculated':ff,'conservative_P_envelopes_by_print_precision':ffs,'transmitted_efs_P_factor':round(c['p510_efs_os_p'][0]/m['figure3_hr_lo_hi_z_p']['EFS'][-1])},'SCCLG':sc}
if arg.raw_dir:
  root=arg.raw_dir.resolve()
  src=json.loads((D/'sources.json').read_text())
  raw={}
  def norm(txt):
    txt=unicodedata.normalize('NFKC',txt).casefold()
    for ch in '·–‑−—‐':
      txt=txt.replace(ch,'.' if ch=='·' else '-')
    return re.sub(r'\s+','',txt)
  for record in src['downloaded']:
    f=root/record['file']; blob=f.read_bytes()
    assert hashlib.sha256(blob).hexdigest()==record['sha256'],record['file']
    total=0
    for check in record['checks']:
      kind=record['kind']
      if kind=='pdf':
        cmd=['pdftotext','-raw']
        if 'page' in check:cmd+=['-f',str(check['page']),'-l',str(check['page'])]
        t=subprocess.check_output(cmd+[str(f),'-'],text=True)
      elif kind=='xml':
        j=ET.fromstring(blob)
        if 'ref' in check:
          j=next(x for x in j.findall('.//ref') if x.get('id')==check['ref'])
        t=' '.join(j.itertext())
      elif kind=='nih':
        j=json.loads(blob)['protocolSection'];t=str(j['identificationModule'])+str(j['designModule']['enrollmentInfo'])+str(j['outcomesModule'])
      elif kind=='png':
        assert blob[:8]==b'\x89PNG\x0d\x0a\x1a\x0a'
        t=str(int.from_bytes(blob[16:20],'big'))+'x'+str(int.from_bytes(blob[20:24],'big'))
      else: raise ValueError(kind)
      missing=[x for x in check['anchors'] if norm(x) not in norm(t)]
      assert not missing,(record['file'],check.get('page'),check.get('ref'),missing)
      total+=len(check['anchors'])
    raw[record['file']]=total
  r['raw_checks']=raw
print(json.dumps(r,ensure_ascii=False,indent=2))
