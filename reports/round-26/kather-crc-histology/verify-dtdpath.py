#!/usr/bin/env python3
"""Recompute selected numbers transcribed from official eJournal Tables 1–3 and sections 2.2.2–3."""
import argparse,csv,json
from decimal import Decimal as D, ROUND_DOWN, ROUND_HALF_UP
from pathlib import Path
M=['accuracy','precision','recall','f1']
def audit(rows):
 i={(r['source'],r['dataset'],r['model']):r for r in rows}
 def minus(a,b,metrics=M):return {k:str(D(a[k])-D(b[k])) for k in metrics}
 def selected(s,d,m):return i[s,d,m]
 out={}
 for d,m in [('BreakHis','ImmunoDiff'),('PCam','HGPT')]:
  out[d+'_table2_dt_minus_'+m]=minus(selected('table_2',d,'DT-DPath'),selected('table_2',d,m))
 d='NCT-CRC-HE-100K'
 for m in ('ImmunoDiff','UNI'):
  a=selected('table_2',d,'DT-DPath')
  out[d+'_accuracy_advantage_over_'+m]={s:minus(a,selected(s,d,m),['accuracy'])['accuracy'] for s in ('table_2','section_2.2.2')}
 d='BreakHis'
 for s in ('table_3','section_2.2.3'):
  row=selected(s,d,'DT-DPath')
  out[d+'_'+s+'_delta']=minus(row,selected('table_3',d,'baseline'))
 out['BreakHis_table_minus_prose_both_components']=minus(selected('table_3',d,'DT-DPath'),selected('section_2.2.3',d,'DT-DPath'))
 quantum=D('0.01')
 def grid(row):
  n=int(row['n']); printed=D(row['accuracy'])
  q=max(0,min(n,int(printed*n/100)))
  local=range(max(0,q-5),min(n,q+6)+1)
  return {'printed_accuracy':row['accuracy'],'n':n,
          'round_half_up_correct_counts':[k for k in local if (100*D(k)/n).quantize(quantum,rounding=ROUND_HALF_UP)==printed],
          'truncate_correct_counts':[k for k in local if (100*D(k)/n).quantize(quantum,rounding=ROUND_DOWN)==printed],
          'nearby_counts':[[k,str((100*D(k)/n).quantize(D('0.00001')))] for k in [q,min(n,q+1)]]}
 out['single_pooled_evaluation_grid']={'/'.join((r['source'],r['dataset'],r['model'])):grid(r) for r in rows if r['source'] in ('table_3','section_2.2.3')}
 return out
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('input',type=Path,nargs='?',default=Path(__file__).with_name('published-cells.csv'))
 a=p.parse_args()
 with a.input.open(encoding='utf-8',newline='') as f:out=audit(list(csv.DictReader(f)))
 print(json.dumps(out,indent=2))
