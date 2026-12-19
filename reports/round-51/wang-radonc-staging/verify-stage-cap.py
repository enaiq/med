#!/usr/bin/env python3
"""Bound AJCC8 stage III in the two unstratified published HPV-positive source archives."""
from pathlib import Path
from collections import Counter
from openpyxl import load_workbook
import csv,hashlib,json,re,sys
p=Path(sys.argv[1])
def stuff(n):
 s=load_workbook(p/n,data_only=True,read_only=True).active
 it=iter(s.values); h=[str(v).strip() for v in next(it)]
 return [dict(zip(h,r)) for r in it]
def code(v,key,upper):
 x=re.sub(r'\s+','',str(v).upper())
 m=re.fullmatch(r'(?:[CYPR]?'+key+r')?([0-'+str(upper)+r'])(?:[A-D]|\.0)?',x)
 return int(m[1]) if m else None
def sha(n):
 with (p/n).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
rt=[r for r in stuff('rad-clinical.xlsx') if r['Ds Site']=='Oropharynx' and r['HPV']=='Yes, positive']
op=[o for o in stuff('opc.xlsx') if o['Ds Site']=='Oropharynx' and str(o['HPV_p16 status (IHC)']).strip().casefold().startswith('positive')]
with (p/'rad-map.csv').open(encoding='utf-8-sig') as fp:m={x['OPC-Radiomics']:x['RADCURE'] for x in csv.DictReader(fp)}
def analyze(rows,idfn):
 who=set(); ctr=Counter(); unknown=0; pos=0
 for r in rows:
  a,b=code(r['T'],'T',4),code(r['N'],'N',3)
  good=a==4 or b==3
  uncertain=a is None or b is None
  ctr[(a,b)]+=1
  if good or uncertain:who.add(idfn(r))
  pos+=bool(good); unknown+=bool(uncertain and not good)
 return who,{'documented_HPVpositive_OPC_source_rows':len(rows),'known_possible_T4_or_N3':pos,
  'additional_unknown_T_or_N_included_in_upper_bound':unknown,'bound_source_rows_including_unknown':len(who)}
rt_s,rv=analyze(rt,lambda r:r['patient_id']); op_s,ov=analyze(op,lambda r:m[r['Trial PatientID']])
assert len(rt_s)==rv['known_possible_T4_or_N3']+rv['additional_unknown_T_or_N_included_in_upper_bound']
assert len(op_s)==ov['known_possible_T4_or_N3']+ov['additional_unknown_T_or_N_included_in_upper_bound']
out={'source_hashes':{n:sha(n) for n in ['rad-clinical.xlsx','rad-map.csv','opc.xlsx']},'RADCURE':rv,'OPC_Radiomics':ov,
 'combined_max_stage_III_if_original_T_N_fields_carried_over_allow_duplicates_and_unknown':len(rt_s)+len(op_s),
 'combined_max_stage_III_if_original_T_N_fields_carried_over_deduplicated':len(rt_s|op_s),
 'published_table1_number_labelled_III_in_two_Toronto_roles':413,
 'conditions':['Published clinical AJCC8 HPV-mediated oropharyngeal stage III needs T4 or N3, and M0.',
  'This bound deliberately allows all M values, unknown T/N, focal positive legacy values, and every age, histology, and follow-up value.',
  'Counts are possible source rows, not application of patient-level AJCC8 staging in absence of clinical re-review.']}
print(json.dumps(out,indent=2,sort_keys=True))
