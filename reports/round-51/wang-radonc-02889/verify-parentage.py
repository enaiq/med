#!/usr/bin/env python3
"""Audit versioned open TCIA clinical files and series manifest memberships, aggregate only."""
from pathlib import Path
from collections import Counter
from datetime import datetime
from openpyxl import load_workbook
import csv,hashlib,json,math,re,sys
p=Path(sys.argv[1])
def book(n):
 w=load_workbook(p/n,read_only=True,data_only=True)
 rows=iter(w.active.values); h=[str(v).strip() for v in next(rows)]
 return [dict(zip(h,row)) for row in rows if any(x is not None for x in row)]
def cs(n):
 with (p/n).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def sha(n):
 with (p/n).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def group(c,k):return {z[k]:z for z in c}
def count(c,k):return {str(a):b for a,b in Counter(x[k] for x in c).items()}
def num(x):
 try:r=float(x)
 except (TypeError,ValueError):return None
 return r if math.isfinite(r) else None
rad=book('rad-clinical.xlsx'); opc=[r for r in book('opc.xlsx') if r['Ds Site']=='Oropharynx']; mp={x['OPC-Radiomics']:x['RADCURE'] for x in cs('rad-map.csv')}
rr=group(rad,'patient_id'); oo=group(opc,'Trial PatientID'); opk={mp[k]:y for k,y in oo.items()}
assert len(rr)==3346 and len(mp)==len(oo)==len(opk)==606 and mp.keys()==oo.keys() and opk.keys()<=rr.keys()
def pred_r(x):
 return x['Ds Site']=='Oropharynx' and x['HPV']=='Yes, positive' and num(x['Age']) is not None and num(x['Age'])>=18
def pred_o(x):
 return str(x['HPV_p16 status (IHC)']).strip().lower().startswith('positive') and num(x['Age at diagnosis']) is not None and num(x['Age at diagnosis'])>=18
rpos={k:v for k,v in rr.items() if pred_r(v)}
opos={k:v for k,v in opk.items() if pred_o(v)}
r_exact={k:v for k,v in rpos.items() if v['Path']=='Squamous Cell Carcinoma'}
dr=book('rad-digest.xlsx'); do=book('rad-opc-digest.xlsx')
sk='Series Instance UID'; ak='Patient ID'
def series(d,m):return {r[sk]:(r[ak],r['Image Count'],r['Study Instance UID']) for r in d if r['Modality']==m}
ct0,ct1=series(dr,'CT'),series(do,'CT')
st0,st1=series(dr,'RTSTRUCT'),series(do,'RTSTRUCT')
assert len(ct0)==3346 and len(ct1)==606 and len(st1)==603
assert set(ct1)<=set(ct0) and all(ct0[k]==v for k,v in ct1.items())
assert set(st1)<=set(st0) and all(st0[k]==v for k,v in st1.items())
assert {v[0] for v in ct1.values()}==set(opk)
mt={'mapping_rows':len(opk),'prefix_parent_clinical_donors':len(rr),'shared_CT_series_exact_on_UID_DICOM_instance_count':len(ct1),
    'shared_RTSTRUCT_series_exact_on_UID_instance_count':len(st1),'parent_CT':len(ct0),'parent_RTSTRUCT':len(st0),
    'current_mapped_OPC_challenge_role_counts':count([rr[k] for k in opk],'RADCURE-challenge')}
rd_fields=['Local','Regional','Distant']
od_fields=['Local Failure','Regional Failure','Distant Failure']
ol={f:next(k for k in opc[0] if k.startswith('Time interval') and ' '+f.split(' ')[0].lower()+' failure' in k) for f in od_fields}
okw='Time interval from the date of diagnosis to the RT start date (days)'
oek='Time interval from the date of diagnosis to the RT end date (days)'
ofw='Time interval from the date of diagnosis to the date of last FU  (days)'
stage_o=next(k for k in opc[0] if k.startswith('Stage'))
def p_elig_r(z,h,ambig):
 ev=[(z['Date '+k]-z['RT Start']).days for k in rd_fields if isinstance(z['Date '+k],datetime) and
    (z[k]=='Yes' or ambig and z[k] in ('Persistent','Possible'))]
 hit=any(0<=v<=h for v in ev); due=(z['Last FU']-z['RT Start']).days
 return hit if hit or due>=h else None
def p_elig_o(z,h,ambig,fr):
 t=num(z[fr]); fs=num(z[ofw]); 
 if t is None:return None
 ev=[num(z[ol[k]])-t for k in od_fields if num(z[ol[k]]) is not None and
     (str(z[k]).startswith('Yes') or ambig and z[k]=='Persistent')]
 hit=any(0<=v<=h for v in ev)
 return hit if hit or fs is not None and fs-t>=h else None
def summar(a,b):
 both=a.keys()&b.keys()
 return {'RADCURE_rows':len(a),'OPC_archive_rows':len(b),'matched_same_donors':len(both),
      'records_sum':len(a)+len(b),'unique_donors_union':len(a.keys()|b.keys()),
      'RADCURE_events':sum(a.values()),'OPC_archive_events':sum(b.values()),
      'matched_binary_agreement':sum(a[k]==b[k] for k in both),
      'additional_rows_needed_to_reach_reported_internal_556':max(0,556-len(a.keys()|b.keys()))}
checks={}
for h in (1825,1826,1827):
 for amid in (False,True):
    a={k:look for k,v in r_exact.items() if (look:=p_elig_r(v,h,amid)) is not None}
    for fr in (okw,oek):
        b={k:look for k,v in opos.items() if (look:=p_elig_o(v,h,amid,fr)) is not None}
        checks[f'{h}_days_{str(amid).lower()}_persistent_possible_OPC_{"rt_start" if fr==okw else "rt_end"}']=summar(a,b)
# Generous cap: strongest possible negative pool measured from diagnosis, and any differently
# timed recurrence, even after 5 years, generates an eligible row. Histology here is unrestricted.
def years(z):return num(z['Length FU']) or 0
ar={k for k,v in rpos.items() if years(v)>=5 or any(bool(v[f]) or v['Date '+f] is not None for f in rd_fields)}
ao={k for k,v in opos.items() if (num(v[ofw]) or 0)>=1825 or any(bool(v[f]) or num(v[ol[f]]) is not None for f in od_fields)}
def stage3(v):return bool(re.match(r'^III[A-C]?$',str(v).strip().upper()))
rr_any=[v for v in rad if v['Ds Site']=='Oropharynx']
st={'published_internal_two_roles_total':556,'published_internal_stageIII_combined':413, 
    'source_stageIII_RADCURE_unfiltered_oropharynx':sum(stage3(v['Stage']) for v in rr_any),
    'source_stageIII_legacy_OPC_unfiltered_oropharynx':sum(stage3(v[stage_o]) for v in opc),
    'source_stageIII_RADCURE_adult_HPVpositive_strict_SCC':sum(stage3(v['Stage']) for v in r_exact.values()),
    'source_stageIII_legacy_OPC_adult_HPVpositive':sum(stage3(v[stage_o]) for v in opos.values()),
    'source_stage_counts_RADCURE_adult_HPVpositive_strict_SCC':count(r_exact.values(),'Stage'),
    'source_stage_counts_legacy_OPC_adult_HPVpositive':count(opos.values(),stage_o)}
md=[r for r in cs('md-current.csv') if r['HPV Status']=='P']
mdt={'full_HPV_positive_rows':len(md),'clinical_AJCC7_histogram':count(md,'AJCC Stage (7th edition)'),
     'any_local_regional_distant_recorded_failure_all_dates':sum(any(r[k]=='No' for k in ['Local control','Regional control','Freedom from distant metastasis']) for r in md)}
out={'source_hashes':{k:sha(k) for k in ['rad-clinical.xlsx','rad-map.csv','opc.xlsx','rad-digest.xlsx','rad-opc-digest.xlsx','md-current.csv']}, 
 'official_image_index_overlap':mt,'published_filters_assumptions':checks,'AJCC7_source_field_capacity':st,
 'very_generous_cap_eligible_union':{'use_diagnosis_baseline_fallback_for_FU_instead_of_end_RT':True,
   'allow_all_timings_of_possible_persistent_failures':True,'omit_histology_limits_but_retain_documented_positive_HPV_and_adult_OPC':True,
   'RADCURE_rows':len(ar),'OPC_archive_rows':len(ao),'shared':len(ar&ao),'unique_donors_union':len(ar|ao),
   'additional_rows_needed_to_reach_reported_internal_556':max(0,556-len(ar|ao))},
 'MDACC_independent_archive_comparator':mdt}
print(json.dumps(out,indent=2,sort_keys=True))
