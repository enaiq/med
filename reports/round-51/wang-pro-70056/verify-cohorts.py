#!/usr/bin/env python3
"""Reconcile original head/neck file units with published role/eligibility; aggregate only."""
from collections import Counter
from pathlib import Path
import csv,gzip,hashlib,io,json,math,statistics,sys,zipfile
from openpyxl import load_workbook
p=Path(sys.argv[1])
def tab(n,i=0):
    w=load_workbook(p/n,data_only=True,read_only=True)
    rows=iter(w.worksheets[i].values)
    h=[str(x).strip() for x in next(rows)]
    return [dict(zip(h,q)) for q in rows if any(x is not None for x in q)]
def csvf(n):
    with (p/n).open(encoding='utf-8-sig',errors='strict') as f:return list(csv.DictReader(f))
def zipped(n):
    with zipfile.ZipFile(p/n) as z:
        name,=z.namelist()
        return list(csv.DictReader(io.StringIO(z.read(name).decode('utf-8-sig'))))
def val(x):
    try:v=float(x)
    except (ValueError,TypeError):return None
    return v if math.isfinite(v) else None
def freqs(xs,k):
    return dict(Counter(str(r[k]) for r in xs))
def sha(n):
    with (p/n).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
files=['wang.pdf','hn1.zip','hn1-v2.csv','md-current.csv','md-legacy.csv','md-atlas.xlsx','md-map.csv','md-digest.xlsx','md-parent-digest.xlsx','opc.xlsx']
h=zipped('hn1.zip'); ho=csvf('hn1-v2.csv')
def hpass(z):
    return [r for r in z if r['index_tumour_location'].lower()=='oropharynx' and r['ajcc_stage'].lower().startswith(('iii','iv'))]
hp=hpass(h); hh=hpass(ho)
assert {r['id'] for r in hp}=={r['id'] for r in hh}
hno=[r for r in hp if r['cancer_surgery_performed'].lower()=='no']
hyes=[r for r in hp if r['cancer_surgery_performed'].lower()=='yes']
def hnrow(xs):
    return {'n':len(xs),'sex':freqs(xs,'biological_sex'),'detailed_stage':freqs(xs,'ajcc_stage'),
            'chemo':freqs(xs,'chemotherapy_given'),'OS_events':sum(r['event_overall_survival']=='1' for r in xs),
            'median_age':statistics.median(float(r['age_at_diagnosis']) for r in xs)}
hn={'total':len(h),'oropharynx_full':sum(r['index_tumour_location']=='oropharynx' for r in h),'profile_stage_only':hnrow(hp),
    'profile_excluding_surgery':hnrow(hno),'older_public_v2_same_stage_candidates':len(hh),
    'older_public_v2_surgery_yes_in_scope':sum(r['cancer_surgery_performed'].strip().lower()=='yes' for r in hh),
    'current_public_v3_surgery_yes_in_scope':len(hyes),
    'current_hn1_public_clinical_cause_of_death_field':any('cause' in k.lower() for k in h[0]),
    'published_table1_median_age':62,'published_table1_no_surgery_text':True}
assert hn['profile_stage_only']['sex']=={'male':57,'female':17}
assert hn['profile_stage_only']['chemo']=={'none':37,'concomitant':26,'concurrent':11}
assert hn['profile_stage_only']['detailed_stage']['iii']==14
mc=csvf('md-current.csv'); old=csvf('md-legacy.csv'); mg=csvf('md-map.csv'); mt=tab('md-atlas.xlsx')
key=list(mc[0])[0]; key2=list(mc[0])[-1]; ko=list(old[0])[0]
assert all(r[key]==r[key2] for r in mc)
mo={r[ko]:r for r in old}; mz={r[key]:r for r in mc}
assert len(mo)==len(old)==len(mz)==len(mc) and mo.keys()==mz.keys()
sel=[r for r in mc if r['AJCC Stage (7th edition)'] in ('III','IV')]
assert freqs(sel,'Gender')=={'Male':411,'Female':62}
assert freqs(sel,'AJCC Stage (7th edition)')=={'III':67,'IV':406}
assert freqs(sel,'Therapeutic Combination')=={'Radiation alone':46, 'Concurrent chemoradiotherapy':257,
 'Induction chemotherapy+Radiation alone':46,'Induction chemotherapy + concurrent chemoradiotherapy':124}
atlas={r['TCIA PatientID']:r for r in mt}
mapset={next(iter(r.values())) for r in mg}
assert len(mapset)==70 and mapset<=set(atlas)&set(mz)
pair=[(r,atlas[r[key]]) for r in sel if r[key] in mapset]
ca=Counter(t['Cause of Death'] for _,t in pair)
de=Counter(t['Cause of Death'] for r,t in pair if r['Vital status']==t['Alive or Dead']=='Dead')
child=tab('md-digest.xlsx'); parent=tab('md-parent-digest.xlsx')
def image(ds):
    ct={r['Patient ID'] for r in ds if r['Modality']=='CT'}
    rt={r['Patient ID'] for r in ds if r['Modality']=='RTSTRUCT'}
    who={r[key] for r in sel}
    return {'CT_archive_people':len(ct),'RTSTRUCT_archive_people':len(rt),'published_stage_only_candidate_with_CT':len(who&ct),'published_stage_only_candidate_with_CT_and_RTSTRUCT':len(who&ct&rt)}
md={'current_clinical_source_rows':len(mc),'same_identifier_two_current_columns':sum(r[key]==r[key2] for r in mc),
    'fingerprint_stage_III_IV_only':{'n':len(sel),'sex':freqs(sel,'Gender'),'stage':freqs(sel,'AJCC Stage (7th edition)'),
         'treatment':freqs(sel,'Therapeutic Combination'),'vital':freqs(sel,'Vital status'),
         'median_age':statistics.median(float(r['Age at Diag']) for r in sel)},
    'officially_listed_intersection_all':len(mapset),'certified_intersection_within_stage_candidate':len(pair),
    'atlas_cause_counts_within_certified_subset':dict(ca),'atlas_cause_counts_when_both_sources_mark_dead':dict(de),
    'vitstatus_disagreement_in_certified_subset':sum(r['Vital status']!=t['Alive or Dead'] for r,t in pair),
    'current_public_radiomics_cause_field':any('cause' in k.lower() for k in mc[0]),
    'Parent_imaging_manifest':image(parent),'Child_imaging_manifest':image(child)}
# Official correction provides a separate old/new endpoint bridge, compared by archive key.
duration=['Overall survival_duration','Local control_duration','Regional control_duration','Locoregional control_duration','Freedom from distant metastasis_duration']
corr={}
for col in duration:
    nk=col+' of Merged updated ASRM V2'
    ds=[(val(r[col]),val(mz[k][nk])) for k,r in mo.items()]
    ok=[(a,b) for a,b in ds if a is not None and b is not None]
    flag={'Overall survival_duration':'Vital status','Local control_duration':'Local control','Regional control_duration':'Regional control',
          'Locoregional control_duration':'Locoregional control','Freedom from distant metastasis_duration':'Freedom from distant metastasis'}[col]
    e=[(val(r[col]),val(mz[k][nk])) for k,r in mo.items() if mz[k][flag]==('Dead' if flag=='Vital status' else 'No')]
    both=[(a,b) for a,b in e if a is not None and b is not None]
    corr[col]={'flag_labels_literal_disagreements':sum(r[flag]!=mz[k][flag] for k,r in mo.items()),
       'numeric_timings_both':len(ok),'unequal_native_numeric_values_gt_1e_7':sum(abs(a-b)>1e-7 for a,b in ok),
       'median_old_native_units':statistics.median(a for a,b in ok),'median_corrected_native_units':statistics.median(b for a,b in ok),
       'events_only_numeric_old':sum(a is not None for a,b in e),'events_only_numeric_corrected':sum(b is not None for a,b in e),
       'events_unequal_native_numeric_values_with_both':sum(abs(a-b)>1e-7 for a,b in both)}
op=tab('opc.xlsx'); op=[r for r in op if r['Ds Site']=='Oropharynx']
stage='Stage\n(AJCC 7th Edition)'
pstage=[r for r in op if str(r[stage]).startswith(('III','IV'))]
pres=[r for r in pstage if r['Cause of Death'] is None or str(r['Cause of Death']).lower().startswith('index')]
opc={'clinical_records':len(op),'stage_III_IV':len(pstage),'stage_III_IV_alive_or_index_death_only':len(pres),'publish_RBOPC_n':470,
     'source_cause_filter_profile':{'sex':freqs(pres,'Sex'),'stage':freqs(pres,stage),'chemotherapy':freqs(pres,'Chemotherapy')}}
res={'SHA256_public_inputs':{n:sha(n) for n in files},'HN1':hn,'MDACC_Clinical':md,
     'TCIA_MDACC_EndPoint_Fix_legacy_comparison':corr,'OPC_606_control':opc}
print(json.dumps(res,indent=2,sort_keys=True))
