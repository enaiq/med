#!/usr/bin/env python3
"""Public PROSTATEx/PI-CAI archive lineage and labels, with aggregate-only output."""
import collections as cc, csv, hashlib, io, json, re, urllib.request, zipfile, xml.etree.ElementTree as ET
from datetime import datetime,timedelta
from concurrent.futures import ThreadPoolExecutor
PI='https://raw.githubusercontent.com/DIAGNijmegen/picai_labels/ce4a4723d7c46d882a6cbaacb40ed6c4be86282f/'
T='https://www.cancerimagingarchive.net/wp-content/uploads/'
U={
 'mapping':PI+'additional_resources/ProstateX-mapping.json','marksheet':PI+'clinical_information/marksheet.csv',
 'prostatex_train_zip':T+'ProstateX-TrainingLesionInformationv2.zip',
 'prostatex_test_csv':T+'ProstateX-Findings-Test.csv',
 'prostatex_test_orig_zip':T+'ProstateX-TestLesionInformation.zip',
 'prostatex2_train_zip':T+'ProstateX2-DataInfo-Train.zip',
 'prostatex2_test_zip':T+'ProstateX2-DataInfo-Test.zip',
 'prostatex_train_manifest':T+'PROSTATEx-train.tcia',
 'prostatex_test_manifest':T+'PROSTATEx-test.tcia',
 'prostatex2_train_manifest':T+'PROSTATExChallenge2-v2-doiJNLP.tcia',
 'prostatex2_test_manifest':T+'PROSTATEx2-test.tcia',
 'tcia_public_digest':T+'PROSTATEx-v1-doiJNLP-nbia-digest.xlsx',
}
def get(kv):
 k,u=kv
 for _ in range(2):
  try:
   rq=urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0 public imaging audit'})
   with urllib.request.urlopen(rq,timeout=18) as r:b=r.read()
   return k,(b,dict(url=u,bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
  except OSError as e:last=e
 return k,(None,dict(url=u,status=type(last).__name__))
def tcsv(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig','replace'))))
def zread(b,name='findings'):
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  fs=[k for k in z.namelist() if k.lower().endswith('.csv') and name in k.lower() and not k.startswith('__MAC')]
  return {k:tcsv(z.read(k)) for k in fs}
def match(a):
 z=re.search(r'prostatex[^0-9]*(\d+)',a,re.I)
 return 'ProstateX-'+z.group(1).zfill(4) if z else a.strip()
def key(r):
 k=next(i for i in r if i and (i.strip().lower() in ('proxid','patient','patientid','patient_id'))); return match(r[k])
def profile(a,MP,m):
 q=cc.defaultdict(list)
 for r in a:q[key(r)].append(r)
 kv=cc.Counter();kv2=cc.Counter();nd=0
 for i,v in q.items():
  if i not in MP:continue
  new=m[MP[i][0]];nd+=len(v)
  # Compare patient-level representations only when mapped examinations agree.
  assert len({m[k]['case_ISUP'] for k in MP[i]})==1
  w=[str(j.get('ClinSig','')).strip().upper() for j in v]
  if len(set(w)-{'TRUE','FALSE'})==0:
   nn=('TRUE' in w);qv=int(new['case_ISUP'])>=2
   kv[f"old_case_any_positive={nn}_new_exam_positive={qv}"]+=1
   kv2[f"old_case_any_positive={nn}_new_case_ISUP={new['case_ISUP']}"]+=1
 p=[str(r.get('ClinSig','')).strip().upper() for r in a]
 grade=[str(r.get('ggg',r.get('GGG',''))).strip() for r in a]
 return {'lesions':len(a),'distinct_patients':len(q),
         'patient_lesion_histogram':dict(sorted(cc.Counter(map(len,q.values())).items())),
         'old_lesion_ClinSig':dict(cc.Counter(p)),'old_lesion_GGG':dict(cc.Counter(grade)),
         'mapped_patient_count':len(set(q)&set(MP)),'mapped_lesions':nd,
         'unmapped_patient_count':len(set(q)-set(MP)),
         'mapped_new_case_endpoint_comparison':dict(sorted(kv.items())),
         'clinical_grade_aggregate':dict(sorted(kv2.items()))},set(q)
def run():
 with ThreadPoolExecutor(10) as e: R=dict(e.map(get,U.items()))
 b={k:v[0] for k,v in R.items()}; src={k:v[1] for k,v in R.items()}
 raw=json.loads(b['mapping'])
 if next(iter(raw)).casefold().startswith('prostatex'):
  MP=cc.defaultdict(list)
  for k,v in raw.items():MP[match(k)].append(v)
 else:
  raise ValueError('Unexpected published mapping direction')
 m={r['patient_id']+'_'+r['study_id']:r for r in tcsv(b['marksheet'])}
 all_mapped_studies={k for ks in MP.values() for k in ks}
 assert all_mapped_studies<=set(m.keys())
 p=cc.defaultdict(list)
 for r in m.values():p[r['patient_id']].append(r)
 map_p={m[k]['patient_id'] for k in all_mapped_studies}
 bhist=cc.Counter(r['center'] for r in m.values())
 cs=cc.Counter(r['case_csPCa'] for r in m.values())
 gs=cc.Counter(r['case_ISUP'] for r in m.values())
 out={'sources':src,'pi_cai':{'study_count':len(m),'patient_count':len(p),
        'number_of_patients_with_multiple_exams':sum(len(v)>1 for v in p.values()),
        'studies_per_patient_histogram':dict(sorted(cc.Counter(map(len,p.values())).items())),
        'multiple_exam_patients_differing_csPCa_outcome_count':sum(len({r['case_csPCa'] for r in g})>1 for g in p.values()),
        'case_ISUP':dict(sorted(gs.items())),'case_csPCa':dict(sorted(cs.items())),'center':dict(sorted(bhist.items())),
        'histology_type_counts':dict(sorted(cc.Counter(r['histopath_type'].strip() or '-' for r in m.values()).items())),
        'case_ISUP0_with_no_histology_record':sum(r['case_ISUP']=='0' and not r['histopath_type'].strip() for r in m.values())},
        'mapping':{'n_published_old_exam_links':len(raw),'unique_old_patient_ids':len(MP),'unique_new_studies':len(all_mapped_studies),'unique_new_patients':len(map_p),
        'number_of_linked_patients_with_multiple_linked_exams':sum(len(v)>1 for v in MP.values()),
        'centres_of_mapped_studies':dict(cc.Counter(m[k]['center'] for k in all_mapped_studies)),
        'csPCa_outcome':dict(cc.Counter(m[k]['case_csPCa'] for k in all_mapped_studies)),
        'old_mapping_linked_patients_with_later_or_other_public_exam':sum(len(p[k])>1 for k in map_p)},
        'lesion_lists':{},'image_manifests':{}}
 parts={}
 for k,d in b.items():
  if d is None:continue
  lists={k:tcsv(d)} if k=='prostatex_test_csv' else zread(d) if k.endswith('_zip') else {}
  for name,a in lists.items():
   if not a:continue
   try:y,keys=profile(a,MP,m)
   except (KeyError,StopIteration) as err:
    out['lesion_lists'][k+'/'+name]={'n':len(a),'header':list(a[0]),'error_type':type(err).__name__};continue
   out['lesion_lists'][k+'/'+name]=y
   parts[k]=keys
 if 'prostatex_train_zip' in parts and 'prostatex_test_csv' in parts:
  tr=parts['prostatex_train_zip'];te=parts['prostatex_test_csv']
  out['mapping']['known_train_test_lesion_subject_sets_intersect']=len(tr&te)
  out['mapping']['mapped_old_cases_in_neither_original_lesion_list']=len(set(MP)-(tr|te))

 if b['tcia_public_digest'] is not None:
  with zipfile.ZipFile(io.BytesIO(b['tcia_public_digest'])) as f:
   root=ET.fromstring(f.read('xl/worksheets/sheet1.xml'))
  row=root.findall('.//{*}row')
  def rowvals(w,keys=None):
   d={}
   for cell in w.findall('./{*}c'):
    k=re.match('[A-Z]+',cell.attrib['r']).group()
    if keys is not None and k not in keys:continue
    el=cell.find('./{*}is'); v=cell.find('./{*}v')
    if el is not None:d[k]=''.join(el.itertext()).strip()
    elif v is not None:d[k]=(v.text or '').strip()
   return d
  labels=rowvals(row[0]); chosen=('Patient ID','Study Instance UID','Study Date','Series Instance UID')
  cols={q:next(k for k,v in labels.items() if v==q) for q in chosen}
  def date(v):
   for f in ('%Y-%m-%d','%Y%m%d','%m-%d-%Y','%m/%d/%Y'):
    try:return datetime.strptime(v[:10],f).strftime('%m-%d-%Y')
    except ValueError:pass
   try:return (datetime(1899,12,30)+timedelta(days=float(v))).strftime('%m-%d-%Y')
   except (ValueError,OverflowError):return ''
  uids={}
  for q in row[1:]:
   a=rowvals(q,set(cols.values()))
   if all(x in a for x in cols.values()):
    uids[a[cols['Series Instance UID']]]=(match(a[cols['Patient ID']]),a[cols['Study Instance UID']],date(a[cols['Study Date']]))
  assert uids
  out['image_manifests']['tcia_digest_series']=len(uids)
  out['image_manifests']['tcia_digest_patients']=len({r[0] for r in uids.values()})
  out['image_manifests']['tcia_digest_study_UIDs']=len({r[1] for r in uids.values()})
  tcia_studykeys={r[0]+'_'+r[2] for r in uids.values()}
  out['mapping']['raw_exam_keys_matching_TciA_TechnicalDigest']=len(tcia_studykeys&raw.keys())
  for k,d in b.items():
   if d is None or not k.endswith('_manifest'):continue
   ident=set(re.findall(r'(?m)^\s*(\d+(?:\.\d+){5,})\s*$',d.decode('utf-8','replace')))
   uu=[uids[s] for s in ident if s in uids]
   pat={x[0] for x in uu};sid={x[1] for x in uu};exam={x[0]+'_'+x[2] for x in uu}
   out['image_manifests'][k]={'series_UID_in_manifest':len(ident),'matched_TCIA_series':len(uu),
       'study_UUIDs':len(sid),'subjects':len(pat),'same_subject_mapped_to_PI_CAI':len(pat&set(MP)),
       'matched_PI_CAI_exam_keys_in_published_crosswalk':len(exam&raw.keys()),
       'subjects_within_same_named_lesion_table':len(pat&parts.get(k.replace('_manifest','_csv' if (k=='prostatex_test_manifest') else '_zip'),set()))}
   parts[k]=pat
  for nn in [1,2]:
   pfx='prostatex'+('2' if nn==2 else '')
   if pfx+'_train_manifest' in parts and pfx+'_test_manifest' in parts:
    out['image_manifests'][pfx+'_image_train_test_subject_intersection']=len(parts[pfx+'_train_manifest']&parts[pfx+'_test_manifest'])
 print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__':run()
