#!/usr/bin/env python3
"""Audit publicly printed aggregates and original ROC artwork; emit no patient records."""
import argparse
from collections import Counter
import csv
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json,math,re,subprocess,unicodedata
from pathlib import Path
import fitz
from lxml import etree
import numpy as np
from PIL import Image
from scipy.stats import chi2_contingency,chi2,norm,fisher_exact
M=Path(__file__).with_name('sources.json')
def sha(b):return sha256(b).hexdigest()
def txt(s):return ' '.join(unicodedata.normalize('NFKC',s).split())
def rr(x,n=10):return round(float(x),n)
def ena_canonical(b):
 h,*body=b.decode().splitlines()
 return ('\n'.join([h]+sorted(body))+'\n').encode()
def fbytes(spec,base,offline):
 p=base/spec['file']
 if not p.exists():
  if offline: raise FileNotFoundError(p)
  p.write_bytes(subprocess.check_output(['curl','-fLsS','--max-time','70','--retry','1',spec['url']]))
 b=p.read_bytes()
 if spec.get('canonicalization')=='sort_ENA_rows_keep_header':
  if sha(ena_canonical(b))!=spec['canonical_sha256']:raise ValueError('Frozen ENA rows differ: '+str(p))
 elif len(b)!=spec['bytes'] or sha(b)!=spec['sha256']:raise ValueError('Frozen source mismatch: '+str(p))
 return p.name,p
def pdftext(doc,p):return txt(doc[p-1].get_text())
def img(p):return np.asarray(Image.open(p).convert('RGB')).astype('int16')
def n(x):return int(re.match(r'^\d+',x).group())
def matrix_stats(m):
 t,p,df,_=chi2_contingency(m,correction=False)
 out=dict(pearson_chi2=rr(t),pearson_p=rr(p,16),df=df)
 if len(m)==2:
  q,p1,_,_=chi2_contingency(m,correction=True)
  out.update(yates_chi2=rr(q),yates_p=rr(p1,16),fisher_two_sided=rr(fisher_exact(m).pvalue,16))
 return out
def tables(p):
 xml=etree.parse(str(p)); out=[]
 for w in xml.xpath('//table-wrap'):
  out.append([ [txt(''.join(c.itertext())) for c in r.xpath('./th|./td')] for r in w.xpath('.//tr')])
 return out
def xmltext(node):return txt(''.join(node.itertext()))
def auc(cum,counts,tot,deaths):
 x=[0]+[(k-d)/(tot-deaths) for k,d in zip(counts,cum)]+[1]
 y=[0]+[d/deaths for d in cum]+[1]
 return float(np.trapezoid(y,x))
ROCAX={'PMC_journal_JPG':[(50,344,322,27),(402,697,322,27)],
       'PDF_xref172':[(125,860,805,68),(1005,1742,805,68)]}
def masks(a):
 r,g,b=np.moveaxis(a,-1,0)
 return {'blue':(b-r>18)&(b-g>12),'green':(g-r>13)&(g-b>10)}
def distance(mask,x,y):
 i=int(round(x));j=int(round(y));h,w=mask.shape
 xa=max(0,i-20);xb=min(w,i+21);ya=max(0,j-20);yb=min(h,j+21)
 yy,xx=np.nonzero(mask[ya:yb,xa:xb])
 if not len(yy):return 40.
 return float(np.min(np.hypot(xx+xa-x,yy+ya-y)))
def near(m,ax,cum,N,D,color,rank):
 # By the staging definitions both models share the highest and lowest cuts.
 # The green trace covers the coincident strokes, so use it at those cuts.
 c='green' if rank in (0,2) else color
 x0,x1,y0,y1=ax
 res=[]
 for d in range(D+1):
  if not 0<=cum-d<=N-D or d>cum:continue
  x=x0+(cum-d)/(N-D)*(x1-x0)
  y=y0-d/D*(y0-y1)
  res.append((distance(m[c],x,y),d,x,y))
 return sorted(res)
def optical(p,j):
 d=fitz.open(p['PMC6251176.1.pdf']); emb=d.extract_image(172)['image']
 assert 172 in [a[0] for a in d[7].get_images()]
 aa={'PMC_journal_JPG':img(p['40880_2018_340_Fig5_HTML.jpg']),'PDF_xref172':img(BytesIO(emb))}
 mm={k:masks(x) for k,x in aa.items()}
 results=[]
 for i,e in enumerate(j):
  code={}
  for name,sizes,c in e['models']:
   counts=np.cumsum(sizes).tolist()[:3]
   primary=[near(mm['PDF_xref172'],ROCAX['PDF_xref172'][i],cum,e['n'],e['deaths'],c,r) for r,cum in enumerate(counts)]
   best=[z[0] for z in primary]
   reads=[b[1] for b in best]
   assert max(x[0] for x in best)<5., (i,name,best)
   basis={}
   for a in mm:
    ac=[]
    for r,(cum,dd) in enumerate(zip(counts,reads)):
     q=near(mm[a],ROCAX[a][i],cum,e['n'],e['deaths'],c,r)
     row=next(x for x in q if x[1]==dd)
     ac.append({'chosen_rank_deaths':dd,'predicted_vertex_xy':[rr(row[2],3),rr(row[3],3)],'nearest_color_px':rr(row[0],3),
                'next_three_candidate_d_and_residual':[[z[1],rr(z[0],3)] for z in q[:3]],'curve_color_sample':('green' if r in (0,2) else c)})
    assert max(y['nearest_color_px'] for y in ac)<5.
    basis[a]={'axis_x0_x1_y0_y1':ROCAX[a][i],'width_height':[aa[a].shape[1],aa[a].shape[0]],'vertices':ac}
   code[name]={'cum_patients_high_to_low':counts,'cum_deaths':reads,'deaths_by_stage_high_to_low':np.diff([0]+reads+[e['deaths']]).tolist(),
       'trapezoid_AUC':rr(auc(reads,counts,e['n'],e['deaths'])),'images':basis}
  results.append(code)
 return {'both_cohorts_order_Train_External':results,'formal_pdf_page':8,'xref':172,'embedded_sha256':sha(emb)}

def delong_pair(aggregate):
 # Multi-cell paired ranks, weighting repeated scores via cell counts only.
 old=np.array([r[0] for r in aggregate]);new=np.array([r[1] for r in aggregate])
 pos=np.array([r[2] for r in aggregate]);neg=np.array([r[3] for r in aggregate])
 def ker(v):
  return (v[:,None]>v[None,:]).astype(float)+.5*(v[:,None]==v[None,:])
 delta=ker(new)-ker(old)
 x=delta@neg/neg.sum();y=pos@delta/pos.sum()
 def var(z,w):
  nm=w.sum();m=w@z/nm
  return float(w@((z-m)**2)/(nm-1)/nm)
 diff=pos@x/pos.sum(); se=math.sqrt(var(x,pos)+var(y,neg))
 return float(diff),float(2*norm.sf(abs(diff)/se))
def scenarios(two,roc,reduced=False):
 out=[]
 for k,e in enumerate(two):
  sx=e['models'][0][1]; sy=e['models'][1][1]
  old=roc[k]['AJCC']['deaths_by_stage_high_to_low']; new=roc[k]['modified']['deaths_by_stage_high_to_low']
  t2,t3=sx[2],sx[1]; d2,d3=old[2],old[1]; hgroup=sy[1]; hd=new[1]
  pair=[]
  for a in ([22] if k==0 else ([38] if reduced else range(hgroup+1))):
   # a is the cross-tab total old T2 / revised t3. b is its event count.
   caps=[t2-a,a,t3-(hgroup-a),hgroup-a]
   if min(caps)<0:continue
   for b in range(min(a,hd,d2)+1):
    events=[d2-b,b,d3-hd+b,hd-b]
    if any(not 0<=d<=x for d,x in zip(events,caps)):continue
    z=[(0,0,old[3],sx[3]-old[3]),(3,3,old[0],sx[0]-old[0])]
    z += [(o,n,d,x-d) for (o,n),d,x in zip([(1,1),(1,2),(2,1),(2,2)],events,caps)]
    effect,p=delong_pair(z); pair.append((effect,p))
  out.append(dict(feasible_joint_aggregate_tables=len(pair),delta_auc=rr(pair[0][0]),p_min=rr(min(p for _,p in pair)),p_max=rr(max(p for _,p in pair))))
 return out

def wang(p):
 d=fitz.open(p['PMC5952481.1.pdf'])
 a,b=pdftext(d,2),pdftext(d,3)
 rows={
  'papillary':(20,1),'verrucous':(10,1),'warty':(23,6),'common_SCC':(122,71),'mixed':(7,4),
  'adenosquamous':(2,2),'sarcomatoid':(2,2),'basaloid':(12,9)}
 for label,(tot,positive) in rows.items():
  token=label.replace('_',' ')
  assert re.search(re.escape(token)+rf'.{{0,17}}\b{tot}\b\s*\([^()]+\)\s*{positive}\s*\(',b,re.I),(label,tot,positive)
 assert all(x in b for x in ['129 (65.2) 70 (54.3)','16 (8.1) 13 (81.3)','28.74','348.54'])
 assert '96 of the 177 patients' in a and re.search(r'(?:logistic|logis.tic) regression',a,re.I)
 low=[0,0]; mid=[0,0];high=[0,0]
 for group,names in [(low,('papillary','verrucous','warty')),(mid,('common_SCC','mixed')),(high,('adenosquamous','sarcomatoid','basaloid'))]:
  for k in names:
   group[0]+=rows[k][0];group[1]+=rows[k][1]
 matrix=[[k,n-k] for n,k in [low,mid,high]]
 printed=[[8,45],[70,59],[13,3]]
 return {'paper_indexed_total':198,'path_confirmed_positive':[96,177],
  'subtypes_n_positive':rows,'risk_groups_n_positive':{'low':low,'intermediate':mid,'high':high},
  'printed_risk_group_positives_total':91,'recomputed_group_positives_total':sum(x[0] for x in matrix),
  'intermediate_risk_pct':rr(100*mid[1]/mid[0]),
  'mid_pct_printed':54.3,'sums_pearson_printed':matrix_stats(printed),'sums_pearson_corrected':matrix_stats(matrix),
  'crude_high_v_low_risk_ratio':rr((13/16)/(8/53)),'crude_high_v_low_odds_ratio':rr((13/3)/(8/45)),
  'adjusted_logistic_labeled_HR':28.74,
  'controls_pN_by_age_clinical_T_hist_grade':[49+47,35+61,6+79+11,19+53+24]}

def li(p):
 j=tables(p['PMC6251176.1.xml']); d=fitz.open(p['PMC6251176.1.pdf'])
 assert len(j)==5
 t1,t2,t3,t4,t5=j
 tp={row[0]:row[1:] for row in t1 if len(row)==3}
 assert tp['Total']==['411','436']
 masks_23={'training_fig3a':{'T2a':93,'T2b':22,'T3a':85,'T3b':34},'external_fig3b':{'T2a':170,'T2b':38,'T3a':48,'T3b':28}}
 # The inset labels are a checked transcription of PMC JPEG and PDF Figure 3 (source objects below).
 trace=[]
 for k,ro in enumerate(masks_23.values()):
  trace.append(dict(fig3_T2=ro['T2a']+ro['T2b'],fig3_T3=ro['T3a']+ro['T3b'],fig3_revised_t2=ro['T2a']+ro['T3a'],fig3_revised_t3=ro['T2b']+ro['T3b'],
  table1_T2=n(tp['T2'][k]),table1_T3=n(tp['T3'][k]),tab1_t2=n(tp['t2'][k]),tab1_t3=n(tp['t3'][k])))
 assert trace[0]['fig3_T2']==trace[0]['table1_T2'] and trace[0]['fig3_T3']==trace[0]['table1_T3']
 assert trace[1]['fig3_T2']-trace[1]['table1_T2']==66 and trace[1]['table1_T3']-trace[1]['fig3_T3']==66
 c=[]
 for i in range(2):
  c.append({'n':int(tp['Total'][i]),'deaths':[92,77][i],'models':[
   ('AJCC',[n(tp[k][i]) for k in ['T4','T3','T2','≤ T1a']],'blue'),
   ('modified',[n(tp[k][i]) for k in ['t4','t3','t2','≤ t1']],'green')]})
 assert '92 patients in the training cohort died' in pdftext(d,4) and 'validation cohort died of penile' in pdftext(d,4)
 op=optical(p,c); o=op['both_cohorts_order_Train_External']
 for a,b0 in zip([a['AJCC']['trapezoid_AUC'] for a in o],[.691,.698]):assert round(a,3)==b0
 for a,b0 in zip([a['modified']['trapezoid_AUC'] for a in o],[.743,.765]):assert round(a,3)==b0
 original={r[0]:r[1:] for r in t5[2:]}
 paired=scenarios(c,o)
 stat={}
 for s in range(2,len(t3),3):
  z,a,b=t3[s:s+3]
  groups=[]
  for ix in (1,5):
   m=[[n(row[ix]),n(row[ix+1])] for row in [a,b]]
   groups.append(dict(counts=m,printed_chi2=float(z[ix+2]),printed_p=z[ix+3],printed_chi2_p_if_df1=rr(chi2.sf(float(z[ix+2]),1),16),**matrix_stats(m)))
  stat[z[0]]=groups
 grad=[
  (0.894,0.533,1.500,0.894), (1.359,1.029,1.796,0.031),
  (1.448,1.1161,1.805,0.001),(1.448,1.161,1.805,0.001)]
 wid=[]
 for hr,lo,hi,pp in grad:
  se=(math.log(hi)-math.log(lo))/(2*norm.ppf(.975))
  wid.append(dict(HR=hr,Lo=lo,Hi=hi,P=pp,geometric_midpoint=rr(math.sqrt(lo*hi)),p_log_wald=rr(2*norm.sf(abs(math.log(hr))/se))))
 xref={str(k):{'sha256':sha(d.extract_image(k)['image']),'dimensions':[d.extract_image(k)['width'],d.extract_image(k)['height']]} for k in (105,115,156,172)}
 return {'table1_full_clinical_T_N_counts':{x:tp[x] for x in ('Total','≤ T1a','T2','T3','T4','N0','N1','N2','N3','≤ t1','t2','t3','t4')},
  'table5_actual_data':original,'fig5_labeled_auc':{'training_AJCC_modified':[.691,.743],'external_AJCC_modified':[.686,.751]},
  'computed_roc':op,'paired_static_auc_delong':paired,'paired_external_if_T2b_only_has_n38':scenarios(c,o,True)[1],
  'table_vs_inset_counts':trace,'fig2_inset_counts':{'A':[178,56],'B':[192,42],'C':[211,23],'D':[218,66],'E':[250,54],'F':[201,83]},
  'fig2B_inset_heading':'Pathological grade','fig2B_caption_subject':'perineural invasion','ext_N3_pct_from_count':rr(100*32/436),'external_if_fig3_b_subgroups_fixed_and_table1_totals_apply':{'T2a':142-38,'T3a':142-28},
  'fig3_inset_counts':masks_23,'source_figures_pdf_xrefs':xref,'table3_tests':stat,'table4_log_wald_diagnostics':wid}

def soft(f):
 d={}
 for l in f.read_text().splitlines():
  if ' = ' in l:
   k,v=l.split(' = ',1); d.setdefault(k,[]).append(v)
 return d
def xu(p):
 d=fitz.open(p['PMC11804784.1.pdf']);xml=etree.parse(str(p['PMC11804784.1.xml']))
 link=[xmltext(r) for r in xml.xpath('//tr') if 'GSE196978' in xmltext(r)]
 assert len(link)==1 and 'RNA-seq' in link[0]
 assert any('PRJNA1193573' in xmltext(r) for r in xml.xpath('//tr'))
 a=xmltext(xml.find('.//abstract'));whole=xmltext(xml.find('.//body'))
 assert '6 metastatic lymph nodes, GSE196978' in a
 assert 'GSE196978 was used to validate' in whole
 g=soft(p['gse196978.soft']);st=soft(p['gse144239.soft'])
 assert len(g['!Series_sample_id'])==22 and 'GPL17586' in g['!Series_platform_id']
 cc=etree.parse(str(p['PMC9343588.1.xml']))
 assert any('16 PeCa compared to six histologically normal penile glans' in xmltext(x) for x in cc.xpath('//p'))
 a2=[soft(p[x]) for x in ['gsm4565823.soft','gsm4565826.soft']]
 assert all(a['!Sample_source_name_ch1']==['Skin'] and 'tissue: cSCC' in a['!Sample_characteristics_ch1'] for a in a2)
 assert len(set(tuple(a['!Sample_characteristics_ch1'][-1:]) for a in a2))==2
 c=etree.parse(str(p['PMC11246611.1.xml']))
 ct=xmltext(c.find('.//abstract'))
 assert '46,861 cells from six patients' in ct
 er=list(csv.DictReader(p['project-annotated.tsv'].open(newline=''),delimiter='\t'))
 by={}
 for row in er:
  m=re.search(r'(metastatic lymph node|penile cancer)\s*(\d+)',row['experiment_title'],re.I)
  assert m
  by.setdefault(m[1].lower(),set()).add(m[2])
 assert len(by)==2 and set(map(len,by.values()))=={6}
 libs=Counter(row['library_strategy'] for row in er)
 pr=dict(library_strategies=dict(libs),experiment_count=len(set(x['experiment_accession'] for x in er)),
  specimen_record_count=len(set(x['sample_accession'] for x in er)),run_count=len(set(x['run_accession'] for x in er)),
  matching_public_label_pair_count=len(set.intersection(*by.values())),counts_per_label={k:len(v) for k,v in by.items()})
 assert pr['run_count']==pr['experiment_count']==pr['specimen_record_count']==12 and pr['matching_public_label_pair_count']==6
 return {'article_GSE196978_labels':link,'PRJNA1193573_positive_control':pr,'external_microarray_platform':'GPL17586','external_microarray_n':len(g['!Series_sample_id']),
   'external_microarray_16_tumor_6_normal':[16,6],'external_spatial_GSE_n':len(st['!Series_sample_id']),'external_spatial_selected_n':2,'external_spatial_site':'Skin','external_spatial_distinct_public_donor_labels':2,
   'disclosed_reuse_2024_to_2025_scRNA':{'source_both_stages_people':6,'reanalysed_stage_IV_people':4,'source_all_cells':46861,'reanalysed_reported_cells':25712},
   'new_2025_bulk_pair_source_listed':'PRJNA1193573','new_2025_bulk_pairs_reported':6}

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--cache-dir',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--offline',action='store_true')
 args=ap.parse_args();args.cache_dir.mkdir(parents=True,exist_ok=True)
 with ThreadPoolExecutor(12) as e: p=dict(e.map(lambda x:fbytes(x,args.cache_dir,args.offline),json.loads(M.read_text())['sources']))
 out={'Li_CancerCommun':li(p),'Wang_AJA':wang(p),'Xu_iScience':xu(p)}
 args.out.write_text(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':main()
