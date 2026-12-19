#!/usr/bin/env python3
"""Read the original UTUC PDF panels, reconstruct cohort bounds, and audit paired CD47."""
import argparse, collections, gzip, hashlib, io, itertools, json, math, re, statistics as st, subprocess, tarfile, unicodedata
from pathlib import Path
from lxml import etree
H=Path(__file__).resolve().parent
def tx(x):return ' '.join(''.join(x.itertext()).split())
def norm(x):return unicodedata.normalize('NFKC',x).replace('–','-').replace('−','-').replace('􀆰','.')
def compact(x):return re.sub(r'\s+','',norm(x))
def src(c,f):return etree.parse(str(c/f))
def dp(c,f,n):return compact(subprocess.run(['pdftotext','-raw','-f',str(n),'-l',str(n),str(c/f),'-'],capture_output=True,check=True).stdout.decode())
def sha(x):return hashlib.sha256(x).hexdigest()
def fr(a):return round(float(a),12)
def raw_fig(c):
 import fitz
 from PIL import Image
 d=fitz.open(c/'chen21.pdf')
 assert 8 in {r[0] for r in d[3].get_images(full=True)} and 5 in {r[0] for r in d[2].get_images(full=True)}
 f=d.extract_image(8)['image'];g=d.extract_image(5)['image']
 im=Image.open(io.BytesIO(f)).convert('RGB')
 assert im.size==(3970,727)
 coords=[(x,479,x+246,540) for x in (264,1260,2264,3264)]
 rr=[]
 for p in coords:
  z=im.crop(p).convert('L').resize((492,122),Image.Resampling.BICUBIC)
  b=io.BytesIO();z.save(b,format='PNG')
  o=subprocess.run(['tesseract','stdin','stdout','-l','eng','--psm','7'],input=b.getvalue(),capture_output=True,check=True)
  v=re.findall(r'0\.\d{3}',o.stdout.decode())
  assert len(v)==1,(p,o.stdout.decode())
  rr.append(v[0])
 assert rr==['0.810','0.021','0.332','0.960'],rr
 return {'image_page4_xref8_sha256':sha(f),'source_pixel_dimension_wh':list(im.size),'ocr_roi_xyxy':coords,
         'image_p_in_panel_order_a_to_d':rr,'figures1_2_page3_xref5_sha256':sha(g)}
def waldp(hr,lo,hi):
 se=math.log(hi/lo)/(2*1.959963984540054)
 return {'HR':hr,'CI':[lo,hi],'Wald_p_from_printed_rounded_CI_width':fr(math.erfc(abs(math.log(hr))/se/math.sqrt(2))),'log_HR_SE':fr(se)}
def rec_count_candidates(percent,n):
 return [i for i in range(n+1) if percent-.05<=100*i/n<percent+.05]
def chen(c,skip_ocr):
 q=[None]+[dp(c,'chen21.pdf',n) for n in range(1,5)]
 for page,cue in [(1,'P=0.074、0.69、0.75'),(2,'肾盂癌组104例,输尿管癌组95例。中位随访时间为32个月。复发或转移53例,死亡36例'),
                 (2,'53例(26.6%)出现疾病复发。平均复发13.3个月,术后1年复发率为56.6%'),
                 (2,'期患者死亡5例(7.2%),pT2期患者死亡13例(18.6%)、T3+T4期患者死亡19例(31.7%)'),
                 (2,'根治术后1年内18.9%的患者出现肿瘤特异性死亡')]:
  assert cue in q[page],(page,cue)
 for cue in ('Ta+Tis+T140(38.5)29(30.5)','T225(24.0)45(47.4)','T333(31.7)17(17.9)','T46(5.8)4(4.2)',
             '腔镜82(78.8)76(75.4)开放22(21.2)19(19.6)','是44(42.3)38(40.0)否60(57.7)57(60.0)','高级别vs.低级别,HR=0.330'):
  assert cue in q[2],cue
 assert '高级别vs.低级别,HR=0.416' in q[3] or ('高级别vs.低级别,HR=0.416' in ''.join(q[1:]))
 assert '肾盂癌RFS无统计学意义(P=0.960);d:是否行输尿管镜活检对输尿管癌RFS无统计学意义(P=0.332)' in q[4]
 assert '肾盂癌CSS无统计学意义(P=0.810);b:是否行输尿管镜活检对输尿管癌CSS有统计学意义(P=0.021)' in q[4]
 t2=[(1.486,.863,2.559,.149,.074),(1.375,.719,2.628,.335,.69),(1.289,.731,2.273,.381,.75)]
 for hh,ll,uu,pp,pa in t2:
  assert f'{hh:.3f}{ll:.3f}~{uu:.3f}{pp:.3f}' in q[3]
 a=[dict(waldp(hr,lo,hi),printed_Table2_P=p,abstract_P=ab) for hr,lo,hi,p,ab in t2]
 d={'abstract_primary_site_Cox':dict(zip(('RFS','CSS','OS'),a)),
    'Figure3_caption_p':{'a_CSS_renal_pelvis':'0.810','b_CSS_ureter':'0.021','c_RFS_renal_pelvis':'0.960','d_RFS_ureter':'0.332'},
    'cohort':{'n':199,'renal_pelvis':104,'ureter':95,'recurrence':53,'overall_deaths':36,'reported_median_followup_mo':32,
      'CSS_reported_stage_deaths':[5,13,19],'stage_death_sum':37,'stage_cp_both_sites':[69,70,60],
      'stage_reported_percent':[7.2,18.6,31.7],'stage_percent_from_printed_partitions':[round(100*d/n,1) for d,n in zip((5,13,19),(69,70,60))]},
    'one_year_printed_percent':{'recur':56.6,'cancer_death':18.9},
    'integer_count_for_displayed_recur_pct_if_n199':rec_count_candidates(56.6,199),
    'integer_count_for_displayed_recur_pct_if_n53':rec_count_candidates(56.6,53),
    'integer_count_for_displayed_cancer_specific_death_pct_if_n37':rec_count_candidates(18.9,37),
    'KM_12mo_conditional_max_event_rate_percent':{'median_followup_is_first_RFS_stop_clock':fr(100*53/153),
       'median_general_and_year_1_recurrence_is_ascertained_for_at_least_100_initial_patients':53.},
    'surgery_display':{'ureter_n':95,'lap_count':76,'lap_display_pct':75.4,'lap_count_pct':80.,
      'open_count':19,'open_display_pct':19.6,'open_count_pct':20.},
    'grade_contrast_text_as_published':{'uses_high_vs_low':True,'CSS_HR':.330,'OS_HR':.416}}
 if not skip_ocr:
  im=raw_fig(c)
  im['matches_caption_in_a_b_c_d']=[x==y for x,y in zip(im['image_p_in_panel_order_a_to_d'],d['Figure3_caption_p'].values())]
  assert im['matches_caption_in_a_b_c_d']==[True,True,False,False]
  d['Figure3_native']=im
 return d

def signedrank(d):
 d=[j for j in d if abs(j)>1e-12]
 sort=sorted((abs(v),v) for v in d);rank=[]
 for val,g in itertools.groupby(enumerate(sort,1),key=lambda z:round(z[1][0],11)):
  z=list(g);r=sum(x[0] for x in z)/len(z);rank.extend((r,b[1]) for i,b in z)
 total=sum(r for r,_ in rank);pos=sum(r for r,v in rank if v>0)
 L=tuple(r for r,_ in rank)
 end=sum(1 for v in itertools.product([False,True],repeat=len(L)) if abs(sum(r for r,m in zip(L,v) if m)-total/2)>=abs(pos-total/2)-1e-12)
 return dict(two_sided_exact=fr(end/(2**len(L))),absdiff_rank_sum=fr(min(pos,total-pos)),permutations=2**len(L),nonzero_pairs=len(L))
def geo(c,n):
 t=(c/(n+'-series.soft')).read_text(encoding='utf-8')
 g=[k for k in t.splitlines() if k.startswith('!Series_sample_id =')]
 return t,len(set(g))
def fitcc(c):
 p=src(c,'cd47.xml');wu=src(c,'wu14.xml');kim=src(c,'kim20.xml')
 z=[tx(x) for x in p.xpath('//fig[@id="f1"]/caption')]
 assert len(z)==1 and all(k in z[0] for k in ('90','10','1.43','Wilcoxon rank-sum'))
 s=tx(wu.xpath('//body')[0]);k=tx(kim.xpath('//body')[0])
 assert all(v in s for v in ('GSE47702','TPM','matched normal','tissues from renal pelvis')) and '80 of the 119 UTUC tumors' in k and 'RSEM' in k
 ta,na=geo(c,'GSE47702');tb,nb=geo(c,'GSE134292')
 assert na==20 and nb==80 and 'matched normal tissues in 10 patients' in ta and '80 samples of RNA-Seq' in tb
 with gzip.open(c/'GSE47702-matrix.txt.gz','rt',encoding='utf-8') as m:
  bio=next(line.rstrip().split('\t')[1:] for line in m if line.startswith('!Sample_source_name_ch1\t'))
 assert len(bio)==20 and set(bio)=={'"renal pelvis"'}
 G={}
 with tarfile.open(c/'GSE47702_RAW.tar') as tf:
  for f in tf.getmembers():
   match=re.fullmatch(r'GSM\d+_(K\d+)(CA|NA)\.GeneExpression\.txt\.gz',Path(f.name).name)
   assert match,f.name
   got=[]
   with gzip.open(tf.extractfile(f),'rt',encoding='utf-8',errors='replace') as g:
    assert g.readline().split('\t')[:4]==['Gene','GeneExpression','TPM','Symbol']
    for line in g:
     q=line.split('\t',4)
     if len(q)>=4 and q[3]=='CD47':
      assert q[0]=='961'
      got.append(float(q[2]))
   assert len(got)==1,match[2]
   G.setdefault(match[1],{})[match[2]]=got[0]
 assert len(G)==10 and all(len(x)==2 for x in G.values())
 ca,na=map(list,zip(*[(v['CA'],v['NA']) for v in G.values()]))
 a,b=(signedrank([x-y for x,y in zip(ca,na)]),signedrank([math.log2(x+.5)-math.log2(y+.5) for x,y in zip(ca,na)]))
 with gzip.open(c/'GSE134292_norm.tsv.gz','rt') as g:
  header=g.readline().strip('\n').split('\t')[1:];assert len(header)==80 and len(set(header))==80
  vl=next(r for r in g if r.startswith('ENSG00000196776_CD47\t')).split('\t')[1:]
 assert len(vl)==80
 positive=sum(a>b for a,b in zip(ca,na))
 assert positive==9 and a['two_sided_exact']==.083984375 and b['two_sided_exact']==.037109375
 return {'published_Figure1B':{'tumor':90,'normal':10,'abs_log2FC':1.43,'P':'<0.001','caption_test':'unpaired rank-sum'},
   'source_strata':{'GSE47702':{'paired_patients':10,'tumor':10,'normal':10,'tissue_location':'renal pelvis for all 20 libraries','assay':'DGE tag TPM'},
                    'GSE134292':{'human_tumor':80,'normal':0,'published_normalized_matrix_columns':80,'assay':'RNA-seq RSEM normalized read table'}},
   'GSE47702_CD47':{'tissue_medians_TPM':[st.median(ca),st.median(na)],'rises_in_tumor':positive,'matched_n':10,
     'raw_TPM_signed_rank':a,'log2_TPM_plus_0.5_signed_rank':b,'mean_matched_log2_TPM_plus_0.5_difference':fr(st.mean(math.log2(x+.5)-math.log2(y+.5) for x,y in zip(ca,na))),
     'exact_sign_test_p':fr(2*(math.comb(10,9)+math.comb(10,10))/2**10),'absolute_min_standard_exact_two_sided_sign_flip_p':2/2**10}}

def optic(c):
 p=src(c,'cd47.xml')
 a=next(tx(r) for r in p.xpath('//body//p') if '2.94-fold increase' in tx(r))
 assert all(q in a for q in ('14.15 and 14.38','44.08 and 15.31'))
 data=p.xpath('//table-wrap[@id="T2"]//tbody/tr')
 rows=[list(map(tx,t.xpath('./td')))[-2:] for t in data]
 defs=[tuple(map(float,x.split('/')))+(float(y),) for x,y in rows]
 assert len(defs)==12 and all(t>b and abs(t/b-tbr)<.0051 for t,b,tbr in defs)
 assert defs[0]==(44.08,15.31,2.88) and len({m for m in defs if m[0]>m[1]})==12
 p1=dp(c,'cd47.pdf',5)
 assert all(k in p1 for k in ('2.94-fold','44.08','15.31')) or all(k in dp(c,'cd47.pdf',6) for k in ('2.94-fold','44.08','15.31'))
 return {'as_published_text_fold':2.94,'tumor_MFI':44.08,'paired_background_MFI':15.31,'paired_table2_fold':2.88,
         'same_numeric_tumor_background_ratio':fr(44.08/15.31),
         'ratio_interval_over_printed_rounding':[fr((44.08-.005)/(15.31+.005)),fr((44.08+.005)/(15.31-.005))],
         'same_lesion_IgG_control_MFI':14.15,'ratio_using_same_lesion_IgG_control':fr(44.08/14.15),
         'paired_table2_direction_positive':12,'paired_table2_total':len(defs),
         'two_sided_exact_sign_control_in_table2':2/2**12}

def sourcecontrol(c):
 x=src(c,'ijbs25.xml');a=src(c,'liang22.xml')
 p=tx(x.xpath('//body')[0]);q=tx(a.xpath('//body')[0])
 assert all(k in p for k in ('eight UCB and ten UTUC cases','136,687 cells','four UCB tissues'))
 assert all(k in q for k in ('12 primary tumors and a paired tumor thrombus','12 UTUC patients'))
 r=subprocess.run(['pdftotext','-layout','-f','11','-l','12',str(c/'ijbs25-s1.pdf'),'-'],check=True,capture_output=True).stdout.decode()
 d=collections.defaultdict(list)
 for line in r.splitlines():
  z=re.match(r'\s*(UTUC|UCB|UN|BN)\d+\s+.*?\s(\d{4,5})\s*$',line)
  if z:d[z[1]].append(int(z[2]))
 tabs={k:[len(v),sum(v)] for k,v in d.items()}
 assert tabs=={'UCB':[8,56497],'UTUC':[10,45946],'BN':[3,21326],'UN':[2,12918]},tabs
 return {'post_QC_cells_and_sample_counts':tabs,'total_specimens':sum(a[0] for a in tabs.values()),'total_cells':sum(a[1] for a in tabs.values()),
   'primary_Liang_2022_original_cohort':{'unique_patients':12,'primary_tumors':12,'paired_tumor_thrombus':1}}
def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--cache',type=Path,default=Path('.utuc-cache'));p.add_argument('--offline',action='store_true')
 p.add_argument('--out',type=Path);p.add_argument('--skip-ocr',action='store_true')
 a=p.parse_args();c=a.cache;c.mkdir(exist_ok=True,parents=True)
 for r in json.loads((H/'sources.json').read_text())['sources']:
  f=c/r['file']
  if not f.is_file():
   if a.offline:raise FileNotFoundError(f)
   d=f.with_name(f.name+'.download')
   subprocess.run(['curl','-fLsS','--retry','2','--max-time','120',r['download'],'-o',str(d)],check=True)
   d.replace(f)
  if r['fixed'] and sha(f.read_bytes())!=r['sha256']:raise ValueError(f'Unmatched original file: {f}')
 out={'Chen_2021_domestic_199':chen(c,a.skip_ocr),'Yan_2022_CD47_provenance':fitcc(c),'Yan_2022_optical_figure3A':optic(c),'original_atlas_positive_control':sourcecontrol(c)}
 v=json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2)+'\n'
 if a.out:a.out.write_text(v)
 else:print(v,end='')
if __name__=='__main__':main()
