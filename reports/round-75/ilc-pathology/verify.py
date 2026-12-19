#!/usr/bin/env python3
"""Reconstruct public aggregate pathology tables from pinned originals."""
import argparse, hashlib, json, re, subprocess
from pathlib import Path
from lxml import etree, html
from scipy.stats import chi2_contingency, fisher_exact

HERE=Path(__file__).resolve().parent
def txt(x): return ' '.join(''.join(x.itertext()).split())
def f(x):return round(float(x),12)
def page(c,n,p):return subprocess.run(['pdftotext','-layout','-f',str(p),'-l',str(p),str(c/n),'-'],capture_output=True,check=True).stdout.decode()
def xml(c,n):return etree.parse(str(c/n))
def table(x,ident):return [[txt(q) for q in r] for r in x.xpath(f'.//table-wrap[@id="{ident}"]/table/tbody/tr')]
def cells(x):return [int(re.match(r'^\d+',z).group()) for z in x]
def seq(s): return re.sub(r'\s+', '', s)
def chisq(t,cc=False):return f(chi2_contingency(t,correction=cc).pvalue)
def p2(t):
 return {'Pearson':chisq(t),'Yates':chisq(t,True),'Fisher_two_sided':f(fisher_exact(t).pvalue)}

def national(c):
 zfn='zhu2015-native.pdf'; lfn='PMC3178543.1.pdf'; yfn='PMC3835770.1.pdf'
 zp={i:page(c,zfn,i) for i in (1,2,3,4,5)}
 lp=page(c,lfn,4)
 six=r'(?<![\d,])((?:199|200)\d)\s+(\d+)\s+\(([\d.]+)\)\s+(\d+)\s+\(([\d.]+)\)\s+(\d+)\s+([\d,]+)\s*$'
 z={int(a): (int(b),float(d),int(e),float(g),int(h),int(i.replace(',',''))) for a,b,d,e,g,h,i in re.findall(six,zp[3],re.M)}
 assert list(z)==list(range(1999,2009))
 assert 'Zhou C, He JJ, Li J' in zp[5] and 'BMC Cancer 2011;11:364' in zp[5]
 assert '45,200 patients with breast' in zp[2] and 'seven hospitals' in zp[2] and 'detailed randomization' in zp[2]
 # The mother article resolves each annual total against seven site-specific
 # hospital counts (not incidence).
 li=xml(c,'PMC3178543.1.xml'); ll={}
 for row in table(li,'T1'):
  if not re.fullmatch(r'\d{4}',row[0]): continue
  yr=int(row[0]); site_parent=cells(row[1:15:2]);site_n=cells(row[2:15:2]);N,n=cells(row[-2:])
  assert sum(site_parent)==N and sum(site_n)==n
  assert re.search(r'(?m)^'+str(yr)+r'\s+.*\s+'+str(N)+r'\s+'+str(n)+r'\([\d.]+\)\s*$',lp)
  ll[yr]=(N,n)
 assert set(ll)==set(z)
 years=[]
 for yr,(ilc,ip,idc,dp,n,zn) in z.items():
  N,nm=ll[yr]; assert n==nm and zn==ll[4007-yr][0] and zn!=N
  assert round(100*ilc/n,1)==ip and round(100*idc/n,1)==dp
  years.append(dict(year=yr,ILC=ilc,IDC=idc,analysis_n=n,Zhu_Table1_visit_N=zn,Li_Table1_visit_N=N,
                    li_year_for_zhu_visit_N=4007-yr,printed_ILC_pct=ip,printed_IDC_pct=dp,
                    Zhu_analysis_per_printed_visit_pct=f(100*n/zn),Li_analysis_per_parent_visit_pct=f(100*n/N)))
 assert sum(t[0] for t in z.values())==135 and sum(t[2] for t in z.values())==3471
 assert sum(x[0] for x in ll.values())==45200 and sum(x[1] for x in ll.values())==4211
 assert len({v[0] for v in ll.values()})==10
 for t in ('2590','7512','45,200','2.9','Figure1'):
  assert t.replace(',','') in seq(page(c,yfn,3)).replace(',','')
 yx=xml(c,'PMC3835770.1.xml'); yp=' '.join(txt(p) for p in yx.xpath('.//body//p'))
 assert re.search(r'In 1999, 2,590 cases .{0,80}2008, this number had reached 7,512',yp),yp[yp.index('2,590')-20:yp.index('2,590')+140]
 co=xml(c,'PMC5652669.1.xml'); tb=table(co,'T1')
 totals=next(q for q in tb if q[0]=='Total')
 assert cells(totals[1:-2:2])==[v[4] for v in z.values()] and int(totals[-2])==4211
 assert re.search(r'2,?590|2590',lp)
 assert 'periodrangesfrom0.2%to4.2%' in seq(zp[2])
 hits=[(yr,f(100*r[0]/r[4])) for yr,r in z.items()]
 mn=min(hits,key=lambda t:t[1]);mx=max(hits,key=lambda t:t[1]);assert mn[0]==1999 and mx[0]==2001
 age_values=[float(x) for x in re.search(r'Mean±SD\s+([\d.]+)±[\d.]+\s+([\d.]+)±[\d.]+',zp[3]).groups()]
 assert age_values==[48.0,48.7] and re.search(r'median age of ILC was.{0,130}48\.0 years',zp[4],re.S) and 'median age of IDC (48.7 years)' in zp[4]
 t=zp[4].split('Molecular subtypes (110, 2748)',1)[1]
 rx=r'^\s*(Luminal A|Luminal B|HER[^\n]*?2 positive|Triple negative)\s+(\d+)\s+\([\d.]+\)[^0-9]*?(\d+)\s+\([\d.]+\)'
 q=re.findall(rx,t,re.M);assert len(q)==4,q
 ilc,idc=[list(map(int,k)) for k in zip(*[r[1:] for r in q])]
 assert ilc==[74,13,6,17] and idc==[1482,397,250,619]
 sub=[sum(ilc),sum(idc)];overall=[135,3471]
 assert 'P=0.048' in t and 'Chi‑square test' in zp[2] and '54.8% vs. 42.7%' in zp[3]
 allcats=[ilc,idc];tw=[row+[n-s] for row,n,s in zip(allcats,overall,sub)]
 one=lambda nn:[[v[0],n-v[0]] for v,n in zip(allcats,nn)]
 subsets={'entire_groups':overall,'classified_groups':sub}
 result={}
 for name,nn in subsets.items():
  result[name]={'n':nn,'Luminal_A_percent':[f(100*x[0]/n) for x,n in zip(allcats,nn)],'Luminal_A_vs_remainder':p2(one(nn))}
 result['Pearson_2x4_classified']=chisq(allcats);result['Pearson_2x5_explicit_unknown']=chisq(tw)
 result['table_4_subtypes_counts']=allcats
 result['Pearson_2x4_contributions']=[[f(x) for x in r] for r in ((chi2_contingency(allcats,correction=False).expected_freq-allcats)**2/chi2_contingency(allcats,correction=False).expected_freq)]
 assert round(result['Pearson_2x4_classified'],3)==.048 and result['entire_groups']['Luminal_A_vs_remainder']['Pearson']<.006
 controls={}
 for label,a,b,da,db in [('ER',78,1740,119,3017),('PR',77,1764,119,3017),('HER2',19,650,110,2760)]:
  assert re.search(r'(?m)^\s*Positive\s+'+str(a)+r'\s+\([\d.]+\)\s+'+str(b)+r'\s+\([\d.]+\)',zp[4])
  controls[label]=dict(n=[da,db],positives=[a,b],Pearson=chisq([[a,da-a],[b,db-b]]))
 return dict(year_rows=years,series_fingerprint={'same_year_analytic_count_rows':10,'same_year_visit_count_rows':0,'mirror_year_visit_count_rows':10,'mirror_year_formula':'4007-y','visit_N_total':45200,
      'analytical_n_total':4211,'Li_2008_over_1999':f(ll[2008][0]/ll[1999][0]),'Zhu_printed_2008_over_1999':f(z[2008][5]/z[1999][5]),'verification_sites':7,
      'shared_same_year_analytic_count_positive_controls':['Li 2011 Table 1','Li 2017 Table 1'],'third_report_visit_endpoint_positive_control':'Ye 2013 Fig 1 & Results'},
       Table1_ILC_range={'prose_percent':[0.2,4.2],'recomputed_percent':[mn[1],mx[1]],'range_years':[mn[0],mx[0]],'minimum_using_zhu_annual_visits':f(min(100*r[0]/r[-1] for r in z.values()))},
       Table4=result,Table4_Pearson_reported_nonsignificance_controls=controls,age_same_values_different_named_summaries=age_values)

def newer(c):
 x=xml(c,'PMC13835005.1.xml');t=table(x,'tbl1');m=table(x,'tbl2')
 checks={}
 for k in ['Axillary lymph node metastasis, N (%)','T, N (%)','ER, N (%)','PR, N (%)','HER2, N (%)','KI67, N (%)']:
  a=next(i for i,r in enumerate(t) if r[0]==k)
  b=next(i for i,r in enumerate(m) if r[0]==k)
  n=2 if k.startswith('Axillary') else 3
  z=[(v[0],cells(v[3:4]+v[7:8]),cells(w[3:4])[0]) for v,w in zip(t[a+1:a+1+n],m[b+1:b+1+n]) if v[0]==w[0]]
  assert len(z)==n
  assert all(sum(j)==k for _,j,k in z)
  checks[k]=z
 b=' '.join(txt(p) for p in x.xpath('.//body//p'))
 assert all(t in b for t in ('758 slides','743 patients','15 additional','115 patients'))
 return {'patients':743,'slides':758,'primary_ILC_patients':115,'matched_metastatic_slides':15,
         'ILC_two_centers_and_all_ILC_matched_columns':checks,'ILC_matched_patient_total':831}

def moments(groups, ddof=1):
 """Exact interval enclosure from decimal rounding (means +/-0.005,
 SDs +/-0.005). The between-group sum uses the pairwise identity."""
 import math
 from itertools import combinations
 n=sum(t[0] for t in groups); mean=sum(k*m for k,m,s in groups)/n;step=.005
 between=within=bl=bh=wl=wh=0.
 for k,m,s in groups:
  within+=(k-ddof)*s*s
  wl+=(k-ddof)*max(0,s-step)**2
  wh+=(k-ddof)*(s+step)**2
 for (k,m,s),(j,p,q) in combinations(groups,2):
  d=abs(m-p)
  between+=k*j*d*d/n
  bl+=k*j*max(0,d-2*step)**2/n
  bh+=k*j*(d+2*step)**2/n
 return dict(n=n,mean=f(mean),mean_interval=[f(mean-step),f(mean+step)],
        sd=f(math.sqrt((within+between)/(n-ddof))),sd_interval=[f(math.sqrt((wl+bl)/(n-ddof))),f(math.sqrt((wh+bh)/(n-ddof)))],
        within_sum_squares=f(within),between_sum_squares=f(between))

def domestic(c,d):
 from itertools import combinations
 from scipy import stats
 names=d['partitions'];groups=d['groups']; ix=[0,3,6,8,10,12,14]
 if 'pdf_filename' in d:
  pages={p:page(c,d['pdf_filename'],p) for p in d['pdf_physical_pages']}
  alltxt=seq(''.join(pages.values()))
  for k in ('6.35±2.59','7.15±3.61','102.35±16.35','136.35±21.35','81.67±13.05','119.31±19.49','119.45±19.86','124.35±19.35','139.35±24.65','5.02±1.94','5.12±1.83','2.70±1.05','5.03±2.34'):
   assert k in alltxt,k
  for table_no in (2,3):
   for n,row in d['Table'+str(table_no)+'_mean_sampleSD']:
    rx=str(n)+r'\s+'+r'\s*[a-d]{0,2}\s+'.join(re.escape(f'{m:.2f}±{s:.2f}') for m,s in row)
    assert re.search(rx,'\n'.join(pages.values())),rx
 def classify(x,k):
  a=[(name,[(n,v[k][0],v[k][1]) for n,v in x[ix[j]:ix[j+1]]]) for j,name in enumerate(names)]
  assert all(sum(r[0] for r in p)==d['declared_cohort_n'] for _,p in a)
  return a
 def separate(a,b,key):
  x,y=a[key],b[key]
  return x[1]<y[0] or y[1]<x[0]
 def rec(t):
  out={}
  for i,k in enumerate(d['measurements'+t]):
   g=classify(d['Table'+t+'_mean_sampleSD'],i); book=dict((x,moments(v)) for x,v in g)
   alts=dict((x,moments(v,0)) for x,v in g)
   pairs=list(combinations(names,2))
   out[k]={'samples':book,'rounding_disjoint_sd_pairs':[list((a,b)) for a,b in pairs if separate(book[a],book[b],'sd_interval')],
           'rounding_disjoint_mean_pairs':[list((a,b)) for a,b in pairs if separate(book[a],book[b],'mean_interval')],
           'population_denominator_sd_disjoint_pairs':[list((a,b)) for a,b in pairs if separate(alts[a],alts[b],'sd_interval')],
           'population_denominator_sds':{k:v['sd'] for k,v in alts.items()}}
  return out
 t1=d['Table1_counts_percent']; column_totals=d['Table1_declared_bin_totals']; counts=[]; percentages=[]; marginal=[]
 for i,k in enumerate(names):
  a=t1[ix[i]:ix[i+1]]
  for j,t in enumerate(d['measurements1']):
   nn=[sum(v[1][2*j+q][0] for v in a) for q in (0,1)]
   rr=[v[0] for v in a]
   if nn!=column_totals[2*j:2*j+2]:
    marginal.append(dict(grouping=k,measure=t,printed_counts_sum=nn,printed_column_totals=column_totals[2*j:2*j+2]))
   for name,(n,s) in zip(groups[i],a):
    tt=sum(s[2*j+q][0] for q in (0,1))
    if tt!=n: counts.append(dict(grouping=k,group=name,measure=t,header_n=n,counts_sum=tt,bins=[s[2*j+q][0] for q in (0,1)]))
    for q in (0,1):
     m,v=s[2*j+q];den=column_totals[2*j+q]; exp=100*m/den
     if abs(exp-v)>.00500001: percentages.append(dict(grouping=k,group=name,measure=t,bin=q,numerator=m,column_denominator=den,printed_percent=v,calculated_percent=f(exp)))
 a=classify(d['Table2_mean_sampleSD'],4)[0][1]; r2=rec('2');r3=rec('3')
 v=r2['SWE-Ratio']['samples'];q=r3['IMAX']['samples']
 assert separate(v['histology'],v['grade'],'sd_interval') and not separate(v['histology'],v['grade'],'mean_interval')
 assert separate(q['histology'],q['grade'],'sd_interval')
 assert sum(t[0] for t in a)==116 and len(counts)>=3 and len(marginal)>=2
 gen={}
 t3=stats.f.sf((v['histology']['between_sum_squares']/2)/(v['histology']['within_sum_squares']/113),2,113)
 for j in (0,2):
  n2,m2,s2=a[j];n1,m1,s1=a[1]
  gen[groups[0][j]]={'Welch':f(stats.ttest_ind_from_stats(m1,s1,n1,m2,s2,n2,equal_var=False).pvalue),
                    'pooled_variance_t':f(stats.ttest_ind_from_stats(m1,s1,n1,m2,s2,n2,equal_var=True).pvalue),
                    'Tukey_Kramer':f(stats.studentized_range.sf(abs(m1-m2)/((v['histology']['within_sum_squares']/113*(1/n1+1/n2)/2)**.5),3,113))}
 b=d['Table1_counts_percent']; hc=b[12:14]
 assert [x[1][9] for x in hc]==[[18,16.47],[50,73.53]]
 return {'Tables2_3_partition_moments':{'Table2':r2,'Table3':r3},
      'Table1_row_total_disagreements':counts,'Table1_col_total_disagreements':marginal,
      'Table1_percent_mismatches_using_column_margins':percentages,
      'Table1_selected_prose_v_cells':{'ER_positive_spiculation_pct_printed_text_vs_Table1':[16.42,14.93],
        'HER2_high_blood_supply_pct_printed_text_vs_recomputed':[16.47,100*18/68],
        'histology_spiculation_per_group':[f(100*b[k][1][0][0]/b[k][0]) for k in (0,1,2)],
        'ER_negative_grade_count_confirmed_n':b[8][0]},
      'SWE_hypothesis_distinction':{'3_group_ordinary_ANOVA':f(t3),'ILC_pairwise_models_unadjusted_except_Tukey':gen}}

def parse_zhang(c,d):
 a=html.parse(str(c/'zhang-publisher.html'),parser=html.HTMLParser(encoding='utf-8'))
 expected=['边缘毛刺征','SWE-Ratio','TTP（s）']
 for i,token in enumerate(expected,1):
  read=[]
  for t in a.xpath('//table[contains(@class,"mag-abstract-t_Body")]'):
   rr=[[txt(x) for x in q.xpath('./td|./th')] for q in t.xpath('.//tr')]
   if not rr or token not in rr[0] or sum(r[1].isdigit() for r in rr if len(r)>1)!=14:continue
   mm=[]; groups=[]
   def par(z):return re.match(r'^(\d+)（([\d.]+)）$',z).groups()
   def val(z):return re.match(r'^([\d.]+)±([\d.]+)(?:[a-d]+)?$',z).groups()
   for row in rr:
    if len(row)>1 and row[1].isdigit():
     groups.append(row[0])
     mm.append([int(row[1]),[[int(m),float(p)] for m,p in map(par,row[2:])] if i==1 else [list(map(float,val(z))) for z in row[2:]]])
   if i==1:
    assert [int(re.search(r'（(\d+)例）',s)[1]) for s in rr[1]]==d['Table1_declared_bin_totals']
   assert groups[:6]==['浸润性导管癌','浸润性小叶癌','其他','1级','2级','3级']
   read.append(mm)
  assert read and all(r==d[['Table1_counts_percent','Table2_mean_sampleSD','Table3_mean_sampleSD'][i-1]] for r in read),(i,len(read))
 tt=re.sub(r'\s+','',' '.join(a.xpath('//p//text()')))
 assert all(v in tt for v in ('16.42%','73.53%vs16.47%','116例浸润性乳腺癌患者','6.35±2.59')),[(s,s in tt) for s in ('16.42%','73.53%vs16.47%','116例浸润性乳腺癌患者','6.35±2.59')]

def raw_hash(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('ilc-cache'));p.add_argument('--offline',action='store_true');p.add_argument('--out',type=Path,default=Path('results.json'));a=p.parse_args()
 d=json.loads((HERE/'sources.json').read_text())
 a.cache.mkdir(parents=True,exist_ok=True)
 for s in d['sources']:
  x=a.cache/s['file']
  if not x.is_file() and not a.offline:
   subprocess.run(['curl','-fLsS','--max-time','240','--retry','2','-A','Mozilla/5.0',s['download'],'-o',str(x)],check=True)
  assert x.is_file(),x
  if 'raw_sha256' in s:assert raw_hash(x)==s['raw_sha256'],x
 t=d['zhang_2021_publisher_aggregates'];parse_zhang(a.cache,t)
 j={'round':75,'zhang_2021_domestic':domestic(a.cache,t),'zhu_2015_national':national(a.cache),'later_explicit_patient_vs_slide_controls':newer(a.cache)}
 a.out.write_text(json.dumps(j,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':main()
