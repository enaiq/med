#!/usr/bin/env python3
"""Public source figures and ONB aggregate audit. Patient identifiers are never emitted."""
import argparse,collections,hashlib,io,json,re,urllib.request
from pathlib import Path
import fitz,numpy as np,openpyxl
from lxml import etree,html
from PIL import Image
from scipy.stats import chi2,ttest_ind,ttest_rel,wilcoxon
BASE=Path(__file__).resolve().parent
def sha(b):return hashlib.sha256(b).hexdigest()
def norm(t):return ' '.join(t.replace(chr(173),'').split())
def hd(b):return html.fromstring(b,parser=html.HTMLParser(encoding='utf-8'))
def component(s,b):
 d=hd(b)
 if s=='yang.html':
  return '\n'.join(norm(p.text_content()) for p in d.xpath('//article//p') if any(k in p.text_content() for k in ('MVD levels among Hyams','10,873','OM-2','S8. Gene list','11,348'))).encode()
 if s=='omix.html':
  return '\n'.join(norm(t.xpath('string()')) for t in d.xpath('//table') if 'treatment-naive ONBs' in t.xpath('string()') or 'ONB-scRNA-Counts.zip' in t.xpath('string()')).encode()
 if s=='cma25.html':
  n=re.search(r'xmlData:("(?:\\.|[^"\\])*")',''.join(d.xpath('//script[contains(text(),"xmlData:")]/text()')))
  q=etree.fromstring(json.loads(n[1]).encode(),parser=etree.XMLParser(resolve_entities=False,load_dtd=False,no_network=True))
  return norm(''.join(q.xpath('//table-wrap[@id="T1"]')[0].itertext())).encode()
 return b
def get(cache,s,offline):
 p=cache/s['file']
 if not p.exists():
  if offline: raise FileNotFoundError(p)
  rq=urllib.request.Request(s['url'],headers={'User-Agent':'Mozilla/5.0 public oncology citation reproducibility audit'})
  with urllib.request.urlopen(rq,timeout=65) as h: b=h.read()
  cache.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
 b=p.read_bytes()
 if sha(b)!=s['sha256'] and (not s.get('content_sha256') or sha(component(s['file'],b))!=s['content_sha256']):
  raise ValueError('Source digest changed: '+s['file'])
 return b
def caps(b):
 d=fitz.open(stream=b,filetype='pdf')
 return d,[norm(p.get_text()) for p in d]
def pixels(raw):
 d,t=caps(raw['ent19.pdf'])
 art=d.extract_image(5)['image'];img=np.asarray(Image.open(io.BytesIO(art)).convert('L'))
 assert img.shape==(1729,3970)
 assert d[2].get_images(full=True)[0][0]==5 and d[3].get_images(full=True)[0][0]==8
 txt=t[2].replace(' ','')
 assert all(x in txt for x in ('6例复发','11例', '12.5%', '33.3%', '60.0%','87.5%','16.7%','18.2%'))
 # Trace each filled bar rather than its vertical whiskers. The several-pixel
 # upper stroke is measured outside the dark line and restored at 4 px.
 def read_bar(x,yt,y0,h):
  q=img[yt:y0,x-3:x+4];m=np.count_nonzero(q==178,axis=1)>=5
  ix=np.where(np.r_[False,m,False][1:]!=np.r_[False,m,False][:-1])[0]
  aa,bb=next((int(a+yt),int(b+yt)) for a,b in list(zip(ix[::2],ix[1::2]))[::-1] if b-a>10 and y0-(b+yt)<15)
  return [x,aa,bb,round(h*(y0-aa+4)/(y0-yt),5)]
 scope=[('Fig1a_Kadish_recurrence',[429,724,1043],29,665,80,[11,12,8]),('Fig1b_Kadish_metastasis',[1768,2084,2446],32,668,150,[11,12,8]),('Fig1c_Hyams_recurrence',[3098,3340,3573,3814],28,665,150,[3,8,9,11])]
 o={}
 for label,xs,yt,y0,h,den in scope:
  bars=[read_bar(x,yt,y0,h) for x in xs]
  sols=[[(k,n) for n in range(1,m+1) for k in range(n+1) if abs(100*k/n-b[3])<=.65] for b,m in zip(bars,den)]
  implied=[next(k for k in range(n+1) if (k,n) in ss) for ss,n in zip(sols,den)]
  o[label]={'ticks_raw_y':[yt,y0],'top_tick_percent':h,'bars_x_topfill_bottom_excluded_y_percent':bars,'table_denominators':den,'implied_events':implied,'implied_total':sum(implied),'minimum_under_smaller_denominators':sum(min(k for k,n in ss) for ss in sols)}
 assert [x['implied_total'] for x in o.values()]==[6,11,9]
 assert o['Fig1c_Hyams_recurrence']['minimum_under_smaller_denominators']==7
 return {'Fig1_xref':5,'Fig1_decoded_source_sha256':sha(art),'Fig1_wh_px':[3970,1729],'Fig2_xref':8,'Fig2_decoded_source_sha256':sha(d.extract_image(8)['image']),'overall_recurrences':6,'overall_metastases':11,'text_Hyams_II_III_IV_recurrence_percentage':[12.5,33.3,60.0],
         'grade_IV_table_denominator':11,'grade_IV_events_compatible_with_text_60_percent': [k for k in range(12) if abs(100*k/11-60)<.05],
         'percent_readout_tolerance':.65,'regions':o}
def xls(b,s):return list(openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)[s].values)
def key(a):return re.sub(r'\W','',str(a).strip()).casefold()
def logrank(R,endpoint=3):
 cats='BMN';g={c:[(int(a[2*endpoint+2]),int(a[2*endpoint+1])) for a in R if a[0]==c] for c in cats}
 L=np.zeros(3);V=np.zeros((3,3));surv=np.ones(3);steps=[]
 for t in sorted({t for v in g.values() for t,d in v if d}):
  n=np.array([sum(x>=t for x,d in g[c]) for c in cats],float)
  d=np.array([sum(x==t and d for x,d in g[c]) for c in cats],float)
  z=n.sum();p=n/z;L+=d-d.sum()*p
  if z>1:V+=d.sum()*(z-d.sum())/(z-1)*(np.diag(p)-np.outer(p,p))
  surv-=np.divide(surv*d,n,out=np.zeros(3),where=n!=0)
  steps.append([t,*map(lambda x:round(float(x),7),surv)])
 p=chi2.sf(L[:-1]@np.linalg.pinv(V[:-1,:-1])@L[:-1],2)
 return {'group_prefix_order':list(cats),'risk_table_0_10_20_30_40':[[sum(t>=i for t,d in g[c]) for i in (0,10,20,30,40)] for c in cats],'standard_logrank_P':round(float(p),10),'KM_DFS_event_step_month_B_M_N':steps,'number_of_DFS_events':sum(d for v in g.values() for t,d in v)}
def nature(raw):
 s=xls(raw['yang-s3.xlsx'],'sheet1')
 a=xls(raw['yang-s2.xlsx'],'Table S1')
 assert s[0]==('No.','Patient ID','NBM','Survival','OS','Recurrence','RFS','Metastasis','MFS','Disease_free','DFS')
 assert a[1][16].startswith('Subtype classificaton using IHC') and a[1][17]=='Survival status'
 ss=[x for x in s[1:] if type(x[0]) is int]
 aa=[x for x in a[2:] if type(x[0]) is int]
 g={'Basal':'B','Neural':'N','Mesenchymal':'M'}
 assert len(aa)==35
 A={key(x[1]):x for x in aa}
 T={key(x[1]):x for x in aa if x[17]!='-' and x[16] in g}
 cnt=collections.Counter(key(x[1]) for x in ss);missing=T.keys()-cnt.keys()
 assert len(ss)==29 and len(cnt)==28 and len(T)==29 and len(missing)==1
 assert sorted(cnt.values())==[1]*27+[2]
 M=next(iter(missing))
 unr=[x for x in ss if tuple(x[3:])!=tuple(T[key(x[1])][17:25])]
 duplicate_mismatch=next(x for x in unr if cnt[key(x[1])]==2)
 assert [k for k,t in T.items() if tuple(t[17:25])==tuple(duplicate_mismatch[3:])]==[M]
 assert g[T[M][16]]==duplicate_mismatch[2]=='M' and g[T[key(duplicate_mismatch[1])][16]]=='B'
 switch=next(x for x in unr if cnt[key(x[1])]==1)
 origin=T[key(switch[1])]
 assert g[origin[16]]=='N' and switch[2]=='M'
 assert tuple(switch[3:][1::2])==tuple(origin[17:25][1::2])
 dif=[i+1 for i,(a,b) in enumerate(zip(switch[3:],origin[17:25])) if a!=b]
 assert dif==[3,5,7] and tuple(switch[3:][::2])==(0,0,0,0) and tuple(origin[17:25][::2])==(0,1,1,1)
 public=[(x[2],)+tuple(x[3:]) for x in ss]
 base=[(g[x[16]],)+tuple(x[17:25]) for x in T.values()]
 alt=base+[(switch[2],)+tuple(switch[3:])]
 assert len(alt)==30
 fit=logrank(alt)
 published=[[10,2,0,0,0],[5,5,3,3,1],[15,11,5,2,0]]
 assert fit['risk_table_0_10_20_30_40']==published
 assert f"{fit['standard_logrank_P']:.3f}"=="0.024"
 fig=np.asarray(Image.open(io.BytesIO(raw['yang-f3.png'])).convert('RGB'),dtype=np.int16)
 assert fig.shape==(2697,2048,3)
 blue=[]
 for x0,x1 in [(1572,1603),(1652,1714),(1769,1843)]:
  q=fig[1997:2173,x0:x1]
  m=(q[:,:,2]-q[:,:,0]>20)&(q[:,:,2]-q[:,:,1]>12)&(q[:,:,0]<130)
  y=int(m.sum(axis=1).argmax()+1997)
  blue.append({'x_window':[x0,x1],'peak_blue_y':y,'percent_by_axis':round(100*(2207-y)/(2207-1992),4)})
 assert [i['peak_blue_y'] for i in blue]==[2006,2031,2089]
 assert abs(blue[2]['percent_by_axis']-54.4444)<1.0
 # Detect vertical parts of the green censoring marks above the flat 100% line.
 q=fig[1985:1992,1410:1950]
 m=(q[:,:,1]-q[:,:,0]>45)&(q[:,:,2]-q[:,:,0]>45)&(q[:,:,1]>65)
 on=m.sum(axis=0)>=3
 cuts=np.where(np.r_[False,on,False][1:]!=np.r_[False,on,False][:-1])[0]
 green=[{"x_center":round(float((l+r-1)/2+1410),3),
         "x_month_by_axis":round(float((l+r-1)/2+1410-1407)*(40/(1931-1407)),5)}
        for l,r in zip(cuts[::2],cuts[1::2])]
 assert [round(k["x_month_by_axis"]) for k in green]==[17,19,33,39]
 base_m=sorted(x[8] for x in base if x[0]=='M' and not x[7])
 source_m=sorted(x[8] for x in public if x[0]=='M' and not x[7])
 assert base_m==[19,33,39,43] and source_m==[14,19,33,39,43]
 censor_img=base+[('M',0,17,0,17,0,17,0,17)]
 fit_img=logrank(censor_img)
 assert fit_img==fit
 f9e=xls(raw['yang-s6.xlsx'],'Extended_data_9e_Source_file')
 f9f=xls(raw['yang-s6.xlsx'],'Extended_data_9f_Source_file')
 tt={key(x[2]):x[3] for x in f9e[1:] if x[-1]=='T' and isinstance(x[3],(float,int))}
 pp={key(x[2]):x[3] for x in f9e[1:] if x[-1]=='P' and isinstance(x[3],(float,int))}
 bf={key(x[2]):x[3] for x in f9f[1:] if x[-1]=='T' and isinstance(x[3],(float,int))}
 pair=sorted(tt.keys()&pp.keys())
 assert len(pair)==13 and len(tt)==24 and len(pp)==15 and bf==tt
 xx=[tt[k] for k in pair];yy=[pp[k] for k in pair]
 med={'T_n':len(tt),'P_n':len(pp),'paired_ID_n':len(pair),'total_unique_ID_n':len(tt.keys()|pp.keys()),'same_tumor_measures_reused_in_9f':len(bf),
      'two_independent_equal_var_t_P':round(float(ttest_ind(list(tt.values()),list(pp.values())).pvalue),10),'two_independent_Welch_P':round(float(ttest_ind(list(tt.values()),list(pp.values()),equal_var=False).pvalue),10),
      'paired_t_P':round(float(ttest_rel(xx,yy).pvalue),10),'paired_Wilcoxon_P':round(float(wilcoxon(xx,yy).pvalue),10),'mean_paired_difference_T_minus_P':round(float(np.mean(np.array(xx)-yy)),7)}
 return {'Figure3f_published_P':.024,'Figure3f_published_risk_table_0_10_20_30_40':published,'Figure3f_Neural_platform_image':blue,'Figure3f_Mesenchymal_censor_image':green,
         'Figure3_source_DFS_censor_months_M':source_m,'S1_DFS_censor_months_M':base_m,
         'Figure3_source_rows':len(ss),'Figure3_source_unique_ID':len(cnt),'IHC_selected_in_S1_by_group':dict(collections.Counter(x[16] for x in aa if x[16] in g)),
         'eligible_records_S1_with_outcomes':len(T),'ID_absent_from_Fig3_source':len(missing),'duplicate_Fig3_ID_cross_subtypes':1,
         'unique_outcome_vector_alt_match_fields':8,'statuses_differ_for_same_retained_ID':['Recurrence','Metastasis','Disease_free'],
         'same_followup_time_fields_in_retained_ID':4,
         'just_figure_source_workbook':logrank(public),'just_supplement_table_S1':logrank(base),'S1_plus_cross_group_source_record':fit,'S1_plus_plot_inferred_M_censor_at_17_months':fit_img,
         'Extended_Data_Fig9_MVD':med}
def main(raw):
    el=component('yang.html',raw['yang.html']).decode()
    assert 'P value calculated using two-sided two independent samples t test' in el
    assert ('GSE139522' in el and '11,348' in el)
    c=component('cma25.html',raw['cma25.html']).decode()
    assert '存在颈部淋巴结或远处转移' in c
    g=raw['GSE139522.soft'].decode()
    assert 'olfactory epithelium from 2 patients and respiratory epithelium from 2 patients' in g
    return {'Lai_2019_DOMESTIC':pixels(raw),'Yang_2024':nature(raw),
            'Source_controls':{'Lyu_2025_modified_Kadish_D':'颈部淋巴结或远处转移','GSE139522_public_control_design_non_tumor_by_epithelium':[2,2],
                               'Yang_publicly_labels_ext_data_Fig4_normal_as_single_source':True}}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=BASE/'cache');p.add_argument('--offline',action='store_true');p.add_argument('--out',type=Path)
 a=p.parse_args()
 specs=json.loads((BASE/'sources.json').read_text())['inputs']
 z=json.dumps(main({s['file']:get(a.cache,s,a.offline) for s in specs}),ensure_ascii=False,sort_keys=True,indent=2)+'\n'
 if a.out:a.out.write_text(z)
 else:print(z,end='')
