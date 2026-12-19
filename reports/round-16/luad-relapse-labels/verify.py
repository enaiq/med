#!/usr/bin/env python3
"""Python + pymupdf+scipy. Checks public PDF paths, table aggregates, and DOI metadata."""
import sys,re,json,hashlib,urllib.request as U,concurrent.futures as F
from pathlib import Path
from bisect import bisect_right
import fitz
from scipy.stats import chi2
pub='https://www.nature.com/articles/s41421-025-00863-4.pdf'
oa='https://pmc-oa-opendata.s3.amazonaws.com/PMC12852120.1/41421_2025_863_MOESM1_ESM.pdf'
lit='https://www.nature.com/articles/s41421-020-00200-x.pdf'
dc='https://api.datacite.org/dois/10.5281/zenodo.15481097'
out=Path(sys.argv[1] if len(sys.argv)>1 else 'cache');out.mkdir(parents=True,exist_ok=True)
S=lambda b:hashlib.sha256(b).hexdigest()
def get(name,url,sha=None):
 p=out/name
 if not p.is_file():
  with U.urlopen(U.Request(url,headers={'User-Agent':'Mozilla/5.0','Accept':'*/*'}),timeout=45) as r:p.write_bytes(r.read())
 b=p.read_bytes()
 if sha:assert S(b)==sha,(name,S(b))
 return b
src={
 'article':('Shang.pdf',pub,'d9e7ac12b5e2c846eaddb0c7960e39ed5655fc61581ac55212885412aa303021'),
 'supplement':('Shang-supp.pdf',oa,'0e7b3a30e67d57e546d0924cd03863de01908c678a571282525274bdf5aabd3b'),
 'Lu_early_atlas':('Lu.pdf',lit,'c6d36946d5449945a713aac9335840f18e6f7673ad66937d34fa1e290e1899ea'),
 'DataCite':('datacite.json',dc,None)}
with F.ThreadPoolExecutor(4) as e:
 data=dict(zip(src,e.map(lambda a:get(*a),src.values())))
f=fitz.open(stream=data['article'],filetype='pdf');g=fitz.open(stream=data['supplement'],filetype='pdf')
def txt(p):return ' '.join(p.get_text(sort=True).split())
A=txt(g[1]);B=txt(g[2]);C=txt(g[3]);D=json.loads(data['DataCite'])['data']['attributes']
assert re.search(r'lung adenocarcinoma',txt(f[0]),re.I)
def grab(pattern,t):
 x=re.search(pattern,t,re.I);assert x,pattern;return list(map(int,x.groups()))
def row(k,t):return grab(k+r'\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)',t)
N=row(r'\bSamples',A);M=row(r'\bPatients',A);rna=row(r'RNA-seq',A);wgs=row(r'\bWGS',A)
Y=row(r'\bRelapse Yes',A);No=row(r'\bStatus No',A);Alive=row(r'\bSurvival Alive',A);Dead=row(r'\bStatus Dead',A)
s2=row('sample sizes',B);d2=row('Overall Status Dead',B)
assert (N,M,Y,No)==([219,219,222,297],[200,204,209,292],[211,185,181,181],[8,34,41,115])
assert s2==[5,13,10,33] and d2==[2,2,8,13]
assert 'Metastasis ' in C
# Manual transcription of vector glyph labels displayed on p.5, Fig.3a, left table:
risk=[[200,188,131,35,13,2],[204,182,123,37,20,1],[209,170,128,50,19,1],[291,193,132,54,25,4]]
os_risk=[[200,135,15,0],[204,139,25,0],[209,139,20,0],[290,175,31,0]]
T=[0,25,50,75,100,125];groups=['LPI','IMD','IME','HPI']
def vectors(p):return {s['seqno']:s for s in p.get_drawings()}
p=f[4];v=vectors(p)
if '--previews' in sys.argv:
 for x,q,page in [('figure3a',fitz.Rect(54,51,556,326),f[4]),('figure4d',fitz.Rect(93,514,309,663),f[6]),('tableS1',fitz.Rect(30,22,548,670),g[1])]:
  page.get_pixmap(matrix=fitz.Matrix(2,2),clip=q,alpha=False).save(out/(x+'.png'))
tx0=v[1502]['rect'].x0;dx=(v[1507]['rect'].x0-tx0)/125
yz=v[1496]['rect'].y0;y1=v[1500]['rect'].y0
def hsegs(m):
 return [(z[0],z[-1]) for t,*z in m['items'] if (t=='l' and len(z)==2) or (t=='c' and len(z)==4 and (max(a.x for a in z)-min(a.x for a in z)<.003 or max(a.y for a in z)-min(a.y for a in z)<.003))]
def drops(m):
 return [(a.x,a.y,b.y) for a,b in hsegs(m) if abs(a.x-b.x)<.003 and b.y-a.y>.002]
J=[]
for i,seq in enumerate([810,811,812,813]):
 m=v[seq];d0=drops(m);assert d0 and abs(d0[0][1]-y1)<.02
 x125=tx0+125*dx
 y125=next(a.y for a,b in hsegs(m) if a.x<=x125+.00005<=b.x and abs(b.y-a.y)<.005)
 level=(yz-y125)/(yz-y1)
 n=risk[i][0]
 # Maximize cancellations by assigning all excess specimen slots and all remaining at-risk
 # patients at the displayed horizon to the 'Yes' row.
 at_least=Y[i]-(N[i]-n); on_or_before_125=at_least-risk[i][-1]
 ub=(n-on_or_before_125)/n
 assert level>ub
 times=[]
 for x,a,b in d0:
  t=(x-tx0)/dx
  hi=risk[i][max(0,bisect_right(T,t-.03)-1)]
  lo=risk[i][bisect_right(T,t+.03)] if t+.03<125 else 1
  rates=[]
  for rsk in range(max(1,lo),hi+1):
   # Generous ±0.018 page-point tolerance for line endpoint and tick uncertainty.
   for de in range(1,rsk+1):
    if abs((b-a)-(yz-a)*de/rsk)<.018:rates.append(de)
  assert rates,(i,x,t,lo,hi)
  times.append(dict(time=round(t,6),x=round(x,5),start_y=round(a,5),end_y=round(b,5),feasible_event_count=[min(rates),max(rates)]))
 J.append(dict(subtype=groups[i],sample_rows=N[i],patients=M[i],Yes_row=Y[i],No_row=No[i],missing_relapse=N[i]-Y[i]-No[i],missing_OS=N[i]-Alive[i]-Dead[i],risk_ticks=T,at_risk_rfs=risk[i],at_risk_os=os_risk[i],minimum_yes_person_events=at_least,minimum_yes_events_by_125=on_or_before_125,KM_upper_bound_at_125=round(ub,8),path_number=seq,KM_at_125=round(level,8),event_steps=len(d0),inferred_count_bounds_in_path=[sum(e['feasible_event_count'][j] for e in times) for j in [0,1]],event_steps_detail=times))
assert J[0]['inferred_count_bounds_in_path']==[8,8]
# Fig.4d OS: paths and all censor glyphs are vector shapes. Counts agree with supplement S2.
p=f[6];v=vectors(p);seqs=[791,792];starts=[s2[1],s2[0]]
records=[]
paths=[]
for i,seq in enumerate(seqs):
 m=v[seq];clr=m['color'];z=drops(m);assert len(z)==2==d2[[1,0][i]]
 for x,a,b in z:records.append((x,0,i))
 plus=[]
 for k in range(793,807):
  c=v[k]
  if c.get('fill')!=clr:continue
  assert len(c['items'])==12
  x0,y0,x1,y10=c['rect'];plus.append((x0+x1)/2)
 for x in plus:records.append((x,1,i))
 assert len(plus)+len(z)==starts[i]
 paths.append(dict(group=['TKI','chemotherapy'][i],path=seq,event_pdf_x=[round(x,6) for x,_,_ in z],censor_pdf_x=[round(x,6) for x in plus]))
r=starts.copy();events=[];o=e=v0=0
for x,c,i in sorted(records):
 if not c:
  events.append(dict(pdf_x=round(x,6),occurs_in=['TKI','chemotherapy'][i],risk_at_time=r.copy()))
  o+=i; rt=sum(r);e+=r[1]/rt;v0+=r[0]*r[1]/(rt*rt)
 r[i]-=1
assert [z['occurs_in'] for z in events if min(z['risk_at_time'])>0]==['chemotherapy','chemotherapy']
cs=(o-e)**2/v0
d2out=dict(fig4d_os_starts=starts,event_table=events,paths=paths,score_test_num=o-e,score_test_variance=v0,score_chi2=cs,asymptotic_logrank_p=chi2.sf(cs,1),pl_limit_chemo_over_tki='plus infinity; no finite maximum in this unadjusted Cox model')
lu=fitz.open(stream=data['Lu_early_atlas'],filetype='pdf');s=' '.join(lu[1].get_text().split())
checks=[r'GGN 2.{0,120}1\.7 cm RUL MIA IB',r'Deletion mutation \(T790M\) in Exon 20']
matches=[re.search(k,s,re.I) for k in checks];assert all(matches)
datacite={k:D[k] for k in ('publicationYear','dates','registered','state','titles','relatedIdentifiers','url')}
assert datacite['publicationYear']==2030 and dict((v['dateType'],v['date']) for v in D['dates'])['Issued']=='2030-05-21'
p14=' '.join(f[13].get_text().split()).replace('metastasis- related','metastasis-related')
p15=' '.join(f[14].get_text().split())
assert all(k in p14 for k in ['metastasis occurred within 1 year','no recurrence for more than 5 years','metastatic signature'])
assert '20 signatures related to radio- pathology and the TME' in p15
print(json.dumps(dict(
 sources={k:dict(url=src[k][1],sha256=S(v)) for k,v in data.items()},
 fig3a_rfs=dict(page=5,manual_fourth_risk_row_printed='MFP', x_zero=tx0,x_pdf_pages_per_unit=dx,y_zero=yz,y_one=y1, rows=J,cohort_sums=dict(WGS=sum(wgs),RNA_seq=sum(rna),patients=sum(M),fig3a_RFS=sum(r[0] for r in risk),fig3a_OS=sum(r[0] for r in os_risk))),
 table_S2_and_fig4d=d2out,
 clinical_panel_input=dict(source_pdf_pages=[14,15],outcome_linked_signature='metastasis within one year versus no recurrence for more than five years, plus site contrasts',included_among_twenty_signatures='Metastasis'),
 datacite=datacite, Lu_table1_check=['GGN 2: 1.7 cm, RUL, MIA, IB','SADC 5: Deletion mutation (T790M) in Exon 20']),ensure_ascii=False,indent=2))
