#!/usr/bin/env python3
"""Compare publication-native KM curve outlines and enumerate aggregate log-rank possibilities.
The calculation intentionally produces only aggregate counts and bounds, not patient-level records.
Requires Python 3, NumPy and PyMuPDF. Optional --data points to previously downloaded files.
"""
import argparse, bisect, collections, concurrent.futures, hashlib, html, itertools, json, math, pathlib, re, urllib.request
import fitz, numpy as np
H=pathlib.Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--data',type=pathlib.Path);arg=ap.parse_args()
urls={'ba-paper.pdf':'https://pmc-oa-opendata.s3.amazonaws.com/PMC10508156.1/PMC10508156.1.pdf','ba-preprint.pdf':'https://assets-eu.researchsquare.com/files/rs-1607997/v1/a6dbef33-6865-40db-aa2d-358bf8a3e134.pdf?c=1652900350','ba-paper.xml':'https://pmc-oa-opendata.s3.amazonaws.com/PMC10508156.1/PMC10508156.1.xml','gsa-case.html':'https://ngdc.cncb.ac.cn/gsa/search?searchTerm=CRA008214','gsa-positive.html':'https://ngdc.cncb.ac.cn/gsa/search?searchTerm=CRA008671'}
expect={'ba-paper.pdf':'ea9222f3af1968b295332b2fddd7b51b70797f6088df7e08f3c880ad2c954f5f','ba-preprint.pdf':'798d58731803cca670d5119dedabbd3d2e4e8d084cce3d0bf0a0bc11b66ee8f6'}
def get(k):
    alias={'ba-paper.xml':'PMC10508156.xml'}.get(k,k)
    if arg.data and (arg.data/alias).exists(): b=(arg.data/alias).read_bytes()
    else:b=urllib.request.urlopen(urllib.request.Request(urls[k],headers={'User-Agent':'Mozilla/5.0','Accept':'text/html,application/pdf,*/*'}),timeout=55).read()
    if k in expect:assert hashlib.sha256(b).hexdigest()==expect[k]
    return b
with concurrent.futures.ThreadPoolExecutor(5) as ex:material=dict(zip(urls,ex.map(get,urls)))
pdoc=fitz.open(stream=material['ba-paper.pdf'],filetype='pdf'); pre=fitz.open(stream=material['ba-preprint.pdf'],filetype='pdf')
p=pdoc[16]; d=p.get_drawings()
def flat(b):return ' '.join(html.unescape(re.sub('<[^>]*>',' ',b.decode(errors='replace'))).split())
case=flat(material['gsa-case.html']);control=flat(material['gsa-positive.html'])
case_date=re.search(r'data under accession will be available on (\d{4}-\d{2}-\d{2})',case,re.I)
case_note={'title_expected':'Orchestrates CD143' in case,'advertised_release':case_date[1] if case_date else None}
if '2023-08-27' in control:control_note={'listed_release':'2023-08-27','listed_experiments':12 if re.search(r'Experiment\s+12\b',control,re.I) else None,'project':'PRJCA012794' if 'PRJCA012794' in control else None}
else:control_note={'observed':'Control index has changed since the preserved observation.'}
xp=flat(material['ba-paper.xml']);assert 'CRA008214' in xp
pre80=[i+1 for i,p0 in enumerate(pre) if '80 patients' in ' '.join(p0.get_text().split())];assert pre80==[12]
idx=next(x[0] for x in pre[25].get_images() if x[2:4]==(913,1200));raw=pre.extract_image(idx)['image']
params=[(530,504,505,531,542,32,'low','OS'),(576,547,548,577,599,32,'low','DFS'),(506,504,505,507,529,45,'high','OS'),(549,547,548,550,575,45,'high','DFS')]
def unit(t):
    main,xax,yax,e0,e1,N,grp,end=t
    xa=d[xax]['items'];ya=d[yax]['items']
    x0=(xa[1][1].x0+xa[1][1].x1)/2;x150=(xa[4][1].x0+xa[4][1].x1)/2
    stroke=xa[0][1].y1-xa[0][1].y0
    y0=(ya[1][1].y0+ya[1][1].y1)/2;y100=(ya[3][1].y0+ya[3][1].y1)/2
    return x0,(x150-x0)/150,y0,(y0-y100),stroke
def extract(tup,whole=True):
 main,xax,yax,e0,e1,N,grp,end=tup
 z=d[main]['items'];xa=d[xax]['items'];ya=d[yax]['items']
 x0=(xa[1][1].x0+xa[1][1].x1)/2;x150=(xa[4][1].x0+xa[4][1].x1)/2;xm=(x150-x0)/150; s=xa[0][1].y1-xa[0][1].y0; y0=(ya[1][1].y0+ya[1][1].y1)/2;y100=(ya[3][1].y0+ya[3][1].y1)/2
 def time(x):return int(round((x-x0)/xm))
 ev=[(time(a.x-s/2),(y0-b.y)/(y0-y100)) for kind,a,b in z if kind=='l' and abs(a.x-b.x)<0.0005 and b.y-a.y>s+.08]
 ce=[]
 for i in range(e0,e1+1):
  rr=d[i]['rect'];n=int(round(rr.width/xm));ce += [time(rr.x0+xm*(k+.5)) for k in range(n)]
 return ev,ce if whole else sorted(set(ce)-{t for t,v in ev})
def search(N,ev,ticks,epsilon=.0013,limit_extra=12):
 t0=0; known=collections.Counter(ticks)
 solutions=[(N,1.,[])]
 for t,p in ev:
  ct=sum(v for k,v in known.items() if t0<=k<t); xt=[]
  for nrem,last,seq in solutions:
   for r in range(max(1,nrem-ct-limit_extra),nrem-ct+1):
    d=round(r*(1-p/last))
    if d<1:continue
    s=last*(1-d/r)
    if abs(s-p)>epsilon:continue
    if seq:n0=seq[-1][0]+1
    xt.append((r-d,s,seq+[(t,r,d,round(s,6),nrem-r,ct)]))
  t0=t;solutions=xt
 return solutions
def risk_options(ev,n,tick_min,tick_allowed,seqs,tquery,restrict=True,limit=20000):
    out=set()
    marker=collections.Counter(tick_min); poss=set(tick_allowed); horizon=max(set(tquery)|poss)
    for _,_,seq in seqs:
      vecs={(0,)*len(tquery)}
      eprev=0; rprev=n
      for t,r,e,*_ in seq+[(horizon+1,0,0)]:
       base=[k for k in marker for _ in range(marker[k]) if eprev<=k<t]
       extra=rprev-r-len(base)
       if extra<0: vecs=set();break
       if restrict:
        selected=[k for k in poss if eprev<=k<t]
       else:
        selected=range(eprev,t)
       keys=sorted({bisect.bisect_right(tquery,k) for k in selected}); g=set()
       if not keys and extra:vecs=set();break
       for ks in itertools.combinations_with_replacement(keys,extra):
        va=[sum(k<m for k in base)+sum(k<=i for k in ks) for i,m in enumerate(tquery)]
        g.add(tuple(va))
       if len(vecs)*len(g)>limit*35:
        raise RuntimeError('Too many vectors')
       vecs={tuple(a+b for a,b in zip(v,w)) for v in vecs for w in g}
       eprev=t;rprev=r-e
      de={v[0]:v[2] for v in seq}
      out|={tuple((n-c-sum(e for k,e in de.items() if k<t),de.get(t,0)) for t,c in zip(tquery,v)) for v in vecs}
      if len(out)>limit:raise RuntimeError('Too many risk sequences')
    return out
def logrank(a,b):
    oe=v=0.
    for (ln,le),(hn,he) in zip(a,b):
     n=ln+hn;e=le+he
     if n<2 or not e:continue
     oe+=le-e*ln/n;v+=ln*hn*e*(n-e)/(n*n*(n-1))
    return math.erfc(abs(oe)/math.sqrt(2*v)) if v>0 else 1.

def outline(t):
    x0,pm,y0,pr,stroke=unit(t)
    assert all(z[0]=='l' for z in d[t[0]]['items'])
    return np.array([((z[i].x-x0)/pm,(y0-z[i].y)/pr) for z in d[t[0]]['items'] for i in (1,2)])
outlines={t[-1]+'_'+t[-2]:outline(t) for t in params}
dd=np.abs(outlines['OS_low']-outlines['DFS_low']).max(axis=0)
out={'doi':'10.1002/cac2.12469','accessed_utc':'2026-12-18','inputs':{k:{'url':u,'sha256':hashlib.sha256(material[k]).hexdigest()} for k,u in urls.items()},'gsa':{'CRA008214':case_note,'CRA008671_positive_control':control_note},'preprint':{'reported_cohort_text_80_pdf_pages':pre80,'published_chart_raster_page':26,'figure_jpeg_sha256':hashlib.sha256(raw).hexdigest(),'figure_region_xyxy':[50,965,905,1188],'graph_legend_sizes_transcribed':[32,45],'reported_p_transcribed':[.0209,.1897]},'publication_pdf_figure_page':17,'low_group_all_outline_coordinates_aligned':{'line_segments_per_path':len(outlines['OS_low'])//2,'maximum_axis_normalized_difference_months':float(dd[0]),'maximum_axis_normalized_difference_probability':float(dd[1])},'curves':{},'logrank':{}}
for ts in params:
    key=ts[-1]+'_'+ts[-2]
    ev,cc0=extract(ts,ts[-1]=='OS');_,cc1=extract(ts,True)
    xyz0=[float(x) for x in unit(ts)]
    sl=search(ts[5],ev,cc0,.00095)
    out['curves'][key]={'event_steps_month_and_estimated_survival':[(t,round(q,7)) for t,q in ev],'read_marker_months_all':cc1,'marker_months_not_at_events':sorted(set(cc1)-{t for t,p in ev}),'baseline_n_from_legend':ts[5],'integer_reconstructions_at_tolerance_0_00095':len(sl),'possible_total_events':sorted(set(sum(a[2] for a in q[2]) for q in sl)),'path_coordinates_normalized':outlines[key].round(7).tolist(),'x_y_calibration_and_stroke':xyz0}
for end,ts in [('OS',[params[0],params[2]]),('DFS',[params[1],params[3]])]:
    data=[]
    for v in ts:
        ev,cc0=extract(v,v[-1]=='OS');_,cc1=extract(v,True);data.append((ev,cc0,cc1,v[5],search(v[5],ev,cc0,.00095)))
    months=sorted({t for ev,*_ in data for t,p in ev})
    reported_p={'OS':.0209,'DFS':.1897}[end]; out['logrank'][end]={}
    for restrict in (True,False):
        opts=[risk_options(ev,N,minimum,allowed,ss,months,restrict) for ev,minimum,allowed,N,ss in data]
        values=[logrank(a,b) for a in opts[0] for b in opts[1]]
        out['logrank'][end]['censoring_only_at_visible_marks' if restrict else 'sensitivity_any_integer_month']={'risk_sequence_counts_by_group':[len(q) for q in opts],'p_range':[min(values),max(values)],'p_example_closest_to_reported':min(values,key=lambda q:abs(q-reported_p)),'reported_preprint_p':reported_p}
print(json.dumps(out,indent=2,ensure_ascii=False))
