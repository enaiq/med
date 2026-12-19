#!/usr/bin/env python3
"""Re-extract Figure 1J/L coordinates and Table S1A aggregates.
Python 3.11+, PyMuPDF, Pillow, numpy, scipy, python-docx.
python verify.py --cache public-inputs > reproduced.json
"""
import argparse, hashlib, io, json, pathlib, re, urllib.request as ul
import xml.etree.ElementTree as et
import fitz
import numpy as np
from PIL import Image
from scipy import stats
from scipy.optimize import brentq
from docx import Document
ROOT='https://pmc-oa-opendata.s3.amazonaws.com/PMC5385607.1/'
SOURCES={
 'kcp-nature.pdf':'https://www.nature.com/articles/cr2016150.pdf',
 'PMC5385607__PMC5385607.1.pdf':ROOT+'PMC5385607.1.pdf',
 'PMC5385607.xml':ROOT+'PMC5385607.1.xml',
 'PMC5385607__cr2016150x3.docx':ROOT+'cr2016150x3.docx',
}
p=argparse.ArgumentParser()
p.add_argument('--cache',type=pathlib.Path,default=pathlib.Path('public-inputs'))
args=p.parse_args();args.cache.mkdir(exist_ok=True,parents=True)
def read(name,url):
    f=args.cache/name
    if not f.is_file():
        with ul.urlopen(ul.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=45) as r:
            f.write_bytes(r.read())
    return f.read_bytes()
sha=lambda b:hashlib.sha256(b).hexdigest()
data={k:read(k,v) for k,v in SOURCES.items()}
dims=(2256,2396)
colors={'786-O WT':'gray','786-O Mut':'black','769-P WT':'orange','769-P Mut':'red'}
# Review windows are the result of independently viewing both complete figures.
# At overlaps, the circle and adjacent triangle are distinguishable at the edge.
initial_j1={
 '786-O WT':[1805,1868,1868,1931],
 '786-O Mut':[1868,1931,1993,2056],
 '769-P WT':[1805,1805,1868,1931],
 '769-P Mut':[1805,1931,1993,2056]
}
initial_j2={'786-O WT':(690,2090),'786-O Mut':(758,1871),'769-P WT':(828,2094),'769-P Mut':(896,1915)}
initial_l={'non_mutant':((1679,1691),[1824,1845,1872,1905,1950]),'triple':((2070,2084),[1896,1914,1956,1990,2009])}
def draw_stats(f,ref):
    pdf=fitz.open(stream=data[f],filetype='pdf')
    assert any(x[0]==ref for x in pdf[1].get_images(full=True))
    img=pdf.extract_image(ref)['image']
    im=Image.open(io.BytesIO(img)).convert('RGB'); native=im.size
    im=im.resize(dims,Image.Resampling.BICUBIC)
    a=np.asarray(im,dtype='int16'); d=a.max(axis=2)<80
    def line_y(xs,y):
        k=np.mean(d[y-6:y+7,slice(*xs)],axis=1)
        assert k.max()>=.82
        r=np.arange(y-6,y+7)[k>k.max()*.95]
        return float(np.mean(r))
    j1=[line_y((135,143),i) for i in [1805,1883,1962,2040,2118]]
    j2=[line_y((646,654),i) for i in [1808,1886,1965,2043,2122]]
    ls=[line_y((1648,1656),i) for i in [1801,1860,1920,1980,2040,2099]]
    j1cal=np.polyfit(j1,[100,75,50,25,0],1)
    j2cal=np.polyfit(j2,[.20,.15,.10,.05,0],1)
    lcal=np.polyfit(ls[1:],[24,18,12,6,0],1)
    lsplit=[28,24,18,12,6,0]
    masks={
      'red':(a[:,:,0]>115)&(a[:,:,0]-a[:,:,1]>95)&(a[:,:,0]-a[:,:,2]>76)&(a[:,:,1]<100),
      'orange':(a[:,:,0]-a[:,:,1]>47)&(a[:,:,1]-a[:,:,2]>49)&(a[:,:,1]>86)&(a[:,:,0]>160),
      'black':a.max(axis=2)<70,
      'gray':(a.max(axis=2)-a.min(axis=2)<8)&(a[:,:,0]>=119)&(a[:,:,0]<169),
    }
    j_left={}; j_right={}; l={}
    for name,ys in initial_j1.items():
        m=masks[colors[name]]; retrieved=[]
        for x,y in zip([190,282,374,467],ys,strict=True):
            vv=np.where(m[y-7:y+8,x-10:x+11])[0];assert len(vv)>=3
            cy=float(np.median(vv))+y-7
            retrieved.append(dict(x=x,y=cy,color_pixels=int(len(vv)),percent_tumor_free=round(float(np.polyval(j1cal,cy)),4)))
        j_left[name]=retrieved
        x,floor=initial_j2[name]
        row=np.where(np.mean(m[floor-20:floor+20,x+4:x+20],axis=1)>.7)[0];assert len(row)
        pix=int(row[0])+floor-20
        j_right[name]={'fill_top_y':pix,'percent_csc':round(float(np.polyval(j2cal,pix)),6)}
    for name,(xs,ys) in initial_l.items():
        q=[line_y(xs,y) for y in ys]
        l[name]=dict(top_whisker_through_bottom_whisker_y=q,months_first_five_ticks=np.polyval(lcal,q).round(4).tolist(),months_piecewise_printed_ticks=np.interp(q,ls,lsplit).round(4).tolist())
    return dict(pdf_page_one_based=2,xref=ref,native_wh=native,normalized_raster_wh=dims,native_figure_sha256=sha(img),j_tumor_free_ticks_y=j1,j_csc_ticks_y=j2,l_ticks_y=ls,l_tick_labels=lsplit,j_tumor_free=j_left,j_csc=j_right,l_box=l)
f1=draw_stats('PMC5385607__PMC5385607.1.pdf',4)
f2=draw_stats('kcp-nature.pdf',5)
doses=np.array([10,100,1000,10000],float)
def fit(n,t_free,right):
    k=np.array(t_free,dtype=float)
    def ll(x):
        u=x*doses
        return float(np.sum(-k*u+(n-k)*np.log(-np.expm1(-u))))
    def score(x):
        u=x*doses
        with np.errstate(over='ignore'):
            return float(np.sum(doses*((n-k)/np.expm1(u)-k)))
    mle=brentq(score,1e-10,.1,xtol=1e-15)
    cut=stats.chi2.ppf(.95,1)
    def at(x):return 2*(ll(mle)-ll(x))-cut
    lower=brentq(at,1e-10,mle,xtol=1e-15)
    upper=brentq(at,mle,.1,xtol=1e-15)
    r=right/100
    return {'tumor_free_counts':t_free,'n_per_dose':n,'estimated_csc_pct':100*mle,
       'profile_approx_95pct_csc_pct':[100*lower,100*upper],
       'exact_dose_binomial_csc_pct':100*(-np.expm1(-mle)),
       'no_tumor_prob_at_10000_using_right_bar':float(np.exp(-10000*r))}
fits={}
for name in colors:
    y=[p['percent_tumor_free'] for p in f1['j_tumor_free'][name]]
    y2=[p['percent_tumor_free'] for p in f2['j_tumor_free'][name]]
    assert max(abs(x-z) for x,z in zip(y,y2,strict=True))<2.5
    grid=[max(abs(float(x)-100*round(float(x)*n/100)/n) for x in y) for n in range(1,16)]
    assert grid[4]<1.35
    n5=[int(round(x*5/100)) for x in y]; n6=[int(round(x*6/100)) for x in y]; right=f1['j_csc'][name]['percent_csc']
    fits[name]={'ordered_doses':doses.astype(int).tolist(),'max_passband_error_percentpoints_for_n6':grid[5],
                 'n_within_1_35_percentage_points_1_to_15':[n for n in range(1,16) if grid[n-1]<1.35],
                 'nearest_n5_fit':fit(5,n5,right),'nearest_n6_sensitivity':fit(6,n6,right)}
# Table S1A has the explicitly marked discovery row and 57 numbered validation rows.
tab=Document(io.BytesIO(data['PMC5385607__cr2016150x3.docx'])).tables[0]
rs=[[c.text.strip() for c in row.cells] for row in tab.rows[1:]]
cohort=[r for r in rs if re.fullmatch(r'\d+',r[0])]
assert sorted(int(r[0]) for r in cohort)==list(range(1,58))
assert [r[0] for r in rs if r not in cohort]==['Original']
groups={''.join(map(str,(a,b,c))):[] for a in [0,1] for b in [0,1] for c in [0,1]}
for row in cohort:
    group=''.join(str(int(v=='Y')) for v in row[7:10]); groups[group].append(float(row[6]))
def qstats(v):
    return dict(n=len(v),mean=float(np.mean(v)),min_q1_median_q3_max=np.quantile(v,[0,.25,.5,.75,1]).round(6).tolist())
c_non=groups['000']; c_tri=groups['111']
table=dict(registered_numbered_rows=len(cohort),discovery_rows=len(rs)-len(cohort),group_statistics={k:qstats(v) for k,v in groups.items()},
  reproduced_figure_1K_counts=[sum(r[i]=='Y' for r in cohort) for i in (7,8,9)],
  non_mutant_vs_triple_sensitivity={'student_equal_var':float(stats.ttest_ind(c_non,c_tri,equal_var=True).pvalue),'welch':float(stats.ttest_ind(c_non,c_tri,equal_var=False).pvalue),'mann_whitney_asymptotic':float(stats.mannwhitneyu(c_non,c_tri,method='asymptotic').pvalue)})
assert table['reproduced_figure_1K_counts']==[13,12,13]
xml=et.fromstring(data['PMC5385607.xml'])
caption=' '.join(' '.join(xml.find('.//fig/caption').itertext()).split())
assert '18-week tumor-free rate' in caption and caption.count('n = 6')>=2 and 'extreme limiting dilution analysis' in caption
result=dict(sources={k:dict(url=SOURCES[k],bytes=len(v),sha256=sha(v)) for k,v in data.items()},
 figure_PMC=f1,figure_publisher=f2,j_reconstructions=fits,s1a=table)
print(json.dumps(result,indent=2,sort_keys=True))
