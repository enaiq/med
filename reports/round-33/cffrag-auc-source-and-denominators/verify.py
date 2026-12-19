#!/usr/bin/env python3
"""Recheck a public plotting release and published graphics, returning only aggregates."""
import argparse
from hashlib import sha256
import io, json, re, time
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen
from xml.etree import ElementTree as E
from zipfile import ZipFile

import fitz
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from scipy.stats import spearmanr

S = json.loads(Path(__file__).with_name('sources.json').read_text())
W = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'


def sha(b):
    return sha256(b).hexdigest()


def download(url, post=False):
    for i in range(3):
        try:
            with urlopen(Request(url,data=b'' if post else None,
                                 headers={'User-Agent':'published-research-audit/1.0'}), timeout=40) as f:
                return f.read()
        except OSError:
            if i==2: raise
            time.sleep(1)


def inputs(folder):
    d = {}
    for k, (url, digest) in S['archives'].items():
        if folder:
            b = (folder/k).read_bytes()
        elif k == 'cfcode-bio.zip':
            m = S['public_source_release']
            t = json.loads(download(m['public_token_request'],post=True))['result']['token']
            b = download(m['public_file_url_template'].format(token=quote(t,safe='%')))
        else:
            b = download(url)
        assert sha(b) == digest, k
        d[k] = b
    return d


def txt(el):
    return ' '.join(''.join(el.itertext()).split())


def docx_text(data):
    r = E.fromstring(ZipFile(io.BytesIO(data)).read('word/document.xml'))
    return r, [''.join(x.text or '' for x in p.iter(W+'t')) for p in r.iter(W+'p')]


def audit_release(d):
    z = ZipFile(io.BytesIO(d['cfcode-bio.zip']))
    assert z.namelist() == ['modelFiguregeneration.R']
    raw=z.read(z.namelist()[0])
    assert sha(raw)==S['public_source_release']['member_sha256']
    a = raw.decode('utf-8').splitlines()
    marks=[(256,'set.seed(1234)'),(259,'all_base_model_AUC_selected'),
           (262,'runif(175'),(270,'runif(119'),(278,'runif(159'),
           (263,'range() %>% .[1]'),(264,'range() %>% .[2]'),
           (271,'range() %>% .[1]'),(272,'range() %>% .[2]'),
           (279,'range() %>% .[1]'),(280,'range() %>% .[2]'),
           (253,'AUC <= lowest_value'),(293,'all_base_model_simplified'),(294,'geom_boxplot'),
           (298,'position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75)'),
           (308,'Figure S9.pdf'),(183,'== "StackedEnsemble"){next}'),
           (217,'gsub("StackedEnsemble","DeepLearning"'),(228,'base_model_info'),
           (877,'aml_restack_run_200.RData'),(878,'cfMeth_frag_model_0615.Rdata'),
           (882,'Train_list'),(891,'tmp$Both'),(892,'tmp$automl_1')]
    assert all(substr in a[i-1] for i,substr in marks)
    assert sum('runif(' in row and not row.lstrip().startswith('#') for row in a)==3
    assert 'jitter.height = 0' in d['position-jitterdodge-351.R'].decode()
    assert 'seed = (69069 * seed + 1)' in d['r-rng-release.c'].decode()
    ns = [175,119,159]
    return {'seed_literal':1234,'runif_counts':dict(zip(['CNV','FSD','FSR'],ns)),
            'total_uniform_draws':sum(ns),'statplot_point_jitter_height_default':0,
            'lines':{str(i):substr for i,substr in marks},'source_lines':len(a)}


def positive_tables(r,z):
    table = docx_text(z.read('Table S2.docx'))[0].find('.//'+W+'tbl')
    cells = [[''.join(q.text or '' for q in c.iter(W+'t')) for c in row.findall(W+'tc')]
             for row in table.findall(W+'tr')]
    groups = {}
    feature_name=None
    for f,m,au,k in cells[1:]:
        feature_name=f or feature_name
        groups.setdefault(feature_name,[]).append(float(au))
    assert {k:len(v) for k,v in groups.items()} == {'CNV':8,'FSR':8,'FSD':8}
    model_tables={}
    for t in r.findall('.//table-wrap'):
        label=t.findtext('label')
        if label not in {'Table 1','Table 2'}: continue
        rows={txt(row[0]):[txt(x) for x in row[1:]]
              for row in t.findall('.//tbody/tr')}
        cells=[]
        for i,(nc,nb) in enumerate([(91,102),(143,66)]):
            def from_rate(kw,n):
                rate=float(rows[kw+' (95% CI)'][i].split('%')[0])
                sol=[k for k in range(n+1) if round(100*k/n,1)==rate]
                assert len(sol)==1,(kw,n,rate)
                return sol[0]
            tp,tn=from_rate('Sensitivity',nc),from_rate('Specificity',nb)
            acc=float(rows['Accuracy (95% CI)'][i].split('%')[0])
            assert round(100*(tp+tn)/(nc+nb),1)==acc
            cells.append(dict(TP=tp,TN=tn,FP=nb-tn,FN=nc-tp))
        model_tables[label]=cells
    assert len(model_tables)==2
    return groups,model_tables


def center_points(mask, min_area, max_area=None, isolate=False):
    ids,_ = ndi.label(mask,structure=np.ones((3,3),int))
    points=[]
    for i,sl in enumerate(ndi.find_objects(ids),1):
        if sl is None: continue
        obj=ids[sl]==i
        area=int(obj.sum())
        if area<min_area or (max_area and area>max_area): continue
        hh,ww=obj.shape
        if isolate and not(11<=hh<=14 and 11<=ww<=14): continue
        if not isolate and ww>20:
            assert hh<=23
            dist=ndi.distance_transform_edt(np.pad(obj,1))[1:-1,1:-1]
            lab,n=ndi.label(obj & (dist==ndi.maximum_filter(dist,7)) & (dist>3.5))
            assert n==2
            xy=ndi.center_of_mass(dist,lab,range(1,n+1))
        else:
            xy=[ndi.center_of_mass(obj)]
        points += [(sl[0].start+y,sl[1].start+x) for y,x in xy]
    return np.array(points)


def e_summary(a,t):
    y0,y1,x0,x1=3650,5050,410,1770
    red,green,blue=a[y0:y1,x0:x1].transpose(2,0,1)
    v=[]
    for d in [red-np.maximum(green,blue),green-np.maximum(red,blue)]:
        m=d>t
        m[4800-y0:4950-y0,1180-x0:1225-x0]=False # legend marker rectangle
        v.append(center_points(m,30))
    assert list(map(len,v))==[15,24]
    df=np.concatenate(v)
    def rank_axis(j, direction):
        delta = direction*(v[0][:,None,j]-v[1][None,:,j])
        n=delta.size
        return dict(comparison_n=n, auc=round(float(np.mean((delta>0)+0.5*(delta==0))),9),
                    guaranteed_concordant_2px=int(np.sum(delta>2)),
                    potentially_concordant_2px=int(np.sum(delta>=-2)))
    corr=spearmanr(df[:,1],-df[:,0])
    return {'pixel_color_difference_threshold':t, 'visible_case_points_after_deblend':15,
            'visible_benign_points_after_deblend':24,'cfFrag':rank_axis(1,1),
            'cfMeth':rank_axis(0,-1),'approx_spearman_r':round(float(corr.statistic),8),
            'approx_asymptotic_spearman_p':round(float(corr.pvalue),8)}


def spans(v,m):
    q=np.flatnonzero(np.diff(np.r_[False,v,False])).reshape(-1,2)
    return [(int(x),int(y)) for x,y in q if y-x>=m]


def step_grid(a):
    x,y=2370,3690
    red,green,blue=a[y:4980,x:3710].transpose(2,0,1)
    p=(red>90)&(blue-red>12)&(red-green>10)&(blue-green>34)
    def run(m,delta):
        longest=np.array([max([q-r for r,q in spans(row,10)] or [0]) for row in m])
        return [(u+int(np.argmax(longest[u:v]))+delta) for u,v in spans(longest>25,2)]
    yy=run(p,y)
    xx=run(p.T,x)
    # Omit the legend key below the top seven horizontal data plateaus.
    ys=[v for v in yy if v<4700]
    xs=[v for v in xx if v<3200]
    assert len(ys)==len(xs)==7
    horizontal=max(t[1] for t in spans(p[ys[0]-y],30))+x
    vertical=max(t[1] for t in spans(p[:,xs[0]-x],25))+y
    def errors(v,lo,hi,k):
        v=np.array(v,dtype=float)
        h=(v-lo)/(hi-lo)
        return round(float(np.sqrt(np.mean((v-(lo+np.round(h*k)*(hi-lo)/k))**2))),4)
    cases=[[15,24],[14,25]]
    return {'cfFrag_purple_path_grid_fit':{
      f'{n}_cases_{m}_benign': {'x_px_RMSE':errors(xs,xs[0],horizontal,m),
                             'y_px_RMSE':errors(ys,ys[0],vertical,n)} for n,m in cases},
      'panel_origin_baseline_spans_px':[horizontal-xs[0],vertical-ys[0]]}


def r_uniform(seed,size):
    # R RNG_Init: 50 LCG scrambles, one historical discarded state word, then 624 MT words.
    state=[]
    for i in range(675):
        seed=(69069*seed+1)&(2**32-1)
        if i>=51: state.append(seed)
    gen=np.random.MT19937()
    s=gen.state
    s['state']['key']=np.array(state,dtype=np.uint32)
    s['state']['pos']=624
    gen.state=s
    return gen.random_raw(size)/2**32


def match_affine(u,obs,ends):
    # Fit alternate centers, then score only the held-out centers.
    g1=np.arange(ends[0]-7,ends[0]+7.01,.25)
    g2=np.arange(ends[1]-7,ends[1]+7.01,.25)
    high,low=np.meshgrid(g2,g1)
    a,b=low.ravel(),high.ravel()
    def errors(y,a,b):
        width=b-a
        z=(y[None,:]-a[:,None])/width[:,None]
        j=np.searchsorted(u,z)
        return (np.minimum(np.abs(u[np.clip(j,0,len(u)-1)]-z),
                           np.abs(u[np.clip(j-1,0,len(u)-1)]-z))*width[:,None])
    err=errors(obs[::2],a,b)
    counts=np.count_nonzero(err<=1,axis=1)
    j=np.lexsort([np.mean(np.minimum(err,4),axis=1),-counts])[0]
    e=errors(obs[1::2],a[j:j+1],b[j:j+1])[0]
    return int(np.sum(e<=1))


def s3(z,groups):
    im=Image.open(io.BytesIO(z.read('Figure S3-proof.tiff'))).convert('RGB')
    r,g,b=np.asarray(im,dtype=np.int16).transpose(2,0,1)
    teal=(g-r>30)&(b-r>30)&(abs(g-b)<50)&(g>=80)
    red=(r-g>55)&(r-b>50)&(r>=100)
    yy=np.flatnonzero((np.max(np.asarray(im),axis=2)<60)[540:1980,199])+540
    yts=[np.mean(c) for c in np.split(yy,np.flatnonzero(np.diff(yy)>1)+1)]
    assert len(yts)==4
    cal=np.polyfit(yts,[.8,.7,.6,.5],1)
    res={}
    for k,lo,hi,n,off,rx in [('CNV',500,660,175,0,(330,460)),
                             ('FSD',970,1140,119,175,(840,950)),
                             ('FSR',1430,1600,159,294,(1305,1410))]:
        m=teal[650:1940,lo:hi]
        y=np.sort(center_points(m,110,132,isolate=True)[:,0])+650
        extent=np.flatnonzero(m.sum(1)>0)+650
        ends=[extent[0]+4,extent[-1]-4]
        def score(seed):
            u=np.sort(1-r_uniform(seed,453)[off:off+n])
            return match_affine(u,y,ends)
        negative=[score(seed) for seed in range(1,65)]
        start=600
        ry=np.sort(center_points(red[start:1420,rx[0]:rx[1]],110,132,isolate=True)[:,0])+start
        printed=np.array(groups[k])
        rr=np.polyval(cal,ry)
        res[k]={'heldout_pixel_centers':len(y)//2,'seed1234_matches_at_1px':score(1234),
                'comparison_seeds_1_to_64_match_range':[min(negative),max(negative)],
                'comparison_matches_median':float(np.median(negative)),
                'selected_red_disks':len(ry),
                'selected_red_disks_within_0_0015_of_table_s2':
                    int(np.sum(np.min(abs(rr[:,None]-printed[None,:]),axis=1)<=.0015))}
    return res


def nac_control():
    # Exact two-sided Wilcoxon test distribution for two groups, no ties.
    import math
    n,m=9,24
    k=n*(n+m+1)//2 + 70  # equivalent rank sum corresponding to U=178
    arr=np.zeros((n+1,sum(range(n+m+1))+1),dtype=np.int64); arr[0,0]=1
    for rk in range(1,n+m+1):
        for i in range(min(rk,n),0,-1):
            arr[i,rk:]+=arr[i-1,:-rk]
    u=k-n*(n+1)//2
    return {'BC_response_groups_n':[n,m],'U':u,'auc':round(u/(n*m),9),
            'wilcoxon_two_sided_exact':round(2*int(arr[n,k:].sum())/math.comb(n+m,n),9)}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source-dir',type=Path)
    d=inputs(ap.parse_args().source_dir)
    r=E.fromstring(d['cf.xml'])
    f=next(x for x in r.findall('.//fig') if x.findtext('label')=='Figure 1')
    cap=txt(f.find('caption'))
    assert '39 participants (14 with breast cancer and 25 with benign nodules)' in cap
    assert any('15 breast cancer patients and 24 benign nodule patients' in txt(p) for p in r.findall('.//p'))
    z=ZipFile(io.BytesIO(d['cfsupp.zip']))
    _,caps=docx_text(z.read('supplementary material captions.docx'))
    i3=next(i for i,s in enumerate(caps) if s.startswith('Figure S3'))
    i9=next(i for i,s in enumerate(caps) if s.startswith('Figure S9'))
    assert 'AUC distribution of base learners' in caps[i3] and 'traditional imaging' in caps[i9]
    groups,tables=positive_tables(r,z)
    pdf=fitz.open(stream=d['cf.pdf'],filetype='pdf')
    pic=pdf.extract_image(pdf[7].get_images(full=True)[0][0])['image']
    assert sha(pic)==S['pdf_original_jpeg_sha256']
    a=np.asarray(Image.open(io.BytesIO(pic)).convert('RGB'),dtype=np.int16)
    result={'doi':S['doi'],'published_39_subcohort':{'figure_1':[14,25],'results_text':[15,24],
                'figure_3e_thresholds':[e_summary(a,34),e_summary(a,40)],'figure_3f':step_grid(a)},
            'bio_public_plotting':audit_release(d),'s3_selected_and_seed_fit':s3(z,groups),
            'positive_tables_confusion_matrices':tables,'positive_control_nac':nac_control()}
    print(json.dumps(result,indent=2,sort_keys=True,ensure_ascii=False))

if __name__=='__main__':
    main()
