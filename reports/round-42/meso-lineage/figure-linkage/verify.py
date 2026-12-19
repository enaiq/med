#!/usr/bin/env python3
"""Read aggregate figure matches from the publisher PDF and anonymous supplemental times."""
import argparse, hashlib, json, subprocess, tempfile, urllib.request
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage
from scipy.stats import chi2
import xlrd
HERE=Path(__file__).resolve().parent

def sha(b):return hashlib.sha256(b).hexdigest()
def get(cache,s,offline):
    f=cache/s['file']
    if not f.exists():
        if offline:raise FileNotFoundError(f)
        cache.mkdir(parents=True,exist_ok=True)
        with urllib.request.urlopen(s['url'],timeout=90) as a:f.write_bytes(a.read())
    b=f.read_bytes()
    if sha(b)!=s['sha256']:raise ValueError('Different source digest: '+s['file'])
    return f,b
def points(image, box, minsize):
    a=np.asarray(image.crop(box).convert('RGB'),dtype=np.int16)
    r,g,b=a.transpose(2,0,1)
    p=[]
    for state,m in enumerate(((g-r>40)&(g-b>40),(r-g>90)&(r-b>70))):
        m[:,:70]=False # exclude the two legend dots
        labels,n=ndimage.label(m)
        nn=np.bincount(labels.ravel())
        xy=ndimage.center_of_mass(m,labels,list(range(1,n+1)))
        p.extend((float(x),float(y),state) for i,(y,x) in enumerate(xy,1) if nn[i]>=minsize)
    return np.array(sorted(p)).T
def logrank(t,e,h):
    u=v=0.
    for a in np.unique(t[e==1]):
        ar=t>=a;ev=(t==a)&(e==1);N=int(ar.sum());D=int(ev.sum());T=int((ar&h).sum())
        u+=int((ev&h).sum())-D*T/N
        if N>1:v+=D*T*(N-T)*(N-D)/(N*N*(N-1))
    return float(chi2.sf(u*u/v,1))
def run(pdf,workbook):
    with tempfile.TemporaryDirectory() as d:
        f=Path(d)/'fig'
        subprocess.run(['pdfimages','-f','5','-l','5','-png',str(pdf),str(f)],check=True)
        obj=Image.open(Path(d)/'fig-000.png')
        assert obj.size==(2008,1341)
        k=(1120,790,1900,1000);l=(1120,1070,1900,1285)
        x,y,status=points(obj,k,8)
        X,Y,grp=points(obj,l,4)
    assert len(x)==len(X)==39 and [int(sum(status==s)) for s in (0,1)]==[8,31]
    assert grp.tolist()==[0]*19+[1]*20
    # Both source panels label their x axes in increasing risk-score order.
    x_error=np.abs(np.polyval(np.polyfit(x,X,1),x)-X)
    assert x_error.max()<np.median(np.diff(x))/4
    w=xlrd.open_workbook(file_contents=workbook).sheet_by_name('geo.others.multiInput1')
    # Only time and binary event status are parsed. Workbook sample codes are not read here.
    source=[(float(w.cell_value(i,1)),int(w.cell_value(i,2))) for i in range(1,w.nrows)]
    assert len(source)==39
    reconstructed=np.empty(39,dtype=float)
    for s in (0,1):
        loc=np.where(status==s)[0]
        loc=loc[np.argsort(y[loc],kind='stable')[::-1]]
        reconstructed[loc]=sorted(t for t,e in source if e==s)
    fit=np.polyfit(reconstructed,y,1)
    resid=np.abs(np.polyval(fit,reconstructed)-y)
    p=logrank(reconstructed,status,grp==1)
    assert np.median(resid)<0.1 and resid.max()<2.5
    assert format(p,'.3g')=='0.0459'
    times=[0,12,24,36]
    rr=[[int(((reconstructed>=t)&(grp==s)).sum()) for t in times] for s in (1,0)]
    printed=[[20,8,3,2],[19,11,7,1]]
    page=subprocess.check_output(['pdftotext','-f','5','-l','5','-layout',str(pdf),'-'],text=True)
    tokens=[' '.join(a.split()) for a in page.splitlines()]
    assert all(' '.join(map(str,a)) in ' '.join(tokens) for a in printed)
    assert any('P=4.59e−02' in a or 'P=4.59e-02' in a for a in tokens)
    boundaries={str(n):logrank(reconstructed,status,np.arange(39)>=n) for n in (18,19,20)}
    return {'coordinates_origin':'upper left of the PDF page 5 raster, before crop',
            'embedded_pixel_size':[2008,1341],'K_crop_xyxy':list(k),'L_crop_xyxy':list(l),
            'K_count':len(x),'K_death_censor_counts':[31,8],
            'L_high_low_counts':[20,19],'matched_K_L_by_x_order_count':39,
            'K_to_L_x_alignment_max_absolute_pixels':round(float(x_error.max()),9),
            'survival_pixel_slope_per_source_month':round(float(fit[0]),9),
            'absolute_time_axis_match_residual_pixels':
                {'median':round(float(np.median(resid)),9),'maximum':round(float(resid.max()),9),
                 'count_within_1_pixel':int((resid<=1).sum())},
            'reconstructed_group_events_high_low':[int(sum(status[grp==s]==1)) for s in (1,0)],
            'plotted_Figure1I_p':.0459,'colors_and_rank_reconstructed_logrank_p':p,
            'adjacent_split_controls_by_low_group_count':boundaries,
            'time_axis_years':[0,1,2,3],
            'printed_high_low_risk_table':printed,'reconstructed_high_low_risk_table':rr,
            'printed_pooled_risk':list(map(sum,zip(*printed))),
            'reconstructed_pooled_risk':list(map(sum,zip(*rr)))}
def main():
    p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=HERE/'cache');p.add_argument('--offline',action='store_true');p.add_argument('--out',type=Path)
    a=p.parse_args()
    src=json.loads((HERE/'sources.json').read_text())
    tmp={s['file']:get(a.cache,s,a.offline) for s in src['inputs']}
    r=run(tmp['atm.pdf'][0],tmp['zhou-table2.xls'][1]);z=json.dumps(r,ensure_ascii=False,sort_keys=True,indent=2)+'\n'
    if a.out:a.out.write_text(z)
    else:print(z,end='')
if __name__=='__main__':main()
