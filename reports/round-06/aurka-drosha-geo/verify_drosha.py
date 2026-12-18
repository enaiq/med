#!/usr/bin/env python3
"""Reproduce the two original-figure comparisons from publicly archived metadata, pixels and track windows."""
import argparse,pathlib,sys,hashlib,urllib.request,collections,json,re
import cv2,numpy as np
from scipy.ndimage import uniform_filter1d
H=pathlib.Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--fig3',type=pathlib.Path);arg=ap.parse_args()
src='https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41422-020-00397-2/MediaObjects/41422_2020_397_Fig3_HTML.png'
b=arg.fig3.read_bytes() if arg.fig3 else urllib.request.urlopen(urllib.request.Request(src,headers={'User-Agent':'Mozilla/5.0'}),timeout=60).read()
sha=hashlib.sha256(b).hexdigest();assert sha=='d0b4c2d4d62392f77b1ea48831094f4f97181e99bbd681c0c1bb921eb3d2a4be'
im=cv2.imdecode(np.frombuffer(b,'uint8'),cv2.IMREAD_COLOR);assert im.shape[:2]==(2353,1945)
q=json.loads((H/'geo-records.json').read_text());a={t['accession']:t for t in q};z=json.loads((H/'track-evidence.json').read_text())
get=lambda i,k:[v for x,v in a[i]['fields'] if x==k]
d=collections.Counter((r['!Sample_organism_ch1'],r['!Sample_source_name_ch1']) for r in z['samples'])
assert set(get('GSE29714','!Series_sample_id'))=={x['sample_id'] for x in z['samples']}
assert d==collections.Counter({('Homo sapiens','HEK293T'):6,('Mus musculus','whole brain'):5})
assert set(get('GSE60213','!Series_sample_id'))=={'GSM1467744','GSM1467745','GSM1467746'}
g = {i:get(i,'!Sample_title')[0] for i in get('GSE60213','!Series_sample_id')}
assert g['GSM1467744']=='IgG control'
def test_fig3b():
    B,G,R=cv2.split(im.astype('int16'));roi=(727,119,1301,237);x,y,X,Y=roi;dd=136; table=[]
    def strip(m):
      a=m[y:Y,x:X].copy();b=m[y+dd:Y+dd,x:X].copy()
      # Omit a fixed upper-right rectangle covering the legend color marker.
      for v in (a,b):v[:30,1275-x:]=0
      return a,b
    def dc(a):return np.where(a.any(axis=0),a.shape[0]-np.argmax(a,axis=0),0)
    for threshold in (45,60,80):
      aa,bb=strip((B>120)&(B-R>threshold)&(B-G>threshold));ra,rb=strip((R>115)&(R-B>threshold)&(R-G>threshold))
      ni,nu=int((aa&bb).sum()),int((aa|bb).sum());ri,ru=int((ra&rb).sum()),int((ra|rb).sum())
      pe=float(np.corrcoef(dc(aa),dc(bb))[0,1])
      table.append({'color_difference_threshold':threshold,'blue_intersection_pixels':ni,'blue_union_pixels':nu,'blue_IoU':ni/nu,'blue_column_depth_Pearson':pe,'red_intersection_pixels':ri,'red_union_pixels':ru,'red_IoU':ri/ru})
    return dict(crop_first_xyxy=roi,second_shift_y_px=dd,masked_upper_right_rectangle=[1275,119,1301,149],comparisons=table)
C={'human':dict(rect=(1235,1858,1985,2110),excluded=[(1370,1381),(1831,1860)],interval=(31400550,31401850),orient=-1),'mouse':dict(rect=(1240,1861,2189,2315),excluded=[(1488,1499)],interval=(12934950,12935350),orient=1)}
def track(typ):
    f=C[typ];x,X,y,Y=f['rect'];B,G,R=cv2.split(im[y:Y+1,x:X].astype(np.int16));masks=[(R>105)&(R-G>42)&(R-B>42),(B>105)&(B-R>42)&(B-G>42)]
    bad=np.zeros(X-x,bool)
    for a,b in f['excluded']:bad[max(0,a-x):min(X-x,b-x)]=True
    tt=[];g0,g1=f['interval'];ref=np.arange(g0-100,g1+100);n=ref.size
    projected_shift=0 if typ=='human' else 12934800-12864555
    samples=[u for u in z['samples'] if (u['!Sample_organism_ch1']=='Homo sapiens')==(typ=='human')]
    for m in masks:
      a=Y-y-np.argmax(m,axis=0);a[~m.any(axis=0)]=0;tt.append(a)
    rows=[]
    for u in samples:
      p=np.zeros(n)
      for s,t,v in u['window']['coverage_intervals']:
       s+=projected_shift;t+=projected_shift
       if t>ref[0] and s<ref[-1]+1:p[max(0,s-ref[0]):min(n,t-ref[0])]=v
      c=uniform_filter1d(p,50,mode='nearest')
      axis=(np.arange(len(bad))+.5)/len(bad)
      ret={}
      for name,orientation in [('strand_aligned',f['orient']),('reverse_direction_control',-f['orient'])]:
       q=np.interp(g0+(g1-g0)*(axis if orientation==1 else (1-axis)),ref,c)
       ret[name]={key:float(np.corrcoef(h[~bad],q[~bad])[0,1]) for key,h in zip(('red_IP','blue_input'),tt)}
      rows.append({'sample':u['sample_id'],'reported_GEO_title':u['!Sample_title'],**ret})
    return {'crop_x0_x1_y0_y1':f['rect'],'strip_exclusions_x':f['excluded'],'published_interval':f['interval'],'data_shift_to_published_build':projected_shift,'direction':f['orient'],'box_mean_bp':50,'fitted_horizontal_shift_bp':0,'correlations':rows}
out={'doi':'10.1038/s41422-020-00397-2','figure3_archive':{'url':src,'sha256':sha},'fig3b_metadata':g,'fig3o_metadata':[{ 'species':k[0],'source':k[1],'count':n} for k,n in d.items()],'fig3b_blue_control_image_match':test_fig3b(),'fig3o_fixed_track_checks':{'human':track('human'),'mouse':track('mouse')}}
print(json.dumps(out,ensure_ascii=False,indent=2))
