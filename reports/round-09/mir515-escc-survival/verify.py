#!/usr/bin/env python3
"""Reproduce Hu et al. Fig. 1g/h from publisher PDF and original figure PNG."""
import argparse,hashlib,io,json,urllib.request
from pathlib import Path
import fitz
import numpy as np
from PIL import Image
from scipy.stats import chi2_contingency

ART='10.1038/s41392-020-00275-8'
PMC='https://pmc-oa-opendata.s3.amazonaws.com/PMC7693265.1/'
S={
 'article.pdf':('https://www.nature.com/articles/s41392-020-00275-8.pdf','24a92a78546502da66e903b60fc75b652e426f9fabf096110051709106e3d692'),
 'article-pmc.pdf':(PMC+'PMC7693265.1.pdf','24a92a78546502da66e903b60fc75b652e426f9fabf096110051709106e3d692'),
 'figure1.png':('https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41392-020-00275-8/MediaObjects/41392_2020_275_Fig1_HTML.png','2cbef45977da5e822e4bcc0857f4b1fe0b13f605a6d7de05fe126e1265cf84fc')
}
# Independently transcribed from Table 1; each row is [low, high] counts.
TABLE={
 'age':([[17,2],[62,19]],'0.212'),
 'sex':([[20,6],[59,15]],'0.762'),
 'T_stage':([[10,6],[69,15]],'0.077'),
 'N_stage':([[30,15],[49,6]],'0.006'),
 'M_stage':([[79,21],[0,0]],'1.00'),
 'grade':([[54,19],[25,2]],'0.042'),
 'stage':([[32,16],[47,5]],'0.003')
}

def get(n,cache):
 url,sha=S[n];p=cache/n
 if p.is_file():b=p.read_bytes()
 else:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=45) as r:b=r.read()
 if hashlib.sha256(b).hexdigest()!=sha:raise ValueError('Source bytes changed: '+n)
 if not p.is_file():p.write_bytes(b)
 return b

def calibration(image, version):
 a=np.asarray(Image.open(io.BytesIO(image)).convert('RGB'),dtype=np.int16)
 r,g,b=a.transpose(2,0,1)
 gray=a.max(axis=2)<144
 group={'high_red':(r-g>32)&(r-b>20)&(r>90),
        'low_blue':(b-r>16)&(b-g>12)&(b>70)}
 # Bounds use dark tick-center ink, and color masks use only the plot interior near
 # a 50% horizontal axis level. Separate anchors for the publisher PNG and PDF raster.
 if version=='PNG':
  tick0x=(1261,1272);tick120x=(1702,1712);x_rows=(1798,1807)
  tick100y=(1318,1326);tick0y=(1765,1773);y_cols=(1231,1240)
 else:
  tick0x=(1227,1237);tick120x=(1668,1679);x_rows=(1016,1025)
  tick100y=(537,546);tick0y=(983,993);y_cols=(1197,1205)
 def center(v,off):
  if v.max()==0:raise ValueError('Axis not identified')
  return float(np.flatnonzero(v==v.max()).mean()+off)
 def ax(z):return center(gray[x_rows[0]:x_rows[1],z[0]:z[1]].sum(axis=0),z[0])
 def ay(z):return center(gray[z[0]:z[1],y_cols[0]:y_cols[1]].sum(axis=1),z[0])
 x0,x120,y100,y0=ax(tick0x),ax(tick120x),ay(tick100y),ay(tick0y)
 y50=(y100+y0)/2
 out={'dimensions_col_row':list(a.shape[:2][::-1]),'x_0':x0,'x_120':x120,'y_100pct':y100,'y_0pct':y0,'y_50pct':y50}
 for k,m in group.items():
  i,j=round(y50)-3,round(y50)+4
  v,w=int(x0),int(x120)
  yy,xx=np.where(m[i:j,v:w])
  if not len(xx):raise ValueError(f'No curve at 50%: {k}')
  def month(px):return 120*(px-x0)/(x120-x0)
  out[k]={'qualifying_pixel_count':len(xx),'sampled_y_bounds':(i,j),'x_median':float(np.median(xx+v)),
          'x_range_all_pixels':(int(xx.min()+v),int(xx.max()+v)),
          'months_at_50pct':month(float(np.median(xx+v))),
          'months_range_of_sampled_pixels':[month(int(xx.min()+v)),month(int(xx.max()+v))]}
 return out

def vector_bars(page):
 colors={'negative':(0.289,0.550,0.770),'weak':(.889,.482,.232),
         'moderate':(.617,.627,.628),'strong':(.478,.728,.387)}
 bars={'adjacent_70':{},'tumor_100':{}}
 for path in page.get_drawings():
  fill=path.get('fill')
  if fill is None:continue
  k=next((k for k,v in colors.items() if len(fill)==3 and max(abs(x-y) for x,y in zip(fill,v))<.004),None)
  if k is None:continue
  for q in path['items']:
   if q[0]!='re':continue
   r=q[1]
   if not(406<r.y0<480 and r.width>18):continue
   group='adjacent_70' if 233<r.x0<236 else 'tumor_100' if 284<r.x0<287 else None
   if group:bars[group][k]=[float(x) for x in r]
 for label,w in bars.items():
  assert set(w)==set(colors),label
  total=max(r[3] for r in w.values())-min(r[1] for r in w.values())
  frac={k:(d[3]-d[1])/total for k,d in w.items()}
  bars[label]={'paths_pdf_xyxy':w,'bar_height_pdf_pt':total,'category_percent':{k:v*100 for k,v in frac.items()},
    'moderate_plus_strong_percent':100*(frac['moderate']+frac['strong']),
    'number_equal_to_combined_bar_percent':int(label.split('_')[-1])*(frac['moderate']+frac['strong'])}
 return bars

def table():
 out={}
 for k,(v,shown_p) in TABLE.items():
  col=[sum(row[i] for row in v) for i in range(2)]
  d={'counts_low_high':v,'totals_low_high':col,'reported_p':shown_p}
  if all(sum(row)>0 for row in v):
   d['pearson_chi_square_p']=float(chi2_contingency(v,correction=False).pvalue)
  out[k]=d
 return out

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--cache',type=Path,default=Path('.mir515-source'))
 a=p.parse_args();a.cache.mkdir(exist_ok=True,parents=True)
 data={k:get(k,a.cache) for k in S}
 doc=fitz.open(stream=data['article.pdf'],filetype='pdf');page=doc[2]
 imgs=page.get_images(full=True)
 if len(imgs)!=1:raise ValueError('Unexpected embedded figure objects')
 im=doc.extract_image(imgs[0][0])
 out={'doi':ART,'original_sources':{k:{'url':u,'sha256':h} for k,(u,h) in S.items()},'pdf_fig1_1based_page':3,
      'pdf_embedded_figure_image_sha256':hashlib.sha256(im['image']).hexdigest(),'pdf_embedded_figure_image_xref':imgs[0][0],
      'reported_median_months_results':{'high':57.0,'low':22.4},'figure1h_median_estimates':{
       'publisher_png':calibration(data['figure1.png'],'PNG'),'embedded_pdf_raster':calibration(im['image'],'PDF')},
      'figure1g_vector_geometry':vector_bars(page),'table1_independent_column_totals':table()}
 print(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
if __name__=='__main__':main()
