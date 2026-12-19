#!/usr/bin/env python3
import argparse,hashlib,subprocess
import cv2,fitz
from openpyxl import load_workbook
import csv,json,gzip,math,re,warnings
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import io, stats
from scipy.spatial import distance,ConvexHull
from threadpoolctl import threadpool_limits
threadpool_limits(1)
genes=('APOE','NCF1')
def extreme(xy):
 h=ConvexHull(xy)
 return float(distance.pdist(xy[h.vertices]).max())
def dsummary(a,b,ratio):
 d=distance.cdist(a,b)
 all_=float(d.mean());nn=float((d.min(1).mean()+d.min(0).mean())/2)
 return dict(mean_all_fullres_px=all_,mean_nn_symmetric_fullres_px=nn,
             mean_all_um=all_*ratio,mean_nn_symmetric_um=nn*ratio)
def run(x):
 S=x.parent
 key=x.name.split('_visium')[0];p=lambda suffix:S/f'{key}_visium_{suffix}.gz'
 with gzip.open(p('features.tsv'),'rt') as f:
  geneidx={r[1]:i for i,r in enumerate(csv.reader(f,delimiter='\t')) if r[1] in genes}
 with gzip.open(p('barcodes.tsv'),'rt') as f:
  codes=[r[0] for r in csv.reader(f,delimiter='\t')]
 with gzip.open(p('tissue_positions_list.csv'),'rt') as f:
  position_rows=list(csv.reader(f))
  spots={r[0]:(int(r[1]),int(r[5]),int(r[4])) for r in position_rows}
 with gzip.open(p('scalefactors_json.json'),'rt') as f:
  scal=json.load(f)
 rows=np.array([spots[c] for c in codes])
 with gzip.open(x,'rb') as f:
  mat=io.mmread(f).tocsr()
 assert mat.shape[1]==len(codes)
 assert set(geneidx)==set(genes)
 elig=np.nonzero(rows[:,0]==1)[0]
 cords=np.float64(rows[elig,1:]); n=len(elig); w=int(np.ceil(.2*n))
 lib=np.asarray(mat[:,elig].sum(0)).ravel()
 expr=np.stack([mat[geneidx[g],elig].toarray().ravel() for g in genes])
 # The display spot diameter is not the physical barcode spot diameter.
 grid={(int(r[2]),int(r[3])):(int(r[5]),int(r[4])) for r in position_rows}
 assert len(grid)==len(spots)==4992
 pitch_directions=[]
 for dr,dc in ((0,2),(1,-1),(1,1)):
  ds=[math.dist(xy,grid[r+dr,c+dc]) for (r,c),xy in grid.items() if (r+dr,c+dc) in grid]
  pitch_directions.append(dict(offset=[dr,dc],n=len(ds),median_px=float(np.median(ds))))
 pitch=float(np.median([z['median_px'] for z in pitch_directions]))
 fac=100/pitch
 info={"sample":key,"N_matrix_columns":len(codes),"N_matrix_in_tissue":n,"top20_count":w,
       "N_spatial_in_tissue":sum(v[0]==1 for v in spots.values()),"N_spatial_all":len(spots),
       "fullres_spot_diameter_px":scal['spot_diameter_fullres'],"hires_rescale":scal['tissue_hires_scalef'],
       "center_pitch_nominal_um":100,"center_pitch_px":pitch,"center_pitch_directions":pitch_directions,
       "display_diameter_um_under_pitch_calibration":scal['spot_diameter_fullres']*fac,
       "raw_pixel_max_diameter_all_array":extreme(np.array([v[1:] for v in spots.values()])),
       "raw_pixel_max_diameter_in_tissue":extreme(np.array([v[1:] for v in spots.values() if v[0]==1])),
       "gene_positive_spots":{g:int((d>0).sum()) for g,d in zip(genes,expr)},
       "forced_zeros_if_exact_top_20":{g:max(0,w-int((d>0).sum())) for g,d in zip(genes,expr)},
       "summary":{}}
 for t,E in [('raw_count',expr),('CP10k',expr*10000/np.maximum(lib,1))]:
  by=[];bypos=[]
  for d in E:
   ix=np.argsort(-d,kind='stable')
   by.append(ix[:w]);bypos.append(ix[d[ix]>0][:w])
  with warnings.catch_warnings():
   warnings.simplefilter("ignore")
   info["summary"][t]={"top20_stable_including_zero_ties":dsummary(cords[by[0]],cords[by[1]],fac),
          "positive_subset_of_top20":dsummary(cords[bypos[0]],cords[bypos[1]],fac),
          "strictly_greater_than_80th_quantile_N":[int((a>np.quantile(a,.8)).sum()) for a in E]}
 # Geometry-only control using all usable spots. Nominal plate/section size is not a gene effect.
 src=np.array([v[1:] for v in spots.values() if v[0]==1])
 info['in_tissue_mean_all_pairs_um']=float(distance.pdist(src).mean()*fac)
 info['in_tissue_mean_all_pairs_px']=float(distance.pdist(src).mean())
 return info
def register(f,S):
 X=[(36,280),(304,547),(572,814),(838,1080)]
 Y=[(19,234),(254,464)]
 def norm(mask):
  y,x=np.where(mask)
  z=mask[y.min():y.max()+1,x.min():x.max()+1]
  return cv2.resize(z.astype(float),(96,96),interpolation=cv2.INTER_AREA)
 refs={};pcount={}
 for p in sorted(S.glob('*_visium_tissue_positions_list.csv.gz')):
  name=p.name.split('_visium')[0]
  with gzip.open(p,'rt') as g:
   rr=np.float32([[int(x[5]),int(x[4])] for x in csv.reader(g) if x[1]=='1'])
  pcount[name]=len(rr)
  x0,y0=rr.min(0);x1,y1=rr.max(0)
  d=.019*max(x1-x0,y1-y0)
  factor=380/(max(x1-x0,y1-y0)+2*d)
  coords=np.int32(np.rint((rr-[x0-d,y0-d])*factor))
  q=np.zeros((384,384),np.uint8)
  for x,y in coords:cv2.circle(q,(int(x),int(y)),3,255,-1)
  q=(cv2.GaussianBlur(q,(9,9),2.)>31)
  refs[name]=norm(q)
 def orientation(q,k):
  return np.rot90(q[:,::-1] if k>=4 else q,k%4)
 res=[]
 for ty,(y0,y1) in enumerate(Y,1):
  for tx,(x0,x1) in enumerate(X,1):
   im=f[y0:y1,x0:x1]
   v=(im.max(2)-im.min(2)).astype(np.uint8)
   # JPEG line-art is colored. Keep tissue after robustly filling the fine dot raster.
   m=(v>=18) | (im.mean(2)<135)
   m=(cv2.GaussianBlur((m*255).astype(np.uint8),(7,7),1.2)>35)
   q=norm(m)
   cand=[]
   for name,a in refs.items():
    for k in range(8):
     b=orientation(a,k)
     i=(2*np.minimum(b,q).sum())/(b.sum()+q.sum())
     r=np.corrcoef(b.flat,q.flat)[0,1]
     cand.append((float(i),float(r),name,k))
   cand.sort(reverse=True)
   by={}
   for i,r,name,k in cand:
    by.setdefault(name,(i,r,k))
   vals=list(by.items())[:4]
   res.append(dict(row=ty,column=tx,roi=[x0,y0,x1,y1],top_unique=vals))
 assert len(refs)==16
 return res
def parse_series(p):
 lines=p.read_text().splitlines()
 def get(k):
  prefix='!Series_'+k+' = '
  return [r[len(prefix):] for r in lines if r.startswith(prefix)]
 return {k:get(k) for k in ('type','sample_id','platform_id')}

def bars(im):
 # In native Fig. 4i, background chart lines also give a 2000-unit/80-px calibration.
 xcols=[792,825,857,890,922,956,987,1020]
 yprofiles=[]
 baseline=1794
 # Detect bar color within an interior vertical column; R,G,B arrangement converted by cv2.
 for i,x in enumerate(xcols):
  z=im[1490:baseline,x].astype(int)
  k=(z[:,0]-z[:,2]>35) if i>=4 else (z[:,2]-z[:,0]>50)
  rr=np.flatnonzero(k)
  yprofiles.append(int(rr[0])+1490)
 return dict(xcols=xcols,bar_top_native_y=yprofiles,baseline_y=baseline,
             height_units_from_80pixels_per_2000=[round((baseline-y)*25) for y in yprofiles])

def contains_roles(doc):
 def flat(page):
  return ' '.join(doc[page-1].get_text().split())
 source=flat(3)
 assert 'GSE60542' in source and 'acquiring single-cell RNA sequencing' in source.replace('acquiring ', 'acquiring ')
 ret={'section_2_1_pdf_page':3}
 for page in (3,5,12,17):
  t=flat(page).casefold()
  ret[str(page)]={q:t.find(q) for q in ('potential ligand','upstream ligand','downstream target','as a receptor','as a ligand')}
 assert 'upstream ligand' in flat(5).casefold() and 'downstream target' in flat(5).casefold()
 assert 'candidate ligands' in flat(12).casefold() and 'downstream target' in flat(12).casefold()
 assert 'apoe (as a receptor)' in flat(17).casefold() and 'ncf1 (as a ligand)' in flat(17).casefold()
 return ret

def parse_supp(path):
 w=load_workbook(path,read_only=True,data_only=True)
 s=next(w[x] for x in w.sheetnames if x.strip()=='Table S1')
 a=list(s.iter_rows(min_row=3,max_row=19,min_col=1,max_col=2,values_only=True))
 out={str(k):str(v) for k,v in a if k and v}
 return dict(sheet=s.title,range='A3:B19',region_rows=len(out),unique_subject_codes=len(set(out.values())),
             PTC5_ATC4_same_code=out['PTC-5']==out['ATC-4'])

def main():
 p=argparse.ArgumentParser()
 p.add_argument('--cache',type=Path,default=Path('thyroid-paper-cache'))
 p.add_argument('--offline',action='store_true')
 p.add_argument('--output',type=Path,default=Path('reproduced.json'))
 a=p.parse_args()
 urls=json.loads(Path(__file__).with_name('sources.json').read_text())
 a.cache.mkdir(parents=True,exist_ok=True)
 def get(t):
  n,url=t
  h=a.cache/n
  if not h.is_file():
   if a.offline: raise FileNotFoundError(h)
   tmp=h.with_suffix(h.suffix+'.partial')
   subprocess.run(['curl','-fLsS','--retry','2','--max-time','240','-A','Mozilla/5.0','-o',str(tmp),url],check=True)
   tmp.replace(h)
  return n,dict(bytes=h.stat().st_size,sha256=hashlib.sha256(h.read_bytes()).hexdigest())
 with ThreadPoolExecutor(4) as e: provenance=dict(e.map(get,urls.items()))
 cv2.setNumThreads(1)
 d=fitz.open(a.cache/'APOE-NLMversion.pdf')
 image=d.extract_image(152)
 native=cv2.imdecode(np.frombuffer(image['image'],np.uint8),1)
 assert image['width']==1417 and image['height']==1846 and d[12].get_image_rects(152)
 allspots=register(native,a.cache)
 figpub=cv2.imread(str(a.cache/'APOE-Fig4-publisher.png'))
 assert figpub.shape==native.shape
 chart=bars(figpub)
 files=sorted(a.cache/k for k in urls if k.endswith('_visium_matrix.mtx.gz'))
 assert len(files)==8
 with ThreadPoolExecutor(3) as e: sections=list(e.map(run,files))
 sectname={row['sample']:row for row in sections}
 n2=sectname['GSM7980861_N-2']
 assert min(chart['height_units_from_80pixels_per_2000'][4:])>n2['raw_pixel_max_diameter_all_array']
 distances={}
 for mode in ('raw_count','CP10k'):
  by_unit={}
  for mode2 in ('top20_stable_including_zero_ties','positive_subset_of_top20'):
   by_unit[mode2]={}
   for unit in ('mean_all_fullres_px','mean_all_um','mean_nn_symmetric_fullres_px','mean_nn_symmetric_um'):
    r=[[j['summary'][mode][mode2][unit] for j in sections if int('_N-' in j['sample'])==idx] for idx in (0,1)]
    x,y=r
    by_unit[mode2][unit]={'T':x,'N':y,'median_T':float(np.median(x)),'median_N':float(np.median(y)),
      'median_T_minus_N':float(np.median(x)-np.median(y)),
      'two_sided_exact_mann_whitney_P':stats.mannwhitneyu(x,y,method='exact',alternative='two-sided').pvalue}
  distances[mode]=by_unit
 ser={k:{'types':v['type'],'samples_total':len(v['sample_id']),
               'platforms':v['platform_id']} for k,v in [
               (g,parse_series(a.cache/(g+'.soft'))) for g in ('GSE60542','GSE250521')]}
 records=(a.cache/'GSE250521-gsm.soft').read_text().splitlines()
 titles=[line.split(' = ',1)[1] for line in records if line.startswith('!Sample_title = ')]
 # Classify GEO Series records by the official deposited per-GSM technology and sample group.
 ser['GSE250521']['sample_title_modality_counts']={suffix:sum(suffix in x.casefold() for x in titles) for suffix in ('visium','scrnaseq')}
 cyp=fitz.open(a.cache/'CYP2S1.pdf')
 img=cyp.extract_image(184)
 cyp_check={'pdf_page':8,'image_xref':184,'shape':[img['width'],img['height']],
            'image_sha256':hashlib.sha256(img['image']).hexdigest(),
            'boxes_on_native_pixels_approx':[[1706,1017,1845,1153],[1526,898,1664,1035]]}
 result=dict(source_hashes=provenance,su_printed_pages=contains_roles(d),series=ser,
  liao_supplement_region_positive_control=parse_supp(a.cache/'LiSpatial__mmc2.xlsx'),
  chart=chart,fig4_original={'xref':152,'pdf_page':13,
  'jpeg_sha256':hashlib.sha256(image['image']).hexdigest(),'native_wh':[image['width'],image['height']]},
  registration=allspots,expression_and_geometry_per_section=sections,distances=distances,
  cyp_schematic_control=cyp_check)
 a.output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')

if __name__ == '__main__':main()
