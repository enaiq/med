#!/usr/bin/env python3
"""Read only aggregate MDM proportions and design bounds from published figure pixels."""
import argparse,hashlib,itertools,json,urllib.request
from pathlib import Path
from collections import Counter
import numpy as np
from scipy import stats
from PIL import Image

src='https://pmc-oa-opendata.s3.amazonaws.com/PMC9903136.1/fimmu-14-1028775-g003.jpg'
expected='cbe3ccaa3cdf44c7ad634e2f1dbb132bac34d88a44ee63c436e1a10a7dada063'
parser=argparse.ArgumentParser()
parser.add_argument('--figure',type=Path,default=Path('AGE-Fig3.jpg'))
parser.add_argument('--download',action='store_true'); args=parser.parse_args()
if not args.figure.is_file() and args.download:urllib.request.urlretrieve(src,args.figure)
assert hashlib.sha256(args.figure.read_bytes()).hexdigest()==expected
im=np.asarray(Image.open(args.figure).convert('RGB'))
assert im.shape==(617,708,3)
# Original Fig. 3D, 0-based coordinates. A stacked bar is a high-color column over this vertical span.
crop=im[275:506,4:296]
indicator=(np.ptp(crop,axis=2)>30).sum(0)>190
bars=[list(z) for k,z in itertools.groupby(range(4,296),key=lambda x:indicator[x-4]) if k]
assert [len(bars[:10]),len(bars[10:])]==[10,13] and bars[9][-1]<132<bars[10][0]
# Ordered source groups are read from Fig. 3D's public axis prefixes and checked against published Table 1.
# Human specimen keys are never printed by this script.
groups=np.array([3,3,3,3,3,5,4,1,1,1,3,3,2,2,2,2,2,2,4,4,4,4,1])
old=np.r_[np.zeros(10,dtype=bool),np.ones(13,dtype=bool)]
expected_n={1:[3,1],2:[0,6],3:[5,2],4:[1,4],5:[1,0]}
assert {g:[int(sum((groups==g)&~old)),int(sum((groups==g)&old))] for g in expected_n}==expected_n
def heights(dx=0,r_min=170,g_max=135,b_max=130):
 values=[]
 for b in bars:
  xc=b[len(b)//2]+dx
  r,g,w=im[275:506,xc].T.astype(int)
  red=(r>r_min)&(g<g_max)&(w<b_max)&((r-g)>60)
  last=int(np.flatnonzero(red)[-1])
  assert last>=len(red)-4
  i=last
  while i>=0 and red[i]:i-=1
  values.append((last-i)/len(red))
 return np.array(values)
def point(values):
 keep=[g for g,c in expected_n.items() if c[0] and c[1]]
 cfg=[]; rs={}
 for g in keep:
  ids=np.flatnonzero(groups==g); a,o=expected_n[g]
  r1=values[ids][~old[ids]];r2=values[ids][old[ids]]
  weight=a*o/(a+o);coef=float(r2.mean()-r1.mean())
  rs[g]={'adult_n':a,'aged_n':o,'adult_mean':float(r1.mean()),'aged_mean':float(r2.mean()),'aged_minus_adult':coef}
  cand=list(itertools.combinations(ids,o))
  dif=[float(values[list(z)].mean()-values[sorted(set(ids)-set(z))].mean()) for z in cand]
  cfg.append((weight,coef,dif))
 w=sum(x[0] for x in cfg); observed=sum(z*c for z,c,_ in cfg)/w
 distrib=np.array([sum(q*d for (q,_,_),d in zip(cfg,d))/w for d in itertools.product(*(d for _,_,d in cfg))])
 full=stats.ttest_ind(values[old],values[~old],equal_var=False)
 return {'adult_n':int(sum(~old)), 'aged_n':int(sum(old)),
    'adult_mean':float(values[~old].mean()),'aged_mean':float(values[old].mean()),
    'unweighted_aged_minus_adult':float(values[old].mean()-values[~old].mean()),
    'unstratified_Welch_p_for_the_digitized_immune_fraction':float(full.pvalue),
    'group_level_means':rs,'fixed_group_age_effect':observed,'permutation_assignments':len(distrib),
    'exact_two_sided_within_source_permutation_p':float(np.mean(np.abs(distrib)>=abs(observed)-1e-12))}
base=point(heights())
a=[]
for dx in (-2,-1,0,1,2):
 for g in (125,135,145):
  a.append(point(heights(dx=dx,g_max=g)))
print(json.dumps({'figure':src,'sha256':expected,'ordinates':'MDM fraction among immune cells in Fig.3D',
 'source_group_number_to_published_age_counts':expected_n,'main':base,'pixel_threshold_and_horizontal_sensitivity':
 {k:[min(y[k] for y in a),max(y[k] for y in a)] for k in ('unweighted_aged_minus_adult','fixed_group_age_effect','exact_two_sided_within_source_permutation_p')}},
 sort_keys=True,indent=2,allow_nan=False))
