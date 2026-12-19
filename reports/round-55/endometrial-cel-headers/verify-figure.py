#!/usr/bin/env python3
import argparse,collections,hashlib,itertools,json,urllib.request
from pathlib import Path
from PIL import Image
URL='https://journals.plos.org/plosone/article/figure/image?size=large&id=10.1371/journal.pone.0342333.g001'
SHA='85707d9a6638e34e21f778b1b91422cb82927871d9132f09ae08e9e8abf5a625'
p=argparse.ArgumentParser();p.add_argument('--figure',type=Path,default=Path('Wu-Fig1.png'));p.add_argument('--download',action='store_true');a=p.parse_args()
if not a.figure.is_file() and a.download:urllib.request.urlretrieve(URL,a.figure)
raw=a.figure.read_bytes()
assert hashlib.sha256(raw).hexdigest()==SHA, 'publication image differs from audited version'
im=Image.open(a.figure).convert('RGB')
assert im.size==(1967,2615)
def color(rgb):
 r,g,b=rgb
 if r>240 and 60<g<195 and 60<b<195:return 'pink_Tumor'
 if r<75 and g>175 and b>175:return 'cyan_Normal'
 return ''
d={}
for y in range(1152,1175,2):
 v=[color(im.getpixel((x,y))) for x in range(750,1559)]
 c=collections.Counter(x for x,_ in itertools.groupby(v) if x)
 d[str(y)]=dict(c)
assert all(x=={'pink_Tumor':41,'cyan_Normal':59} for x in d.values())
print(json.dumps({'source_url':URL,'source_sha256':SHA,'size_px':im.size,'x_half_open':[750,1559],
 'runs_per_row':d,'article_Methods_cohorts':{'GSE63678':[7,5],'GSE106191':[28,33],'GSE115810':[24,3]},
 'Methods_order':['Tumor','Normal'],'Methods_totals':[59,41]},indent=2,sort_keys=True))
