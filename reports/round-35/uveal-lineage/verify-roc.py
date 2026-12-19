#!/usr/bin/env python3
"""Read two published ROC staircases on the published 11×18 case-control lattice."""
import argparse, hashlib, json
from pathlib import Path
from urllib.request import Request, urlopen
from PIL import Image

B='https://pmc-oa-opendata.s3.amazonaws.com/PMC11287857.1/'
S={
 'sun-f6.jpg': dict(panel='Fig6E SVM external',url=B+'12967_2024_5421_Fig5_HTML.jpg',
                   sha256='c274d7b8cbc2993227e9c8da7c31af2a4273e07fb82a698bebbff6b7e7e0c2a9',
                   size=[800,1016],y_axis=[956,713],
                   first_last_x=[258,605],
                   horizontal_probes=[(274,849),(306,808),(337,795),(400,754),(526,727)],
                   vertical_probes=[(258,905),(290,828),(322,801),(353,775),(448,742),(606,720)],
                   printed_auc=.813),
 'sun-f7.jpg': dict(panel='Fig7E CNN external',url=B+'12967_2024_5421_Fig6_HTML.jpg',
                   sha256='adef6f67397464da9474ee85edff7dc922cdd7ff23d3a0e031db348235cefdad',
                   size=[765,1016],y_axis=[956,723],
                   first_last_x=[485,718],
                   horizontal_probes=[(495,853),(526,840),(569,762),(610,749),(655,736),(700,723)],
                   vertical_probes=[(485,913),(506,845),(548,806),(591,754),(633,742),(675,730)],
                   printed_auc=.798)
}

def scan(im,px,py,axis):
    ran=range(-7,8)
    if axis=='y':
        v=[sum(im.getpixel((px+i,py+j)) for i in range(-5,6))/11 for j in ran]
        k=py
    else:
        v=[sum(im.getpixel((px+j,py+i)) for i in range(-4,5))/9 for j in ran]
        k=px
    j=min(range(len(v)),key=v.__getitem__)
    assert v[j]<70
    return [k+ran[j],round(v[j],3)]

def image_job(k,s,cache):
    f=cache/k
    if not f.exists():
        with urlopen(Request(s['url'],headers={'User-Agent':'Mozilla/5.0','Accept-Encoding':'identity'}),timeout=45) as r:
            f.write_bytes(r.read())
    assert hashlib.sha256(f.read_bytes()).hexdigest()==s['sha256']
    with Image.open(f) as im:
        assert list(im.size)==s['size']
        im=im.convert('L')
        ylog=[scan(im,*p,'y') for p in s['horizontal_probes']]
        xlog=[scan(im,*p,'x') for p in s['vertical_probes']]
    y0,y1=s['y_axis'];x0,x1=s['first_last_x']
    x=[q[0] for q in xlog]
    if x[-1]!=x1:x.append(x1)
    y=[q[0] for q in ylog]
    u=[round(11*(q-x0)/(x1-x0)) for q in x];v=[round(18*(y0-q)/(y0-y1)) for q in y]
    assert len(u)==len(v)+1 and (u[0],u[-1])==(0,11)
    assert max(abs(x0+k/11*(x1-x0)-p) for k,p in zip(u,x))<3
    assert max(abs(y0-k/18*(y0-y1)-p) for k,p in zip(v,y))<3
    auc_n=sum((b-a)*y for a,b,y in zip(u,u[1:],v))
    auc=auc_n/(11*18)
    assert round(auc,3)==s['printed_auc']
    return {**s,'y_px_and_mean_luminance':ylog,'x_px_and_mean_luminance':xlog,
            'false_positive_axis_ticks_in_units_of_one_11th':u,
            'true_positive_heights_in_units_of_one_18th':v,
            'favorable_score_pairs':auc_n,'all_score_pairs':198,'auc_recovered':auc}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=Path('./_cache'))
    p.add_argument('--out',type=Path,default=Path('./roc-figure-results.json'))
    a=p.parse_args();a.cache.mkdir(exist_ok=True,parents=True)
    out={k:image_job(k,s,a.cache) for k,s in S.items()}
    lattice=[.727,.833]
    poss={str(n):{str(x):[k for k in range(n+1) if round(k/n,3)==x] for x in lattice} for n in (11,18,23,69)}
    assert poss['11']['0.727']==[8] and poss['18']['0.833']==[15]
    assert not any(poss[str(n)][str(x)] for n in (23,69) for x in lattice)
    out['Fig7E_printed_operating_point']={'threshold':.227,'specificity':.727,'sensitivity':.833,'compatible_integer_numerators':poss}
    a.out.write_text(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
