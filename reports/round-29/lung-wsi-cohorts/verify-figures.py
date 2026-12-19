#!/usr/bin/env python3
"""Verify source figure bytes and the conservative Fig.5E external LR PPV band."""
import hashlib,io,itertools,json,math
from concurrent.futures import ThreadPoolExecutor
from urllib.request import Request,urlopen
from PIL import Image

BASE='https://media.springernature.com/full/springer-static/image/art%3A10.1186%2Fs12885-026-16340-4/MediaObjects/12885_2026_16340_Fig{}_HTML.png'
SHA={5:'bdd2c5541c80b0527b40f777400cdbedb39473bf12dd3d68beb900db7d7820ad',
     6:'170eaf458fc22c36ba9e017c1dd65221646f33ede0a597fb904a15b79c5064c5'}
def read(n):
    u=BASE.format(n)
    with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=28) as r:
        b=r.read()
    assert hashlib.sha256(b).hexdigest()==SHA[n],n
    return n,(b,Image.open(io.BytesIO(b)).convert('RGB'))

with ThreadPoolExecutor() as ex:
    z=dict(ex.map(read,(5,6)))
B,M=z[5]
assert M.size==(1985,1597)
# Manual boxes in the unscaled original PNG: LR chart origin, printed 100% radius and magenta PPV dot center.
# The radius interval is deliberately wider than the approximately 112 px measured from the nominal ring.
CENTER=((839,841),(1363,1365))
MARK=((811,815),(1399,1404))
RAD=(109,116)
dx=[abs(a-b) for a,b in itertools.product(CENTER[0],MARK[0])]
dy=[abs(a-b) for a,b in itertools.product(CENTER[1],MARK[1])]
sc=((min(dx)**2+min(dy)**2)**.5/RAD[1],(max(dx)**2+max(dy)**2)**.5/RAD[0])
pix=M.getpixel((813,1401))
assert pix[0]>175 and pix[1]<50 and 95<pix[2]<170,pix
n=70;p=25
r=.778;s=.836
risk5={'triad_reproducing_matrix_ppv':7/17,'triad_reproducing_matrix_npv':51/53,
       'point_estimate_ppv_if_published_prevalence_and_rates_hold':p*r/(p*r+(n-p)*(1-s)),
       'point_estimate_npv_if_published_prevalence_and_rates_hold':(n-p)*s/((n-p)*s+p*(1-r)),
       'pixel_scale_and_manually_controlled_boxes':{'origin_x_y_bounds':CENTER,'test_PPV_dot_x_y_bounds':MARK,'100_pct_radius_pixels_bounds':RAD,'test_marker_rgb':pix},
       'test_lr_ppv_fraction_visual_bound':[round(x,6) for x in sc]}
risk6={'figure_axis_text':'Overall Survival','figure_caption_endpoint':'RFS',
       'Fig6A_number_at_risk_at_time0_manually_transcribed':{'train_high_low':[67,163],'validation_high_low':[23,76],'external_test_high_low':[30,40]}}
print(json.dumps({'original_figures':{n:{'bytes':len(b),'size':im.size,'sha256':SHA[n],'url':BASE.format(n)} for n,(b,im) in z.items()},
                  'Fig5E':risk5, 'Fig6A':risk6,
                  'Fig5D_AUC_manually_transcribed':{'order':['train','validation','external_test'],
                      'LR':[.923,.891,.847],'SVM':[.943,.956,.747],'KNN':[.964,.927,.817]}},indent=2,sort_keys=True))
