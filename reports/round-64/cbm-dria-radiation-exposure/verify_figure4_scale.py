#!/usr/bin/env python3
"""Cross-check aggregate original Figure 4C rank/category and score-scale fingerprints."""
import argparse
from collections import Counter
import hashlib
import io
import json

import fitz
import numpy as np
from PIL import Image

from verify import SPECS, data, geo_soft, parse_expr, source_tables

FIG_HASH='cc0cdd259fc1171865857d4756b7f2ffec8d700142a94bc4a90a2e8ab87ba229'
TICKS=(249.5,2.)
BASELINE_ROW=78
PALETTE={'PD':(26,106,166),'SD':(146,190,204),'PR':(245,148,110),
         'CR':(204,25,29),'NE':(154,160,164)}


def extract(img):
    a=np.asarray(Image.open(io.BytesIO(img)).convert('RGB')).astype(np.int16)
    assert a.shape==(252,330,3)
    v,m,u=a.max(2),a.min(2),a.mean(2)
    on=((v-m>22)&(m<225))|((v-m<28)&(u>115)&(u<209))
    hits=np.flatnonzero(on[75:83,:].sum(0)>1)
    runs=[u for u in np.split(hits,np.where(np.diff(hits)>1)[0]+1) if len(u)>=5 and u[0]>=10]
    end=[]; classes=[]
    for r in runs:
        x=int(np.median(r))
        ys=np.flatnonzero(on[:,x])
        parts=np.split(ys,np.where(np.diff(ys)>1)[0]+1)
        intervals=[t for t in parts if len(t) and t.min()<84 and t.max()>72]
        assert len(intervals)==1
        yy=intervals[0]
        edge=max(yy) if max(yy)-BASELINE_ROW>BASELINE_ROW-min(yy) else min(yy)
        end.append(edge)
        center=np.median(a[yy,x,:],axis=0)
        cls=min(PALETTE,key=lambda c:np.linalg.norm(np.asarray(PALETTE[c])-center))
        classes.append(cls)
    assert len(end)==len(classes)==22
    return np.asarray(end),classes


def main():
    keys=('paper','geo_meta','geo_counts','parikh_fig2','parikh_fig3')
    sp=json.loads(SPECS.read_text())['audit_inputs']
    p=argparse.ArgumentParser()
    for k in keys:p.add_argument('--'+k.replace('_','-'),dest=k)
    arg=vars(p.parse_args())
    raw={k:data(sp[k],arg[k]) for k in keys}
    doc=fitz.open(stream=raw['paper'],filetype='pdf')
    img=doc.extract_image(206)['image']
    assert hashlib.sha256(img).hexdigest()==FIG_HASH
    y,actual=extract(img)
    lo,hi=TICKS
    V=6*(lo-y)/(lo-hi)
    m=geo_soft(raw['geo_meta'])
    k,ss=parse_expr(raw['geo_counts'],m)
    h,r=source_tables(raw['parikh_fig2'],raw['parikh_fig3'])
    idx=np.array([j for j,(i,t) in enumerate(k) if t=='Pre-Tx' and i in h and i in r])
    results={}
    for name,S in ss.items():
        order=idx[np.argsort(S[idx],kind='stable')]
        e=S[order]
        labels=[r[k[j][0]][1] for j in order]
        fit=np.polyfit(e,V,1)
        corr=round(float(np.corrcoef(e,V)[0,1]),8)
        worst=max(float(np.max(abs(e-6*(lo+d0-y)/(lo+d0-hi-d1))))
                  for d0 in (-1,1) for d1 in (-1,1))
        results[name]={'matched_labels_out_of_22':sum(u==v for u,v in zip(labels,actual)),
                       'pearson_in_sorted_coordinate':corr,
                       'direct_MAE':round(float(np.mean(abs(e-V))),8),
                       'direct_max_abs_error':round(float(np.max(abs(e-V))),8),
                       'direct_max_abs_error_with_pm1px_axis_endpoints':round(worst,8),
                       'affine_comparator_slope':round(float(fit[0]),8),
                       'affine_comparator_intercept':round(float(fit[1]),8),
                       'affine_comparator_max_abs_error':round(float(np.max(abs(np.polyval(fit,e)-V))),8)}
    print(json.dumps({'figure':'Yan Fig 4C (p. 260), original PDF xref 206',
                      'jpeg_sha256':FIG_HASH,'axis_rows_at_0_and_6':list(TICKS),
                      'bars_count':len(y),'visual_color_counts':dict(Counter(actual)),
                      'variants':results},ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()

