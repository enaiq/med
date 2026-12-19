#!/usr/bin/env python3
"""Can the original unrounded coefficients explain the RSES ROC shapes?

Run beside verify.py: python verify-coefficient-rocs.py [--source-dir DIR].
Coefficients transcribed from Chen et al. 10.1002/ijc.33208, Table 2,
published p.334, using the article's millilogit precision. Script reapplies
the frozen source hashes for Li et al. and produces only pooled values.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from io import BytesIO
import json
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from PIL import Image
from verify import DATA,get,xml_table,reconstruct,fitz,load_workbook


# Tuple per factor: (printed points times 2, published coefficient times 1000).
# Reference categories are implicit zero by the original model definition.
COEFS={
    'age':[(0,0),(5,687),(10,1483),(15,2242),(18,2664),(19,2830)],
    'sex':[(0,0),(3,377)],
    'UGI_family_history':[(0,0),(5,777)],
    'pack_years':[(0,0),(3,455),(5,733)],
    'salted_food':[(0,0),(3,502)],
    'fresh_fruit':[(0,0),(2,289)],
    'alarming_symptoms':[(0,0),(4,591)],
    'relative_disease':[(0,0),(3,417)],
}


def budget():
    dev={k:[b-150*s for s,b in v] for k,v in COEFS.items()}
    v0=sum(min(x) for x in dev.values())
    v1=sum(max(x) for x in dev.values())
    # Conservative: both participants independently get eight beta rounding
    # errors with signs arranged to maximize the pairwise span.
    widen=2*len(COEFS)*Decimal('0.5')
    span=v1-v0+widen
    assert (v0,v1,span)==(-206,84,298)
    return {'score_column_is_in_half_point_integer_units':True,
            'deviation_beta_minus_0p3_times_points_millilogits':dev,
            'summed_deviation_extremes_before_beta_display_uncertainty':[v0,v1],
            'max_pairwise_span_allowing_beta_rounding_millilogits':int(span),
            'per_score_point_millilogits':300,
            'at_least_one_point_gap_preserves_order':True}


def certificate(data, ax, t):
    red,green,blue=np.array(Image.open(BytesIO(data)).convert('RGB')).astype(np.int16).transpose(2,0,1)
    mask=(blue-red>18)&(blue-green>12)&(red<215)
    x0,x1,y0,y1=ax
    target=x0+.6*(x1-x0)
    P=[]
    for x in range(int(target)-3,int(target)+4):
        if abs(x-target)<=2:
            P.extend((x,y) for y in np.flatnonzero(mask[y0:y1+1,x])+y0)
    assert len(P)>3
    fx=(min(x for x,_ in P)-x0-3)/(x1-x0)
    ty=(y1+3-min(y for _,y in P))/(y1-y0)
    r7,r8=t[7],t[8]
    f7=r7['fp']/(r7['cohort_n']-r7['cohort_events'])
    s8=r8['tp']/r8['cohort_events']
    assert fx>f7 and ty<s8
    return {'table_threshold_7_FPR':f7,'table_threshold_8_TPR':s8,
            'image_min_FPR_after_axis_slack':fx,
            'image_max_TPR_after_axis_slack':ty}


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--source-dir',type=Path)
    args=ap.parse_args()
    ks=('li_xml','li_pdf','li_tables','li_sroc')
    with ThreadPoolExecutor(max_workers=4) as pool:
        a=dict(pool.map(lambda x:get(x,args.source_dir),[(k,DATA[k]) for k in ks]))
    rs=xml_table(ET.fromstring(a['li_xml']),'cac212186-tbl-0003')[2:]
    escc,_=reconstruct([rs[0][:1]+[None]+rs[0][1:],*rs[1:]],26618,52,'escc')
    w=list(load_workbook(BytesIO(a['li_tables']),read_only=True,data_only=True)['Sheet3'].values)
    sda,_=reconstruct([w[3],*w[5:22]],26618,239,'sda')
    p=fitz.open(stream=a['li_pdf'],filetype='pdf')
    fig=p.extract_image(p[5].get_images()[0][0])['image']
    sfig=ZipFile(BytesIO(a['li_sroc'])).read('word/media/image1.tiff')
    print(json.dumps({'chen_2021_pdf_table_2':{'doi':'10.1002/ijc.33208','transcribed_entries':COEFS},
                      'coefficient_deviation_bound':budget(),
                      'ESCC_fig2A':certificate(fig,(185,691,56,563),escc),
                      'SDA_supp_figS1':certificate(sfig,(229,953,47,772),sda)},
                     sort_keys=True,indent=2))

if __name__=='__main__':
    main()
