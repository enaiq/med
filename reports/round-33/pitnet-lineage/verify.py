#!/usr/bin/env python3
"""Verify aggregate counts, model formula and printed panels using public originals."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal as D, ROUND_HALF_UP
from hashlib import sha256
from io import BytesIO
from itertools import product, groupby
import json
from math import exp
from pathlib import Path
import re
import shutil
import subprocess
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from zipfile import ZipFile
import fitz
from lxml import etree, html
import numpy as np
from PIL import Image, ImageOps
from scipy.stats import beta

HERE=Path(__file__).resolve().parent
R=lambda a,n=8:round(float(a),n)
def display(a,b):
    return float((D(100)*a/b).quantize(D('.1'),rounding=ROUND_HALF_UP))

def assets(cache,offline):
    manifest=json.loads((HERE/'sources.json').read_text())['sources']
    out={}
    for k,s in manifest.items():
        p=cache/s['file']
        if not p.exists():
            if offline: raise FileNotFoundError(p)
            with urlopen(Request(s['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=80) as u:
                b=u.read()
            if sha256(b).hexdigest()!=s['sha256']:raise ValueError(f'manifest drift {k}')
            p.write_bytes(b)
        b=p.read_bytes()
        if len(b)!=s['bytes'] or sha256(b).hexdigest()!=s['sha256']:
            raise ValueError(f'manifest drift {k}')
        out[k]=b
    return out

def get_rates(tp,tn,p,n):
    fp=n-tn; fn=p-tp
    vals=[(tp,p),(tn,n),(tp,tp+fp),(tn,tn+fn)]
    if any(b==0 for _,b in vals):return None
    return tuple(display(a,b) for a,b in vals)

def from_pdf_single_metrics(doc):
    tab=doc[5].get_text(sort=True)
    for part in ['87.5','48.9','36.8','92.0','65.6','75.5','47.7','86.6','84.4','57.5','40.3','91.5','73.4','76.6','51.6','89.4','81.9','59.0','91.1','0.838']:assert part in tab
    # Table 1 / 3 totals; Table 5 nominal accuracy, four proportions.
    sizes=[152,88,134,91]
    rows=[(87.5,48.9,36.8,92.0),(65.6,75.5,47.7,86.6),(84.4,57.5,40.3,91.5),
          (73.4,76.6,51.6,89.4),(76.6,81.9,59.0,91.1)]
    group={}
    def endpoint_ci(x,n):
        a=0 if x==0 else beta.ppf(.025,x,n-x+1)
        b=1 if x==n else beta.ppf(.975,x+1,n-x)
        return [R(a*100,3),R(b*100,3)]
    for l,P,X in zip(['age_lt_55','T2_heterogeneous','Knosp_3B_4','Ki67_ge_3'],sizes,rows):
        v=[]
        for p in range(1,252):
            n=252-p
            for tp in range(max(0,P-n),min(P,p)+1):
                fp=P-tp;tn=n-fp;fn=p-tp
                calc=get_rates(tp,tn,p,n)
                if l=='Knosp_3B_4':
                    if calc is None or (calc[0],calc[2],calc[3])!=(X[0],X[2],X[3]): continue
                elif calc!=X: continue
                v.append({'event_n':p,'other_n':n,'TP':tp,'FP':fp,'FN':fn,'TN':tn,
                          'rates_reported':list(X),'rates_from_counts':list(calc),
                          'youden':R(tp/p+tn/n-1),'exact_specificity_percent':R(tn/n*100),
                          'binary_auc':R((tp/p+tn/n)/2),
                          'Se_CI_exact_percent':endpoint_ci(tp,p),'Sp_CI_exact_percent':endpoint_ci(tn,n)})
        assert len(v)==1 and v[0]['event_n']==64
        group[l]=v[0]
    p,n=64,188
    comb=[(tp,n-tn,p-tp,tn) for tp,tn in product(range(p+1),range(n+1))
          if get_rates(tp,tn,p,n)==rows[-1]]
    assert len(comb)==1
    group['combined']={'event_n':p,'other_n':n,'TP_FP_FN_TN':comb[0],'printed_auc':.838,
                       'rates_reported':list(rows[-1])}
    return group

def roi_longest(cols):
    runs=[list(g) for _,g in groupby(enumerate(cols),lambda t:t[1]-t[0])]
    return [] if not runs else [x[1] for x in max(runs,key=len)]

def roc_original(d):
    p=d.extract_image(46); assert p['width']==810 and p['height']==785
    arr=np.asarray(Image.open(BytesIO(p['image'])).convert('RGB'),dtype=np.int16)
    x0,x1,y0,y1=118,788,684,15
    metrics=[]
    colors=[(75,210,40,55),(80,205,32,50),(90,203,28,55),(76,220,50,62)]
    for c in colors:
        lo,hi,g,b=c
        z=(arr[:,:,0]>=lo)&(arr[:,:,0]<=hi)&(arr[:,:,1]<g)&(arr[:,:,2]<b)&(arr[:,:,0]-arr[:,:,1]>65)
        z[:,:x0]=False;z[:,x1:]=False;z[:13,:]=False;z[y0:,:]=False;z[630:643,505:570]=False
        levels={}
        for k in range(1,64):
            # Internal ordinates, exclude axes at 0 and 1; require a run, not a count of dark JPEG pixels.
            yp=int(round(y0-(y0-y1)*k/64))
            yy=max(range(yp-3,yp+4),key=lambda y:len(roi_longest(np.flatnonzero(z[y,:]))))
            a=roi_longest(np.flatnonzero(z[yy,:]))
            if len(a)>=5:
                levels[k]=[int(a[0]),int(a[-1]),len(a),yy]
        xs=np.flatnonzero(z.any(axis=0))
        ys=[np.median(np.flatnonzero(z[:,x])) for x in xs]
        y=np.interp(np.arange(x0,x1+1),xs,ys)
        Y=np.clip((y0-y)/(y0-y1),0,1)
        metrics.append({'mask_R_min_R_max_G_max_B_max':c,
                        'horizontal_internal_levels':levels,
                        'internal_levels_at_least_12_px':sum(a[2]>=12 for a in levels.values()),
                        'internal_levels_at_least_10_px':sum(a[2]>=10 for a in levels.values()),
                        'auc_from_trace_trapezoid':R(np.trapezoid(Y,dx=1/(x1-x0)),7)})
    assert all(m['internal_levels_at_least_12_px']>=17 for m in metrics)
    # Calibrate the four single-factor visible corners against the denominators.
    key_pix={'age_lt_55':(460,98),'T2_heterogeneous':(281,245),
             'Knosp_3B_4':(403,120),'Ki67_ge_3':(275,194)}
    corners={k:{'pixel_xy':p,'tpr_fpr':[R((y0-p[1])/(y0-y1),4),R((p[0]-x0)/(x1-x0),4)]}
             for k,p in key_pix.items()}
    return {'printed_roc_pdf_page':5,'xref':46,'width_height':[810,785],
            'axis_x_0_1':[x0,x1],'axis_y_0_1':[y0,y1],'read_off_control_corners':corners,
            'largest_number_of_unique_scores_in_binary_model':len(list(product((0,1),repeat=4))),
            'combined_dark_red_trace':metrics}

def pla(d):
    p=[x.get_text() for x in d]
    compact=lambda s:re.sub(r'\s+','',s)
    m=compact(p[1])
    assert '后复查增强MRI证实肿瘤复发' in m and '252例高分级' in m
    p3=compact(p[3])
    assert '0.784x2+0.611x3+0.818x4' in p3 and ('S0(t)×exp' in p3 or 'S₀(t)×exp' in p3)
    table=from_pdf_single_metrics(d)
    listed=[1.059,.784,.611,.818]; t4=[2.883,1.842,2.190,2.266]
    epsilon=[abs(exp(x)-y) for x,y in zip(listed,[t4[0],t4[2],t4[1],t4[3]])]
    assert max(epsilon)<.002
    coeff={'order':['age <55','T2 heterogeneous','Knosp 3B-4','Ki67 >=3'],
           'printed_coefficients':listed,'table_4_HRs_in_order':t4,
           'exponentiated_printed_coefficients':[R(exp(x),6) for x in listed],
           'example_for_baseline_survival_0_8_T2_only_using_printed_eta':{'printed':R(.8*exp(listed[1]),6),
                    'proportional_hazards':R(.8**exp(listed[1]),6)}}
    return {'cohort_n':252,'table5_confusion_matrices':table,'Cox_exponents':coeff,'figure2':roc_original(d)}

def cmj(official,supp,gepia,help_page,do_ocr):
    root=etree.fromstring(official)
    Q=lambda x:' '.join(''.join(x.itertext()).split())
    paras=[Q(x) for x in root.xpath('//body//p')]
    assert any('combining LGG and GBM into a single cohort' in s for s in paras)
    assert any('257' not in s and 'Supplementary Figure 2F' in s and 'Supplementary Figure 2H' in s for s in paras)
    with ZipFile(BytesIO(supp)) as z:
        doc=etree.fromstring(z.read('word/document.xml'))
        TIFF=z.read('word/media/image3.tiff')
    p=next(Q(x) for x in doc.xpath('//*[local-name()="p"]') if '50% cutoff' in Q(x) and 'Neutrophils_SPP1' in Q(x))
    tags={'Treg':'FOXP3), CTLA4, CD4, and IL2RA','Microglial':'CD68, CD11B, CD14, CD80, CXCR3, and IBA-1',
         'SPP1':re.search(r'Neutrophils_SPP1 were defined by the expression of ([^.]+)\.',p)[1],
         'CAMP':re.search(r'Neutrophils_CAMP were identified by the expression of ([^.]+)\.',p)[1]}
    for j in ['Treg','Microglial']:assert tags[j] in p
    count=lambda t:len([x for x in re.sub(r'\band\b','',t).split(',') if x.strip()])
    labs={k:count(v) for k,v in tags.items()}
    assert labs=={'Treg':4,'Microglial':6,'SPP1':14,'CAMP':13}
    official_html=html.fromstring(gepia)
    rows=[[c.text_content().strip() for c in tr.xpath('td')] for tr in official_html.xpath('(//table)[1]//tr[td]')]
    db={c[0]:int(c[2]) for c in rows if c[0] in ['LGG','GBM']}
    assert db=={'LGG':518,'GBM':163}
    help_text=' '.join(html.fromstring(help_page).text_content().split())
    assert 'Cutoff-High(%)' in help_text and 'Cutoff-Low(%)' in help_text and 'one or multiple cancer types' in help_text
    im=Image.open(BytesIO(TIFF)).convert('RGB')
    assert im.size==(2473,1416)
    # Coordinates were read visually from the archived TIFF. Convert these from a 1400-px-width index.
    rois={'F':(821,343,934,425),'H':(820,576,935,664),'G_left_x':(980,528,1162,548),
          'G_right_x':(1194,528,1382,548),'I_left_x':(980,763,1162,785),'I_right_x':(1194,763,1382,785),
          'G_left_y':(940,346,983,519),'G_right_y':(1163,346,1197,520),
          'I_left_y':(940,584,984,754),'I_right_y':(1163,583,1198,759)}
    rois={k:tuple(R(t*2473/1400,0) for t in bb) for k,bb in rois.items()}
    printed={'F':{'signature_label_number':50,'p_log_rank':.00004,'n_high_low':[257,257]},
             'H':{'signature_label_number':49,'p_log_rank':.00000044,'n_high_low':[257,257]},
             'G_axis_signature_numbers_left_right_x':[39,61],'I_axis_signature_numbers_left_right_x':[61,61],
             'G_axis_signature_numbers_left_right_y':[10,6],'I_axis_signature_numbers_left_right_y':[10,10]}
    if do_ocr:
        assert shutil.which('tesseract'), 'optional OCR engine'
        def read(k):
            c=ImageOps.grayscale(im.crop(tuple(int(i) for i in rois[k])))
            if k.endswith('_y'):c=c.rotate(-90,expand=True)
            b=BytesIO();c.resize((c.width*4,c.height*4),Image.Resampling.LANCZOS).save(b,format='PNG')
            return subprocess.run(['tesseract','stdin','stdout','--psm','6'],input=b.getvalue(),
                                  capture_output=True,check=True).stdout.decode().strip()
        for k in ['F','H','G_left_x','G_right_x','I_left_x','I_right_x','G_left_y','G_right_y','I_left_y','I_right_y']:
            print(k,read(k),sep='\n')
    return {'methods_genes_per_signature':labs,'figure_s2_visual_transcription':printed,
            'image_original_dimensions':im.size,'sha256_original_tiff':sha256(TIFF).hexdigest(),
            'figure_S2_ocr_rois_xyxy':rois,'named_source_cohorts':['TCGA-LGG','TCGA-GBM'],
            'GEPIA2_platform_tumor_sample_inventory':db,'GEPIA2_combined_inventory_sum':sum(db.values()),
            'published_total_KM_each_curve_set':514}

def live_gepia():
    """Query the original public GEPIA2 survival form, yielding aggregates only."""
    site='http://gepia2.cancer-pku.cn/'
    sigs={
        'SPP1':'IGHG1,IGLC2,SPP1,IGHG4,COL1A1,HMOX1,HLA-DRA,C15orf48,CD74,CTSB,COL1A2,PRL,HIF1A-AS,IGHA1',
        'CAMP':'CAMP,MMP9,S100A12,ARG1,CLC,PGLYRP1,CD177,LYZ,ANXA1,ATP8B4,FCN1,CD24,BPIFA1',
        'two_symbol_control':'ERBB2,EGFR'}
    d={'methodoption':'os','highcol':'#FF0000','lowcol':'#0000FF','groupcutoff1':'50','groupcutoff2':'50',
       'axisunit':'month','ifhr':'hr','ifconf':'conf','signature_norm':'','is_sub':'false','subtype':''}
    fields=[(k,u) for k in sigs for u in ('LGG','LGG,GBM')]
    def do(f):
        k,ds=f
        query={**d,'signature':sigs[k],'dataset':ds}
        with urlopen(Request(site+'assets/PHP4/survival_zf.php',data=urlencode(query).encode(),
                             headers={'User-Agent':'Mozilla/5.0'}),timeout=55) as r:
            result=json.loads(r.read())
        out=result.get('outdir','')
        if not re.fullmatch(r'[A-Za-z0-9_+.-]+\.pdf',out):
            return {'signature':k,'dataset':ds,'result_status':'no plot'}
        with urlopen(Request(site+'tmp/'+out,headers={'User-Agent':'Mozilla/5.0'}),timeout=55) as r:
            b=r.read()
        p=fitz.open(stream=b,filetype='pdf')
        t=re.sub(r'\s+',' ',' '.join(page.get_text() for page in p))
        match=lambda pat:re.search(pat,t)[1]
        return {'signature':k,'dataset':ds,'unrecognized_symbols':result.get('cantfind',''),
                'legend_signature_count':int(match(r'(\d+) Signatures Group')),
                'n_high':int(match(r'n\(high\)\s*=\s*(\d+)')),
                'n_low':int(match(r'n\(low\)\s*=\s*(\d+)')),
                'logrank_p_label':match(r'Logrank p\s*=\s*([0-9.eE−-]+)'),
                'hr_high_label':match(r'HR\(high\)\s*=\s*([0-9.]+)')}
    with ThreadPoolExecutor(4) as ex:
        return list(ex.map(do, fields))

def main():
    p=ArgumentParser()
    p.add_argument('--cache',type=Path,default=Path('cache'))
    p.add_argument('--out',type=Path,default=Path('results.json'))
    p.add_argument('--offline',action='store_true')
    p.add_argument('--ocr',action='store_true',help='also OCR the unmodified journal figure crops (optional visual verification)')
    p.add_argument('--live-gepia',action='store_true',help='run official public GEPIA2 controls (time-dependent)')
    a=p.parse_args()
    if a.offline and a.live_gepia:p.error('--offline and --live-gepia are mutually exclusive')
    if a.live_gepia:
        a.out.write_text(json.dumps(live_gepia(),indent=2,sort_keys=True)+'\n')
        return
    if not a.offline:a.cache.mkdir(parents=True,exist_ok=True)
    f=assets(a.cache,a.offline)
    out={'PLA_252':pla(fitz.open(stream=f['pla_pdf'],filetype='pdf')),
         'CMJ_22':cmj(f['cmj_xml'],f['cmj_supp_docx'],f['gepia_dataset'],f['gepia_help'],a.ocr)}
    a.out.write_text(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':
    main()
