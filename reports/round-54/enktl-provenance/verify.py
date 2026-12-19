#!/usr/bin/env python3
"""Reproduce aggregate ENKTL article-to-figure and evidence synthesis checks.
Requires Python 3.9+, Pillow, Poppler (pdftotext, pdfimages).
No patient-level records exported.
"""
import argparse, json, re, subprocess, unicodedata as ud
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from math import erfc, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
from PIL import Image

HERE=Path(__file__).resolve().parent
META=json.loads((HERE/'sources.json').read_text())['contents']

def read_input(cache, name, offline):
    p = cache / name
    m = META[name]
    if not p.exists():
        if offline:
            raise FileNotFoundError(p)
        with urlopen(Request(m['url'], headers={'User-Agent': 'Mozilla/5.0 (reproducibility audit)'}), timeout=40) as resp:
            blob = resp.read()
        if sha256(blob).hexdigest() != m['sha256'] or len(blob) != m['bytes']:
            raise ValueError('Download changed: ' + name)
        p.write_bytes(blob)
    blob = p.read_bytes()
    if sha256(blob).hexdigest() != m['sha256'] or len(blob) != m['bytes']:
        raise ValueError('Source does not match frozen original: ' + name)
    return p

def flat(s):
    return ' '.join(ud.normalize('NFKC', s).split())

def compact(s):
    return ''.join(flat(s).split())

def text(element):
    return flat(''.join(element.itertext()))

def pdf(path, first=None, last=None):
    pages = ['-f', str(first), '-l', str(last or first)] if first is not None else []
    return ud.normalize('NFKC', subprocess.check_output(['pdftotext', '-layout', *pages, str(path), '-'], text=True, encoding='utf-8'))

def etree_text(e):
    return flat(''.join(e.itertext()))

def tab(r,t):
    return [[etree_text(c) for c in row] for row in r.findall(f'.//table-wrap[@id="{t}"]//tr')]

def subset(t,anchor,labels):
    i=next(i for i,row in enumerate(t) if row[0]==anchor)
    assert [row[0] for row in t[i+1:i+1+len(labels)]]==labels
    return [[int(re.match(r'\d+',cc)[0]) for cc in rr[1:] if re.match(r'\d+',cc)] for rr in t[i+1:i+1+len(labels)]]

def chi(a,b,c,d):
    n=a+b+c+d
    return erfc(sqrt(n*(a*d-b*c)**2/(2*(a+b)*(c+d)*(a+c)*(b+d))))

def feng_numeric(files):
    r=ET.parse(files['CD17-PMC5424426.1.xml'])
    p=flat(pdf(files['CD17-PMC5424426.1.pdf'],6))
    inclusion=etree_text(r.find('.//sec[@id="Sec3"]'))
    survival=etree_text(r.find('.//sec[@id="Sec11"]'))
    discussion=etree_text(r.find('.//sec[@id="Sec12"]'))
    stat=etree_text(r.find('.//sec[@id="Sec6"]'))
    assert 'Kaplan–Meier method' in stat or 'Kaplan-Meier method' in stat
    assert 'September 1, 2009' in inclusion and 'August 31, 2013' in inclusion
    assert 'The median OS was 37.8 months' in p and 'The median OS was 37.8 months' in survival
    assert '5-year OS rate was 66.0%' in p and '5-year OS rate was 66.0%' in survival
    assert 'The median PFS was 20.8 months' in p and 'The median PFS was 20.8 months' in survival
    assert '5-year PFS rate was' in p and '63.0%. There was no association' in p and '5-year PFS rate was 63.0%' in survival
    assert 'longer OS (P = 0.008) and PFS (P = 0.012)' in survival and 'longer OS (P = 0.008)' in p
    assert 'EBV DNA was associated with a poorer prognosis' in discussion
    assert 'Survival curves of 81 patients' in etree_text(r.find('.//fig[@id="Fig4"]'))
    t4,t5=tab(r,'Tab4'),tab(r,'Tab5')
    assert subset(t4,'B symptoms',['No','Yes','Unavailable'])==[[46,50,], [42,46], [3,3]]
    b5=subset(t5,'B symptoms',['Yes','No'])
    assert b5==[[21,21],[22,27]]
    s4=subset(t4,'Primary sites',['Upper aerodigestive tract','Skin','Orbit','Gastrointestinal tract','Lymph node','Breast','Lung'])
    s5=subset(t5,'Primary site',['Upper aerodigestive tract','Others'])
    assert s4[0][0]==78 and sum(row[0] for row in s4[1:])==13 and s5==[[37,40],[6,8]]
    assert subset(t5,'EBV-DNA status',['Positive','Negative','Unavailable']) == [[19,20],[18,24],[6,4]]
    assert subset(t5,'Ann-Arbor stage',['I/II','III/IV'])==[[37,34],[6,14]]
    assert sum(x[0] for x in subset(t4,'Ann Arbor stage',['Stage I','Stage II','Stage III','Stage IV']))==91
    results={}
    for ep in ('OS','PFS'):
        med,lo,hi,at60=(37.8,26.0,49.3,66.0) if ep=='OS' else (20.8,16.5,31.2,63.0)
        assert max(med,hi)<60 and at60>50
        results[ep]=dict(printed_median_months=med,printed_median_CI=[lo,hi],printed_KM_percent_at_60_months=at60,first_KM_crossing_of_50_percent='strictly after 60 months or not reached')
    tests=dict(B_symptoms_folded_all_91_Pearson=round(chi(21,22,21,27),12),
               primary_site_printed_table5_Pearson=round(chi(37,6,40,8),12),
               B_symptoms_available_88_Pearson_by_possible_missing_count_in_CD30_positive=[round(chi(21,22-k,21,27-(3-k)),12) for k in range(4)])
    return dict(survival_same_curve_constraint=results, treatment_and_survival_text_positive='longer OS and PFS', discussion_text_positive='poorer prognosis',
                figure4_caption_n=81, EBV_status_table5_counts=[39,42,10],B_symptoms_table4=[42,46,3],B_symptoms_table5=[42,49,0],
                site_table4=[78,13],site_table5=[77,14],tests=tests)

def curve_image(path,is_figure4):
    with Image.open(path) as src: im=src.convert('RGB')
    w,h=im.size
    assert (w,h) in ((638,308),(1595,771),(638,312))
    sx,sy=w/638,h/(308 if is_figure4 else 312)
    def pixels(xy):
        a,b,c,d=xy
        return ((x,y,im.getpixel((x,y))) for x in range(round(a*sx),round(c*sx)) for y in range(round(b*sy),round(d*sy)))
    def color_q(y_range,xw,blue):
        pp=pixels((xw[0],y_range[0],xw[1],y_range[1]))
        cc=Counter(y for x,y,(r,g,b) in pp if (b-r>9 and b-g>7 if blue else g-r>8 and g-b>8))
        best=max(cc.values())
        ys=[y for y,count in cc.items() if count==best]
        assert best>=max(5,round(.65*(xw[1]-xw[0])*sx))
        return round(sum(ys)/len(ys),4)
    d={}
    for name,xw,y0 in [('OS',(151,166),270 if is_figure4 else 266),('PFS',(472,492),269 if is_figure4 else 272)]:
        y100=16 if is_figure4 else 14
        # The horizontal x-probe is at the labelled 60 month tick (about ±4 months).
        b,g=color_q((22,238),xw,True),color_q((22,238),xw,False)
        assert g-b>12*sy
        d[name]={'x_window': [round(x*sx) for x in xw],
                 'y_axis_calibration_0_100': [round(y0*sy,3),round(y100*sy,3)],
                 'upper_blue_y':b,'lower_green_y':g,
                 'blue_percent_reading':round(100*(y0*sy-b)/((y0-y100)*sy),2),
                 'green_percent_reading':round(100*(y0*sy-g)/((y0-y100)*sy),2)}
    return dict(width=w,height=h,decoded_RGB_sha256=sha256(im.tobytes()).hexdigest(),curves=d)

def feng_figures(files):
    p8=flat(pdf(files['CD17-PMC5424426.1.pdf'],8))
    assert 'Fig. 4 Survival curves of 81 patients' in p8
    jpg=curve_image(files['CD17-40880_2017_212_Fig4_HTML.jpg'],True)
    with TemporaryDirectory() as d:
        prefix=Path(d)/'fig'
        subprocess.run(['pdfimages','-f','8','-l','8','-png',str(files['CD17-PMC5424426.1.pdf']),str(prefix)],check=True)
        alt=curve_image(prefix.with_name('fig-000.png'),True)
        assert abs(alt['curves']['OS']['blue_percent_reading']-jpg['curves']['OS']['blue_percent_reading'])<1.5
    control=curve_image(files['CD17-40880_2017_212_Fig3_HTML.jpg'],False)
    return dict(figure4_JPG=jpg,figure4_PDF_embedded_losslessly_rendered=alt,figure3_label_site_control=control,
                labels_as_printed_visual_reading={'Fig4_upper_blue':'EBV-DNA-negative','Fig4_lower_green':'EBV-DNA-positive',
                    'Fig4_OS_p':0.010,'Fig4_PFS_p':0.012,'Results_OS_p':0.008,'Results_PFS_p':0.012,
                    'Fig3_upper_at_60_blue':'CD30-positive','Fig3_lower_at_60_green':'CD30-negative'})

def li_control(files):
    p=flat(pdf(files['CD14.pdf']))
    assert 'August 2000–June 2013' in p or 'August 2000-June 2013' in p
    assert '30/96' in p and 'more than 10%' in p
    img=Image.open(files['CD14-12885_2014_5064_Fig1_HTML.jpg']).convert('L')
    # Positive image same label under 100x to 400x in same paper, outside lettering.
    a,b,c,d,e,f=(3.988,.006,-224.936,-.006,3.988,-350.462)
    det=a*e-b*d
    t=(e/det,-b/det,(b*f-e*c)/det,-d/det,a/det,(d*c-a*f)/det)
    moving=img.transform(img.size,Image.Transform.AFFINE,t,Image.Resampling.BILINEAR)
    rr=(330,23,575,185)
    def corr(p,q):
        n=len(p)
        xx=sum(p); yy=sum(q)
        return (n*sum(x*y for x,y in zip(p,q))-xx*yy)/sqrt((n*sum(x*x for x in p)-xx*xx)*(n*sum(y*y for y in q)-yy*yy))
    same=corr(list(moving.crop(rr).tobytes()),list(img.crop(rr).tobytes()))
    shifted=corr(list(moving.crop((330,39,575,201)).tobytes()),list(img.crop(rr).tobytes()))
    assert same>.50 and abs(shifted)<same
    return dict(literature_cohort_2014=96,CD30_positive=30,threshold='>10%',mandated_overlap_in_publication='not inferred from center/year',
                same_stain_image_control=dict(affine=[a,b,c,d,e,f],target_window=list(rr), aligned_pearson=round(same,8),offset_16px_pearson=round(shifted,8)))

def review(files):
    q=ET.parse(files['META.xml'])
    p=flat(pdf(files['META.pdf'],2,4))
    t=' '.join(etree_text(z) for z in q.findall('.//body//p'))
    assert all(v in p and v in t for v in ('HR 0.71', 'HR 0.31', 'hazard of death of 41%', 'a 223% decrease'))
    assert 'CD30 is related to the better overall survival' in t
    assert '31 January 2017' in t or 'January 2017' in t
    a=tab(q,'T1')[1:]
    assert len(a)==10 and all(not x[0].startswith('Li P') for x in a)
    total=[sum(int(x[k]) for x in a) for k in (3,4)]
    assert total==[310,245]
    # The historical review cites Li 2014 as ref. 8 but does not include it in the primary Table 1.
    ref=q.find('.//ref[@id="B8"]')
    if ref is None: ref=next((x for x in q.findall('.//ref') if x.findtext('label','').strip('.')=='8'))
    assert 'CD30 expression is a novel prognostic indicator' in etree_text(ref)
    hrvals=[('.71',[.51,.99],41,245),('.31',[.13,.76],223,66)]
    out={}
    for k,(hr,ci,printed,n) in zip(('overall','regional'),hrvals):
        x=float(hr); direct=100*(1-x); inv=100*(1/x-1)
        assert printed==round(inv)
        out[k]=dict(HR=x, CI=ci, n=n,printed_percent_decrease=printed,relative_decrease_for_written_HR=round(direct,6),
                    relative_increase_for_reciprocal_HR=round(inv,6))
    return dict(percentage_mapping=out, historical_screen_end='2017-01-31', cohorts_in_table1=len(a), screened_cohort_N=total[0],
                outcome_pooled_N=total[1], Li2014_background_reference=True, Li2014_in_Table1=False,
                extracted_literature_all_not_new_pooled_HR=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache-dir',type=Path,default=HERE/'_source-cache')
    ap.add_argument('--out',type=Path,default=HERE/'recomputed.json')
    ap.add_argument('--offline',action='store_true')
    args=ap.parse_args()
    args.cache_dir.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=7) as pool:
        files=dict(zip(META,pool.map(lambda n:read_input(args.cache_dir,n,args.offline),META)))
    result={'feng_2017_article_checks':feng_numeric(files),'feng_2017_figure_checks':feng_figures(files),
            'li_2014_positive_image_control':li_control(files),'chen_2018_meta_checks':review(files)}
    args.out.write_text(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2)+'\n',encoding='utf-8')
    print(args.out)

if __name__=='__main__':
    main()
