"""Audit public DCIS publication figures and aggregate tables; emit no patient records."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from io import BytesIO
from PIL import Image
import json
import math
import os
import re
import subprocess
from urllib.request import Request, urlopen

import fitz
from lxml import etree
import numpy as np
from scipy.stats import chi2_contingency, fisher_exact


def norm(s):
    return ' '.join(s.replace('\u00ad','').replace('\u2010','-').replace('\u2011','-').split())


def text(x):
    return norm(''.join(x.itertext()))


def extract(root, xpath):
    return ' '.join(text(x) for x in root.xpath(xpath))


def pdf(root, name):
    return fitz.open(stream=root[name+'.pdf'],filetype='pdf')


def pag(doc, page):
    return norm(doc[page-1].get_text())


def need(hay,*needles):
    assert all(n in hay for n in needles), [n for n in needles if n not in hay]


def tab(e, id):
    result=[]
    for row in e.xpath(f'//table-wrap[@id="{id}"]//tr'):
        r=[text(c) for c in row.xpath('th|td')]
        if r: result.append(r)
    assert result, id
    return result


def block(rows, name, n):
    ii=[i for i,r in enumerate(rows) if r[0]==name]
    assert len(ii)==1, (name,ii)
    return rows[ii[0]+1:ii[0]+1+n]


def pix(doc,pnum,xr):
    assert xr in [r[0] for r in doc[pnum-1].get_images()]
    b=fitz.Pixmap(doc,xr)
    assert b.n==3
    return b


def ocr(img, opts=('11',)):
    args=['tesseract','stdin','stdout','--psm',opts[0],'-l','eng']
    proc=subprocess.run(args,input=img,check=True,capture_output=True,env=dict(os.environ,OMP_THREAD_LIMIT='1'))
    return norm(proc.stdout.decode('utf-8'))


def ending_risk(g,q):
    a,n=g
    b,m=q
    tab=[[a,n-a],[b,m-b]]
    return dict(pearson=float(chi2_contingency(tab,correction=False).pvalue),
                fisher=float(fisher_exact(tab).pvalue))


def han(d):
    e=etree.fromstring(d['imaging.xml'])
    doc=pdf(d,'imaging')
    full=extract(e,'//body//p')
    need(full,'T1mic N0M0','40 patients with breast DCISM','61 patients with DCIS',
         'a palpable mass (P = 0.030) with a larger size (P = 0.018)')
    a=pix(doc,3,15)
    p=ocr(a.tobytes('png'))
    raw=re.sub(r'\s+','',p)
    nums=[int(s) for s in re.findall(r'\bn\s*=?\s*(112|3|5|6|37|61)\b',p,flags=re.I)]
    # Every field is read from the full native figure, after manual verification of box labels.
    assert sorted(nums)==[3,5,6,37,61,112],(p,nums)
    assert re.search(r'T1i?micN[O0]M[O0],?TisN[O0]M[O0]',raw),p
    low=ocr(d['imaging-f1.jpg'])
    assert '37' in low and '61' in low and '112' in low,low
    n0,ex,sg=112,(3,5,6),(37,61)
    t1=tab(e,'acm213122-tbl-0001')
    t2=tab(e,'acm213122-tbl-0002')
    assert all('n = 40' in x[0][1] and 'n = 61' in x[0][2] for x in (t1,t2))
    assert n0-sum(ex)==sum(sg)==98
    known=(40,61)
    t1map={r[0]:r[1:] for r in t1[1:]}
    assert t1map['Lymph node metastasis']==['1 (2.50)','1 (1.64)','1.000']
    assert t1map['Size (mean ± SD, cm)'][-1]=='0.030'
    assert t1map['Palpable mass'][-1]=='0.018'
    need(pag(doc,3),'Lymph node metastasis','Palpable mass','0.030','0.018')
    test={}
    for k in ('Palpable mass','ER positivity','PR positivity','Menopause, n (%)'):
        p40,p61,pm=t1map[k]
        b,c=[int(x.split()[0]) for x in (p40,p61)]
        rng=range(max(0,b-3),min(37,b)+1)
        observed=ending_risk((b,40),(c,61))
        allposs=[ending_risk((j,37),(c,61)) for j in rng]
        test[k]=dict(p_print=float(pm),table_counts=[b,c],table_P=dict(observed),
                      after_remove_any_three_range_Pearson=[min(x['pearson'] for x in allposs),max(x['pearson'] for x in allposs)],
                      after_remove_any_three_range_Fisher=[min(x['fisher'] for x in allposs),max(x['fisher'] for x in allposs)])
    return dict(flow_n=sg,flow_screen=n0,flow_three_exclusions=ex,table_n=known,extra_microinvasion=known[0]-sg[0],
                table_present_lymph_node_metastasis=(1,1), published_flow_stage=['T1mic N0M0','Tis N0M0'],
                figure_pdf_page=3,figure_pdf_xref=15,decoded_rgb_sha256=sha256(a.samples).hexdigest(),
                sentence_p_mass=.030,sentence_p_size=.018,
                table_p_mass=.018,table_p_size=.030,conditional_removal_sensitivity=test)


def li(d):
    e=etree.fromstring(d['cam1299.xml'])
    doc=pdf(d,'cam1299')
    all_=extract(e,'//body//p')
    abs_=extract(e,'//abstract//p')
    need(all_,'1299 cases were eligible','1286 cases had corresponding follow-up information',
         '1299','16 patients had LRR','Fourteen out of sixteen LRR events',
         '12 out of 14 (75.0%)','All DM events happened within the first 5 years after diagnosis',
         'contralateral DCISM 8 years later','20 of them developed contralateral breast cancer afterward',
         '12 developed DM in sites other than breast tissue','131 patients received mastectomy only',
         'pN− and treated with mastectomy without PMRT were 100%, 99.1%, and 100%',
         '1/20','15/1266','4.127 (95% CI 4.162–14.659)')
    need(abs_,'98.4%, and 98.4%')
    a=tab(e,'cam44263-tbl-0001')
    c=block(a,'Chemotherapy',3)
    n=[int(row[1]) for row in c]
    rates=[float(row[2]) for row in c]
    m=sum(n)
    assert m==1331
    assert all(abs(100*v/m-p)<.05 for v,p in zip(n,rates))
    assert all(abs(100*v/1299-p)>.05 for v,p in zip(n,rates))
    ctrl={k:sum(int(row[1]) for row in block(a,k,3)) for k in
          ('Pathological lymph node status','ER','PR','HER2','Radiotherapy')}
    assert set(ctrl.values())=={1299}
    rows=tab(e,'cam44263-tbl-0002')
    cap=extract(e,'//table-wrap[@id="cam44263-tbl-0002"]/caption')
    need(cap,'the first variable is the reference')
    need(rows[-1][0],'Age ≥40 versus <40','Margin (≤2 mm vs. >2 mm)')
    need(rows[-1][1],'4.127 (1.162–14.659)','10.794 (1.361–85.634)')
    need(pag(doc,3),'4.162','14.659','All DM events')
    need(pag(doc,5),'633','584','114','131 patients')
    need(pag(doc,6),'1.162','14.659','10.794')
    a=pix(doc,6,37)
    assert (a.width,a.height)==(2079,752)
    r,g,b=np.frombuffer(a.samples,np.uint8).reshape(a.height,a.width,3).transpose(2,0,1).astype(np.int16)
    gold=(r>=146)&(g>=122)&(b<=145)&(r-b>=47)&(g-b>=32)
    def line(x,y,radius=23):
        u,v=np.nonzero(gold[y-radius:y+radius,x-8:x+9])
        assert len(u)>30
        return float(np.median(u)+y-radius)
    y0,y1=line(874,61),line(1104,83)
    pcent=100-(y1-y0)*5/(182-62)
    assert 98.9<pcent<99.4
    assert abs(line(150,80)-line(585,80))<=1 and abs(line(1570,65)-line(2000,65))<=1
    img=Image.frombytes('RGB',(a.width,a.height),a.samples)
    def region(box):
        stream=BytesIO()
        img.crop(box).save(stream,format='PNG')
        return ocr(stream.getvalue(),opts=('7',))
    bnums=[region(box) for box in ((135,689,181,727),(844,671,887,716),(1540,677,1586,718))]
    assert bnums==['129']*3,bnums
    op=region((834,665,1365,717))
    assert re.search(r'129\D+106\D+44',op),op
    return dict(eligible=1299,followup=1286,chemo_counts=n,chemo_printed_percent=rates,chemo_sum=m,
                chemo_recalc_percent=[100*v/m for v in n], matched_controls=ctrl,
                margin_reference_as_caption='≤2mm',larger_hazard_as_caption='>2mm',
                larger_hazard_in_results='≤2mm',margin_adjusted_HR=10.794,
                age_reference='≥40', age_risk_group='<40', age_HR=4.127,
                age_CI_results=[4.162,14.659],age_CI_table=[1.162,14.659],
                observed_margin_LRR_counts=[1,15],observed_margin_denominators=[20,1266],
                LRR_whole_in_results=16,LRR_at_5years_in_results=14,
                LRR_whole_discussion_denominator=14, DM_in_results_aggregate=32,
                DM_contralateral_breast_aggregate=20, DM_non_breast_aggregate=12,
                pN0_large_mastectomy_records=131, pN0_large_mastectomy_plotted_start=129,
                pN0_DMFS_at_risk_30m=106, minimal_risk_at_single_change=107, maximal_risk_at_single_change=129,
                pN0_DMFS_KM_5y_bound_percent=[100*(1-1/107),100*(1-1/129)],
                pN0_DMFS_Fig2B_pixel_estimate_percent=pcent,
                Fig2_pdf_page=6,Fig2_pdf_xref=37,Fig2_native_pixel_sha256=sha256(a.samples).hexdigest())


def ren(d):
    e=etree.fromstring(d['co617.xml'])
    doc=pdf(d,'co617')
    t1=tab(e,'tab1')
    size=block(t1,'Tumor size (cm)',5)
    grade=block(t1,'Nuclear grade',3)
    c=[int(r[1]) for r in size]
    g=[int(r[1]) for r in grade]
    assert sum(c)==sum(g)==617 and float(size[3][2])==9.7
    t2=tab(e,'tab2')
    p=[r for r in t2 if r[0]=='Nuclear grade'][0]
    pi=t2[t2.index(p)+1]
    need(' '.join(p),'Low-intermediate','77.4%'); need(' '.join(pi),'High','20.9%')
    pct=lambda k,n:round(100*k/n,1)
    two=sum(c[:2])
    assert pct(two,sum(c[:-1]))==78.0
    assert pct(two,sum(c))==72.6 and pct(g[1],sum(g))==21.9 and pct(g[1],sum(g[:-1]))==22.6
    need(pag(doc,2),'9.7','6','135')
    need(pag(doc,4),'20.9%','78.1%','77.4%')
    need(extract(e,'//body//p'),'72.6%','78.1%')
    return dict(n=617,tumor_size_counts=c,size_over_5cm_printed_percent=9.7,
                size_over_5cm_recalc_whole_percent=100*c[3]/sum(c),
                size_at_most_2cm_whole_percent=100*two/sum(c),
                size_at_most_2cm_observed_percent=100*two/sum(c[:-1]),
                high_grade_count=g[1],low_intermediate_grade_count=g[0],unknown_grade_count=g[2],
                high_grade_comparison_printed_percent=20.9,
                high_grade_whole_percent=100*g[1]/sum(g),high_grade_observed_percent=100*g[1]/sum(g[:-1]),
                low_intermediate_observed_percent=100*g[0]/sum(g[:-1]))


def yang(d):
    doc=pdf(d,'cn2022')
    p2,p3,p4=(pag(doc,i) for i in (2,3,4))
    need(p2,'pTisN0M0','微浸润')
    need(p3,'Positive (＜2 mm)','Negative (≥2 mm)','1 174 (99.1)','11 (0.9)')
    need(p4,'Carcinoma in situ 18','Invasive carcinoma 12','Distant metastasis 4',
         'Lymph nodes in the axillary area 1','Lymph nodes in the collarbone area 2')
    need(pag(doc,6),'LI C Y, YANG Y L, WANG J F')
    assert any(11==x[0] for x in doc[3].get_images())
    return dict(n=1185,stage='pTisN0M0',locoregional=16,contralateral_in_situ=18,
                contralateral_invasive=12,distant_metastasis=4,reported_any_failure=50,
                margin_at_least_2mm_called_negative=1174,margin_below_2mm_called_positive=11)


def main():
    a=ArgumentParser()
    a.add_argument('--download',action='store_true')
    a.add_argument('--cache',type=Path,default=Path('dcis-sources'))
    a.add_argument('--output',type=Path)
    arg=a.parse_args()
    spec=json.loads(Path(__file__).with_name('sources.json').read_text(encoding='utf-8'))
    if arg.download: arg.cache.mkdir(parents=True,exist_ok=True)
    d={}
    for s in spec['inputs']:
        name,path=s['file'],arg.cache/s['file']
        if arg.download and not path.exists():
            with urlopen(Request(s['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=75) as raw:
                path.write_bytes(raw.read())
        bs=path.read_bytes()
        assert (len(bs),sha256(bs).hexdigest())==(s['bytes'],s['sha256']),path
        d[name]=bs
    out={k:f(d) for k,f in [('Han101',han),('Li1299',li),('Ren617',ren),('Yang1185',yang)]}
    st=json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2)+'\n'
    if arg.output: arg.output.write_text(st,encoding='utf-8')
    else: print(st,end='')


if __name__=='__main__':
    main()
