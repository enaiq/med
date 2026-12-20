#!/usr/bin/env python3
"""Recompute published aggregate vestibular schwannoma evidence."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json
from math import comb, erfc, sqrt
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen

import fitz
from lxml import html
import numpy as np
from PIL import Image, ImageOps

BASE=Path(__file__).resolve().parent
S=json.loads((BASE/'sources.json').read_text())['sources']


def sha(b):
    return sha256(b).hexdigest()


def flat(s):
    return ' '.join(s.split())


def compact(s):
    return re.sub(r'\s+|\u00ad', '', s)


def contains(t,*keys):
    for key in keys:assert compact(key).casefold() in compact(t).casefold(),key


def alltext(d,p):
    return d[p-1].get_text()


def stats(a,b,n,m,yates=False):
    N=n+m
    D=abs(a*m-b*n)
    if yates:D=max(0,D-N/2)
    return N*D*D/(n*m*(a+b)*(N-a-b)) if 0<a+b<N else 0.


def chi_p(v):
    return erfc(sqrt(v/2))


def fish(a,b,n,m):
    q=n+m;k=a+b
    def w(x):return comb(k,x)*comb(q-k,n-x)
    return sum(w(x) for x in range(max(0,n-q+k),min(n,k)+1) if w(x)<=w(a))/comb(q,n)


def native(d,page,xref):
    assert xref in {p[0] for p in d[page-1].get_images()}
    b=d.extract_image(xref)['image']
    im=Image.open(BytesIO(b)).convert('RGB')
    return im,{'page':page,'xref':xref,'width':im.width,'height':im.height,'image_sha256':sha(b)}


def ocr(im,mode=6,whitelist=None):
    q=BytesIO();im.save(q,format='PNG')
    args=['tesseract','stdin','stdout','--psm',str(mode)]
    if whitelist:args+=['-c','tessedit_char_whitelist='+whitelist]
    return subprocess.check_output(args,input=q.getvalue(),stderr=subprocess.DEVNULL).decode().strip()


def digits(im,x,y,foreground_is_bright,hw=22,hh=21):
    o=np.asarray(im.crop((x-hw,y-hh,x+hw,y+hh)).convert('L'))
    m=(o>205) if foreground_is_bright else (o<115)
    p=Image.fromarray((255*(~m)).astype(np.uint8))
    p=ImageOps.expand(p.crop(ImageOps.invert(p).getbbox()),border=4,fill=255)
    p=p.resize((p.width*5,p.height*5))
    for mode in (7,8,10,13):
        t=ocr(p,mode,'0123456789')
        if re.fullmatch(r'\d{1,2}',t):return int(t)
    raise ValueError((x,y,'number OCR empty'))


def shi(pdf,charts):
    d=fitz.open(pdf)
    contains(alltext(d,1),'93例患者','P=-0.81','P=-0.61','P=0.042')
    contains(alltext(d,2),'男30例','女63例','38例','55例')
    T1=[]
    for b in d[2].get_text('blocks'):
        if 570<b[1]<697 and b[0]>300:
            m=re.match(r'(.+?)\s+(\d{1,2})\s+(\d{1,2}\.\d)\s*$',flat(b[4]))
            if not m:continue
            label,n,p=m.groups()
            n=int(n);p=float(p)
            den=[i for i in range(n,3*93+1) if round(100*n/i,1)==p]
            T1.append({'row':label,'printed_n':n,'printed_pct':p,'at_n93_pct':round(100*n/93,5),
                       'rounding_backsolve_denominators':den})
    assert [i['printed_n'] for i in T1]==[5,78,79,85,85,82,85,81,85],T1
    assert all(i['rounding_backsolve_denominators']==[95] for i in T1[2:])
    tab=d[3]
    contains(tab.get_text(),'n=36','n=57')
    T2=[]
    for b in tab.get_text('blocks'):
        if 540<b[1]<642 and b[0]<75:
            m=re.match(r'(.+?)\s+(\d{1,2})\s+(\d{1,2})\s+(\d\.\d{3})\s+(\d\.\d{3})\s*$',flat(b[4]))
            if not m:continue
            label,a,b,chi,p=m.groups()
            a,b=int(a),int(b);chi,p=float(chi),float(p)
            res=[]
            for y in (False,True):
                u,v=(36,57)
                chi_model=stats(a,b,u,v,y)
                er=round(chi_p(chi_model),9)
                red=[(i,j) for i in range(a,u+1) for j in range(b,v+1)
                     if (i+j>a+b) and round(stats(a,b,i,j,y),3)==chi]
                res.append(dict(chi2=round(chi_model,8),p=er,matched_smaller_per_row_margins=red))
            T2.append(dict(row=label,positive=[a,b],negative=[36-a,57-b],
                           printed_chi2=chi,printed_p=p,printed_chi_implied_p=round(chi_p(chi),8),
                           count_sum_compare_T1=[a+b,T1[len(T2)+2]['printed_n']],
                           pearson=res[0],yates=res[1],fisher_two_sided=round(fish(a,b,36,57),9)))
    assert len(T2)==7 and T2[5]['positive']==[25,54],T2
    assert all(all(not x[z]['matched_smaller_per_row_margins'] for z in ('pearson','yates')) for x in T2)
    contains(alltext(d,5),'对124例经MRI确诊的患者','66.7%','Kalmanson等[20]',
             'Bathla等[21]','外淋巴样本','蛋白组学')
    contains(alltext(d,6),'[12] Welby','[18] Welby','[19] Takeda','[20] Edvardsson','[21] Kalmanson','[22] Bathla')
    assert 'P=-0.81' in compact(alltext(d,3)),compact(alltext(d,3))[:300]
    # Both image files here contain only printed aggregate pie charts.
    pies=[]
    for which,pcts in enumerate(([2,12,12,17,15,16,26],[3,16,29,9,33,8,2]),1):
        im=Image.open(charts[which-1])
        nums=[[i for i in range(94) if round(100*i/93)==p] for p in pcts]
        assert all(len(i)==1 for i in nums) and sum(i[0] for i in nums)==93
        pies.append(dict(fig=which,printed_pcts_manual_native_read=pcts,
                         counts_at_n93=[i[0] for i in nums],file_size_px=list(im.size)))
    return {'patients':93,'size_groups':[36,57],'T1':T1,'T2':T2,
            'published_figure_controls':pies,'Park_reference_p471':{'n_printed':124,'pct_applied_to_either_small_or_intracanalicular':66.7},
            'references_p471_p472':{'12_and_18_same_DOI':'10.3174/ajnr.A8498','study_tissue_matches_20_not_19':'10.1038/s41598-024-64352-6',
                                    'Kalmanson_matches_21_not_20':'10.1097/MAO.0000000000004252','Bathla_matches_22_not_21':'10.1097/MAO.0000000000001150'}}


def park(pdf):
    d=fitz.open(pdf)
    contains(alltext(d,1),'Forty patients diagnosed','66.7%','73.3%','90.3%')
    t=alltext(d,5)
    contains(t,'Intracanalicular 4 11 73.3','long-axis diameter ＜10 mm 3 6 66.7','3 25 90.3')
    return {'patients':40,'all':[34,40],'intracanalicular':[11,15],
            'strictly_below_10mm':[6,9],'10mm_to_below_30mm':[25,28],
            'all_at_least_10mm_from_table4':[28,31]}


def get_cells(a):
    # Three-decimal article values, independent integer cases with conventional rounding.
    ac,se,sp=a
    out=[]
    for p in range(1,129):
        for k in range(1,129-p):
            for tp in range(max(0,round(se*p)-1),min(p,round(se*p)+1)+1):
                if round(tp/p,3)!=se:continue
                for tn in range(max(0,round(sp*k)-1),min(k,round(sp*k)+1)+1):
                    if round(tn/k,3)==sp and round((tp+tn)/(p+k),3)==ac:
                        out.append({'n':p+k,'positive_label_count':p,'TP':tp,'TN':tn,'FN':p-tp,'FP':k-tn})
    return sorted(out,key=lambda x:(x['n'],x['positive_label_count']))


def zhao(pdf):
    d=fitz.open(pdf)
    contains(alltext(d,6),'86 VSs specimens obtained from 84 patients','of these, two additional specimens',
             'sensitivity + 1 − specificity','independent cohort of VSs')
    contains(alltext(d,18),'performed on 78 VSs','50 NF2-SWN VSs','128 samples','n = 90','n = 38')
    contains(alltext(d,10),'leave-one-out cross-validation','9 (29.0%)','31 (71.0%)','28 (81.8%)',
             'A cohort of 70 patients with NF2-SWN from our previously published study')
    contains(alltext(d,22),'in the validation cohort','Optimal cut-off points (Youden index)','Table of performance metrics')
    f1,s1=native(d,7,82); f2,s2=native(d,9,104); f8,s8=native(d,21,253)
    ih=[digits(f1,x,703,False)for x in (227,615)]
    pn=[digits(f1,x,526,False)for x in (228,618)]
    assert ih==[83,45] and pn==[84,71]
    dd=[digits(f2,x,y,bi) for x,y,bi in [(264,1052,False),(398,1052,True),(264,1183,True),(398,1183,False)]]
    assert dd==[1,46,39,0],dd
    e=ocr(f2.crop((694,1025,1312,1309)))
    ep=re.findall(r'(IES|IDS)\s+(\d+(?:\.\d+)?)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+)',e)
    assert len(ep)==2 and [float(ep[0][3]),int(ep[0][4]),int(ep[1][4])]==[1.01,40,46],ep
    r1={}
    a,b,c,k=dd
    for lab, tp, obs, pred in [('IES',c,c+k,a+c),('IDS',b,a+b,b+k)]:
        r1[lab]={'observed_support':obs,'predicted_count':pred,'precision':round(tp/pred,8),
                 'recall':round(tp/obs,8),'F1':round(2*tp/(obs+pred),8)}
    f8a=ocr(f8.crop((0,260,672,477)))
    contains(f8a,'(n=90)','(n=38)')
    f8f=ocr(f8.crop((1220,1395,1861,1775)))
    pat=r'(CD68|Iba\w*|CD163)\s+(\d\.\d{3})\s+(\d\.\d{3})\s+(\d\.\d{3})'
    trs=re.findall(pat,f8f)
    assert len(trs)==3, f8f
    val={}
    for (lab,*vals),canon in zip(trs,['CD68','Iba1','CD163']):
        f=list(map(float,vals))
        matches=get_cells(f)
        val[canon]={'reported_accuracy_sensitivity_specificity':f,
                    'matches_up_to_reported_38':[i for i in matches if i['n']<=38],
                    'matches_up_to_IHC_128':matches,
                    'printed_formula_at_reported_metrics':round(f[1]+1-f[2],7),
                    'standard_youden_at_reported_metrics':round(f[1]+f[2]-1,7)}
    assert [len(x['matches_up_to_reported_38']) for x in val.values()]==[0,1,1],val
    red=[]
    rgb=np.asarray(f8,dtype=np.int16)
    r,g,b=rgb.transpose(2,0,1)
    mask=(r>=90)&(r>g+35)&(r>b+25)
    # Left "1.00" black axis, top scale mark near 1455, bottom y=0
    # near 1724. Confirm three separate interior red cutoff points.
    for (left,right,xsp1,xsp0,ytp1,ytp0) in [
         (162,235,171,424,1460,1719),(509,585,517,772,1465,1719),(856,935,870,1118,1465,1719)]:
        a=np.argwhere(mask[1440:1525,left:right])
        assert len(a)>25
        y,x=(np.median(a,axis=0)+[1440,left]).tolist()
        assert xsp1<x<xsp0 and ytp1<y<ytp0
        red.append({'point_xy_center':[x,y],'red_pixel_count':len(a),
                    'axes_endpoints_xy':[xsp1,xsp0,ytp1,ytp0],
                    'sensitivity_approx':round((ytp0-y)/(ytp0-ytp1),4),
                    'x_numeric_on_printed_reverse_axis_approx':round(1-(x-xsp1)/(xsp0-xsp1),4)})
    return {'native_assets':{'Figure_1':s1,'Figure_2':s2,'Figure_8':s8},
            'Figure_1A_patients':pn,'Figure_1A_IHC_this_and_previous':ih,
            'p18_IHC_this_and_previous':[78,50], 'IHC_totals':[sum(ih),78+50],
            'Figure2d_observed_order_IDS_IES__predicted_order_IES_IDS':[dd[:2],dd[2:]],
            'Figure2d_recalculated_metrics':r1,'Figure2e_metrics':ep,
            'Figure8_design_training_validation':[90,38], 'Figure8f_metrics_and_integer_tables':val,
            'Figure8e_intermediate_marked_cutoffs':red, 'printed_Youden_max_at_all_positive':2,
            'correct_Youden_at_all_positive':0,
            'Table1_percent_checks':[{'denom':40,'counts':[9,31],'printed':[29.,71.],'recalc':[22.5,77.5]},
                                     {'denom':33,'count':28,'printed':81.8,'recalc':round(100*28/33,8)}]}


def xuan(pdf):
    d=fitz.open(pdf)
    contains(alltext(d,1),'51 cases were T4b','19.0%')
    contains(alltext(d,4),'T4b 50 (50%)','90.0%, 6.0%,','Near-total removal 4 (4%)',
             'Subtotal removal 6 (6%)','44 patients with feasible hear','10 (22.7%)')
    return {'patients':100,'Hannover_T1_to_T4a_sum':49,'T4b_abstract':51,'T4b_table1':50,
            'GTR_NTR_STR_results':[90,6,4],'GTR_NTR_STR_table3':[90,4,6],
            'baseline_hearing_feasible':44,'abstract_retention_pct':19.0,
            'results_retained':10,'retention_results_recalc_pct':round(100*10/44,6),
            'integer_numerator_at_n44_matching_19_pct':[i for i in range(45) if round(100*i/44,1)==19.0]}


def zhao_old_meta(b):
    h=html.fromstring(b)
    p=[]
    for v in h.xpath('//p'):
        t=flat(v.text_content())
        if ('on a cohort of 70 patients' in t or 'Bulk RNA-seq, DNA-seq and snRNA-seq data generated' in t):
            p.append(t)
    assert len(p)==2,p
    return p


def inputs(dest,fetch):
    if fetch:dest.mkdir(exist_ok=True,parents=True)
    def get(s):
        p=dest/s['file']
        if fetch:
            last=None
            for u in [s['direct'],*s.get('additional_urls',[])]:
                try:
                    with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0','Referer':s['landing']}),timeout=25) as r:
                        b=r.read()
                    if 'canonical_sha256' not in s and sha(b)!=s['sha256']:
                        raise RuntimeError('publisher representation differs')
                    p.write_bytes(b)
                    break
                except Exception as e:last=e
            else:raise last
        b=p.read_bytes()
        if 'canonical_sha256' in s:
            canon=json.dumps(zhao_old_meta(b),ensure_ascii=False,separators=(',',':')).encode()
            assert sha(canon)==s['canonical_sha256'],s['id']
        else: assert sha(b)==s['sha256'],s['id']
        return s['id'],p
    with ThreadPoolExecutor(8) as t:
        return dict(t.map(get,S))


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--source-dir',type=Path,default=Path('cache'))
    a.add_argument('--fetch',action='store_true')
    opt=a.parse_args()
    p=inputs(opt.source_dir,opt.fetch)
    v={'shi':shi(p['shi'],[p['shi_fig1'],p['shi_fig2']]),'park':park(p['park']),
       'zhao':zhao(p['zhao']), 'xuan':xuan(p['xuan']),'zhao_prior':{'patients_as_declared':70,'deposit':'HRA002762'}}
    print(json.dumps(v,ensure_ascii=False,sort_keys=True,indent=2))


if __name__=='__main__':
    main()
