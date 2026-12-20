#!/usr/bin/env python3
"""Published DDCS aggregate audit, native Kaplan–Meier panel checks."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
import json
from math import sqrt
from pathlib import Path
import re
import subprocess
import unicodedata

import fitz
from lxml import html
import numpy as np
from PIL import Image
from scipy.ndimage import binary_opening
from scipy.stats import chi2_contingency

HERE = Path(__file__).resolve().parent
SOURCES = tuple(json.loads((HERE / 'sources.json').read_text(encoding='utf-8'))['sources'])


def decode(s):
    s = unicodedata.normalize('NFKC', s)
    s = re.sub(r'\xad\s*\n\s*', '', s)
    s = s.replace('\xad', '').translate(dict.fromkeys(map(ord, '‑–—−'), '-'))
    # join only alphabetic words divided by a printed line-wrap hyphen
    return re.sub(r'(?<=[A-Za-z])-\s*\n\s*(?=[A-Za-z])', '', s)


def compact(s):
    return re.sub(r'(%-)\s+(?=\d)',r'\1',' '.join(decode(s).split()))


def locate(s, tokens):
    assert all(t in s for t in tokens), [t for t in tokens if t not in s]


def group(p, s):
    m = re.search(p, s)
    assert m, p
    return m.groups()


def read(fold, s, dwn):
    file = fold / s['file']
    if dwn and not file.exists():
        subprocess.run(['curl','-fLsS','--retry','2','--max-time','90',s['download'],'-o',str(file)],check=True)
    b = file.read_bytes()
    if 'verified_html_meta_fields' in s:
        h=html.fromstring(b)
        v=[(i,h.xpath('//meta[@name=$name]/@content',name=i)) for i in s['verified_html_meta_fields']]
        f=json.dumps(v,ensure_ascii=False,separators=(',',':')).encode()
        assert sha256(f).hexdigest()==s['verified_html_meta_sha256'],s['id']
    else:
        assert len(b)==s['bytes'] and sha256(b).hexdigest()==s['sha256'],s['id']
    return s['id'],b


def get_pdf(b):
    assert b.startswith(b'%PDF-')
    return fitz.open(stream=b,filetype='pdf')


def native(d, p, n):
    x = d[p].get_image_info(xrefs=True)[n]
    q = fitz.Pixmap(d,x['xref'])
    if q.n!=3:
        q = fitz.Pixmap(fitz.csRGB,q)
    arr=np.frombuffer(q.samples,dtype=np.uint8).reshape(q.height,q.width,3)
    meta=dict(xref=x['xref'],native_size=[q.width,q.height],plot_bbox_pdf_pts=[round(t,4) for t in x['bbox']],
              decoded_rgb_sha256=sha256(q.samples).hexdigest())
    return arr,meta


def ocr(rgb, crop=None, psm='6'):
    if crop is not None:
        x0,y0,x1,y1=crop
        rgb=rgb[y0:y1,x0:x1]
    f=BytesIO()
    Image.fromarray(rgb).save(f,format='PNG')
    r=subprocess.run(['tesseract','stdin','stdout','--psm',psm], input=f.getvalue(),capture_output=True,check=True)
    return compact(r.stdout.decode())


def workflow(a,p):
    assert a.shape==(2134,2008,3)
    summary=ocr(a,psm='11')
    right=ocr(a,(890,233,1996,364))
    locate(summary,['353 Chondrosarcomas','135 Dedifferentiated','(n=74)','61 Dedifferentiated',
                    '(n=8)','53 Dedifferentiated','(n=4)','49 Dedifferentiated'])
    locate(right,['218'])
    locate(p,['limb central chondrosarcomas in this study was 13.8% (49/353)'])
    denom_max=61+218
    return dict(pathology_all=353,non_ddcs_removed=218,ddcs_any=135,pelvic_or_peripheral_ddcs_removed=74,
                central_appendicular_ddcs=61,incomplete_lost=8,not_operated=4,analytic_n=49,
                flow_central_appendicular_denominator_max=denom_max,
                implied_min_percent=round(100*61/denom_max,8),reported_percent=13.8,
                printed_fraction_recalc_percent=round(100*49/353,8),
                alternate_matched_analytic_lower_bound_pct=round(100*49/(49+218),8))


def selected_color(a,c):
    r,g,b=a.astype(np.int16).transpose(2,0,1)
    if c=='red':return (r-g>=60)&(r-b>=30)
    if c=='blue':return (b-r>40)&(g-r>18)&(b>130)
    if c=='green':return (g-r>18)&(g-b>16)&(g>100)
    raise ValueError(c)


def plateau(a,box,c,width):
    x0,y0,x1,y1=box
    h=binary_opening(selected_color(a[y0:y1,x0:x1],c),structure=np.ones((1,width),bool))
    ys=np.flatnonzero(h.any(1))
    levels=[]
    for ys0 in np.split(ys,np.flatnonzero(np.diff(ys)>2)+1):
        if len(ys0):
            xx=np.flatnonzero(h[ys0].any(0))
            levels.append((int(xx.min())+x0,int(xx.max())+x0,round(float(np.median(ys0))+y0,3)))
    # Axis and legends lie outside these crops; both endpoints increase for a monotone KM.
    return levels


def panel_geometry(osfig,pfsfig):
    assert osfig.shape==(1474,2008,3) and pfsfig.shape==(1453,2008,3)
    legend_a=ocr(osfig,(675,85,975,276))
    legend_b=ocr(osfig,(1620,0,1995,210))
    legend_d=ocr(osfig,(1620,746,2008,970))
    legend_d_pfs=ocr(pfsfig,(1630,742,2008,980))
    locate(legend_a,['Metastasis','No','Yes'])
    locate(legend_b,['Pathological fracture','Non-fracture'])
    assert legend_d.index('Intralesional') < legend_d.index('Marginal') < legend_d.index('Wide')
    assert legend_d_pfs.index('Wide') < legend_d_pfs.index('Marginal') < legend_d_pfs.index('Intralesional')
    boxes=dict(A_red_yes=[124,49,675,637],A_blue_no=[128,22,690,637],
               D_blue_intralesional=[1132,785,1550,1368],C_green_III=[125,795,265,1370])
    palettes=dict(A_red_yes='red',A_blue_no='blue',D_blue_intralesional='blue',C_green_III='green')
    all_levels={}
    for label,box in boxes.items():
        cc=palettes[label]
        all_levels[label]={}
        for w in (6,8,10,14):
            ls=plateau(osfig,box,cc,w)
            a0=[s[0] for s in ls];a1=[s[1] for s in ls]
            assert a0==sorted(a0) and a1==sorted(a1),(label,w,ls)
            all_levels[label][str(w)]=len(ls)
    assert all_levels['A_red_yes']['8']>=14 and all_levels['A_blue_no']['8']==1
    assert all_levels['D_blue_intralesional']['14']>=6
    assert all_levels['C_green_III']['8']>=6
    # Fig 3B's printed 100 and 150-month ticks have x centers 1594 and 1831.
    # The printed 1.0 and 0.0 lines correspond to rows ~34 and ~624.5.
    # Extract visible red y levels at the fixed axis-calibrated month, away from legend.
    x100,x150=1594.,1831.
    y_one,y_zero=34.,624.5
    rr=selected_color(osfig[23:644,1117:1540],'red')
    tx=lambda month: x100 + (month-100.)*(x150-x100)/50.
    def at(t):
        x=round(tx(t))
        ys,=np.where(rr[:,x-1117])
        assert len(ys)>0
        ym=float(np.median(ys))+23
        return dict(x_center_native_px=x,y_center_native_px=round(ym,4),
                    approximate_percent=round(100*(y_zero-ym)/(y_zero-y_one),5))
    t24=at(24)
    assert 64<t24['approximate_percent']<70
    early_l,late_l=[plateau(osfig,z,'blue',8) for z in ([130,20,200,629],[883,20,925,629])]
    assert len(early_l)==len(late_l)==1
    assert abs(early_l[0][2]-late_l[0][2])<=2
    return dict(crop_xyxy=boxes,horizontal_min_width_to_plateau_count=all_levels,
                A_nonmetastatic_blue_early_vs_late_row_centers=[early_l[0][2],late_l[0][2]],
                B_fracture_red_month24=t24, B_x_ticks_months_100_150_px=[x100,x150],
                B_y_p1_p0_px=[y_one,y_zero],OS_D_legend_blue_red_green=['Intralesional','Marginal','Wide'],
                PFS_D_legend_blue_red_green=['Wide','Marginal','Intralesional'],OS_upper_right='Pathological fracture')


def pearson(a,n,b,m):
    t=chi2_contingency([[a,n-a],[b,m-b]],correction=False)
    return dict(chi2=round(float(t.statistic),12),p=round(float(t.pvalue),12))


def li(d,source_html):
    pp=[compact(p.get_text()) for p in d]
    full=compact(html.fromstring(source_html).text_content())
    for v in [pp[0],full]:
        locate(v,['49.0% (35/49)','26.5% (14/49)','16.3% (9/49)','71.4% (35/49)','18.4% (9/49)'])
    locate(pp[1],['41 cases were stage IIB, 7 cases were stage III and 1 case was IIA'])
    locate(pp[5],['(A) metastasis at diagnosis, (B) surgical margin, (C) Enneking staging and (D) pathological fracture'])
    locate(pp[4],['Twenty-four patients deceased','Thirteen patients (26.5%) had metastasis at diagnosis',
                  '72.2% (95% CI 61.1%-83.3%)','38.9% (95% CI 27.1%-50.7%)','25.0% (95% CI 14.1%-35.9%)',
                  '66.7% (95% CI 52.5%-81.2%)','41.7% (95% CI 34.1%-49.3%)'])
    winners=list(map(int,group(r'Enneking staging IIA (\d+) 2.1% IIB (\d+) 71.4% IIIB (\d+) 26.5%',pp[3])))
    parsed2=list(map(int,group(r'Enneking staging 0.035 0.003 IIIB 1/(\d+),.*? IIB 31/(\d+),.*? IIA 2/(\d+),',pp[7])))
    locate(pp[3],['Surgical type Amputation 10 20.4% Limb salvage 39 79.6%',
                   'Surgical margin Intralesional 4 8.2% Marginal 11 22.4% Wide 34 69.4%',
                   'Grade of chondrogenic compoonents Grade I 34 69.4% Grade II 14 28.6% Grade III 1 2.0%'])
    locate(pp[5],['Thirty-eight patients underwent limb salvage surgery and eleven patients underwent amputations'])
    locate(pp[6],['100.0% (11/11)','63.1% (24/38)','(p = 0.012)','41.6% (5/12)','78.3% (29/37)','(p = 0.016)'])
    locate(pp[7],['Yes 5/12, (41.7) 2/12, (16.7) No 29/37, (78.4) 22/37, (59.5)',
                  'Wide 27/34, (79.4) 21/34, (61.8)',
                  'UPS 10/18, (55.6) 7/18, (38.9) Others 24/31, (77.4) 7/31, (22.6)',
                  'Osteosarcoma 17/24, (70.8) 10/24, (41.7) Others 17/25, (68.0) 14/25, (56.0)'])
    locate(pp[8],['Tumor necrosis rate 0.596 0.615 ≥50% 0.54 0.56-5.21'])
    first,firstm=native(d,2,0)
    osm,osmeta=native(d,5,0)
    pfsm,pfsmeta=native(d,6,0)
    p0=pearson(11,11,24,38);p1=pearson(11,11,23,38);p2=pearson(5,12,29,37)
    assert round(p1['p'],3)==.012 and round(p0['p'],3)!=.012 and round(p2['p'],3)==.016
    n=49
    os_n=[35,14,9]
    ps_at_one=11/12
    se=ps_at_one*sqrt(1/(12*11))
    locate(pp[4],['91.7% (95% CI 87.5%-95.9%)'])
    return dict(n=n,initial_metastatic=13,deceased_total=24,
                derived_baseline_nonmetastatic_deaths_min=24-13,
                initial_nonmetastatic_OS_2_5_10_pct=[72.2,38.9,25.0],
                pdf_images=dict(flow=firstm,OS=osmeta,PFS=pfsmeta),
                flow=workflow(first,pp[9]),figure_checks=panel_geometry(osm,pfsm),
                enneking_IIA_IIB_III=dict(table1=winners,prose=[1,41,7],table2=parsed2[::-1]),
                chondrogenic_component_grades=[34,14,1],
                abstract_OS_2_5_10_pct=[71.4,28.6,18.4],abstract_PFS_2_5_10_pct=[49.0,26.5,16.3],
                abstract_both_parenthetical_numerators=os_n,
                repeated_fraction_pct=[round(100*a/n,6) for a in os_n],
                lower_OS_bound_if_parenthetical_counts_truly_known_survivors_pct=[
                    round(100*a/min(n,a+24),6) for a in os_n],
                pathological_fracture_group_n=12,pathological_fracture_OS_2y_prose_versions_pct=[66.7,41.7],
                pathological_fracture_OS_1y_printed_point_ci_pct=[91.7,87.5,95.9],
                fracture_1y_unweighted_KM_one_event_Greenwood_se_pct=round(100*se,8),
                fracture_1y_unweighted_KM_untruncated_Wald_CI_pct=[round(100*(ps_at_one-1.95996398454*se),8),round(100*(ps_at_one+1.95996398454*se),8)],
                margin=dict(overall_wide=34,table1_amputation_limb_n=[10,39],prose_amputation_limb_n=[11,38],
                            printed_wide_n=[11,24],corrected_single_cell_candidate=[11,23],
                            p_printed_arms_recalc=p0,p_34_candidate=p1,fracture_wide_and_2y_Os_aggregate=p2),
                table2_UPS_PFS_partition_total=14,table2_osteosarcoma_PFS_partition_total=24,
                table3_necrosis_OS_HR_and_printed_CI=[.54,.56,5.21])


def control(cao,guide,pelvic,nav):
    q=get_pdf(cao);g=get_pdf(guide)
    n=compact(q[5].get_text())
    locate(n,['all 25 cases were of the central type','type I in 23 cases and type II in three'])
    z=compact(g[7].get_text())
    locate(z,['G3(高级别)','去分化软骨肉瘤','普通型软骨肉瘤'])
    pv=html.fromstring(pelvic)
    zh=compact(pv.xpath('//meta[@name="DC.description"]/@content')[0])
    locate(zh,['2000年1月至2017年12月','北京积水潭医院','骨盆原发恶性肿瘤患者(208例)'])
    nn=compact(html.fromstring(nav).text_content())
    locate(nn,['136 cases of pelvic chondrosarcoma','from January 2000 to December 2017','21 cases of dedifferentiated chondrosarcoma'])
    return dict(cao_imaging_type_total=25,cao_imaging_type_I_II=[23,3],
                cma_path_grade_whole_ddcs='G3',pelvic_primary_malignancy_n=208,
                pelvic_chondrosarcoma_n=136,pelvic_dedifferentiated_subset=21)


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--source-dir',type=Path,required=True)
    a.add_argument('--download',action='store_true')
    b=a.parse_args()
    if b.download:b.source_dir.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(6) as pool:
        d=dict(pool.map(lambda s: read(b.source_dir,s,b.download),SOURCES))
    ans=dict(primary=li(get_pdf(d['li_pdf']),d['li_html']),
             independent_controls=control(d['cao_pdf'],d['cn_path'],d['pelvic_cma'],d['nav_wprim']),
             source_integrity={i['id']:dict(raw_first_sha256=i['sha256'],
                 matched_html_meta_sha256=i.get('verified_html_meta_sha256')) for i in SOURCES})
    print(json.dumps(ans,indent=2,sort_keys=True,ensure_ascii=False))


if __name__=='__main__':
    main()
