#!/usr/bin/env python3
"""Reconcile printed PFS counts and the exact supplement; optional raw file verification."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from statistics import median, NormalDist
from math import comb, sqrt, erfc
import json, os, re, subprocess, tempfile, unicodedata
from xml.etree import ElementTree as ET
from zipfile import ZipFile
ROOT=Path(__file__).resolve().parent


def canon(t):
    return re.sub(r'[\s\u00ad\u200b\ufeff]', '', unicodedata.normalize('NFKC',t)).casefold().replace('‐','-').replace('−','-')


def paper_peek(p,fmt):
    if fmt=='pdf':
        bounds=['-f','48','-l','48'] if p.name=='degro-mint.pdf' else []
        return subprocess.check_output(['pdftotext','-layout',*bounds,str(p),'-'],stderr=subprocess.DEVNULL,timeout=15).decode()
    if fmt=='xml':
        return ' '.join(ET.parse(p).getroot().itertext())
    if fmt=='docx':
        with ZipFile(p) as z:
            return ' '.join(ET.fromstring(z.read('word/document.xml')).itertext())
    return p.read_text(errors='replace')


def fisher(a,b,c,d):
    n=a+b+c+d; r=a+b; k=a+c; den=comb(n,r); obs=comb(k,a)*comb(n-k,r-a)
    terms=(comb(k,i)*comb(n-k,r-i) for i in range(max(0,r+k-n),min(r,k)+1))
    return sum(t for t in terms if t<=obs)/den


def wilson(p,n,z):
    den=1+z*z/n; cen=(p+z*z/2/n)/den; half=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return cen-half,cen+half


def newcombe(a,n,b,m,z):
    p=a/n;q=b/m
    l=wilson(p-.5/n,n,z)[0];u=wilson(p+.5/n,n,z)[1]
    L=wilson(q-.5/m,m,z)[0];U=wilson(q+.5/m,m,z)[1]
    return p-q-sqrt((p-l)**2+(U-q)**2),p-q+sqrt((u-p)**2+(q-L)**2)


def regular(x):return round(x,10)


def run(a):
    q=a['shanghai_rct']; n,m=q['analyzed']; r1,r2=q['risk_at'][-1]; s=a['mint_reused']; g1,g2=q['deauville_score_group_n']; result={}
    assert q['censors_at']==[[0,0]]*3
    for i,mo in enumerate(q['month_grid'][1:]):
        risks=q['risk_at'][i+1]; left=[n-risks[0],m-risks[1]]; s1=q['supplement_not_achieving'][i]; a1=q['deauville_3_S1_events'][i]; a2=s1-a1; missing=sum(left)-s1
        scenarios=[]
        for k in range(missing+1):
            aa=a1+k; bb=a2+missing-k
            scenarios.append({'additional_events_allocated_to_Deauville_3':k,'stratum_3_events':aa,'stratum_1_2_events':bb,'Fisher_2sided':regular(fisher(aa,g1-aa,bb,g2-bb))})
        result[str(mo)]={'figure_events_by_arm':left,'figure_events_total':sum(left),'S1_complement_events':s1,'figure_minus_S1':missing,'S1_Fisher_2sided':regular(fisher(a1,g1-a1,a2,g2-a2)),'sensitivity_with_nested_missing_events':scenarios}
    p=r1/n; t=r2/m; margin=q['noninferiority_margin']; z=NormalDist().inv_cdf(.975)
    ci=newcombe(r1,n,r2,m,z)
    lo,hi=0.,10.
    for _ in range(80):
        mid=(lo+hi)/2
        if newcombe(r1,n,r2,m,mid)[0]>margin:lo=mid
        else: hi=mid
    wald=(p-t-margin)/sqrt(p*(1-p)/n+t*(1-t)/m)
    return {'milestone_reconciliation':result,
      'noninferiority':{'figure_implied_no_censor_probability':[p,t],'absolute_difference':regular(p-t),'newcombe_wilson_cc_95ci':list(map(regular,ci)), 'newcombe_one_sided_inversion_at_margin_conditional_p':regular(.5*erfc(hi/sqrt(2))),'wald_one_sided_conditional_p':regular(.5*erfc(wald/sqrt(2))),'criterion_retained':ci[0]>margin},
      'cohort':{'withdrawal_accounting':list(map(lambda x:x[0]-x[1],zip(q['randomized'],q['withdrawn']))),'randomized_total':sum(q['randomized']),'analyzed_total':sum(q['analyzed'])},
      'label_cross_checks':{'two_mint_OS_cells_equal_PFS_cells':s['shanghai_table4_OS_6y']==s['shanghai_table4_PFS_6y'],'FLYER_total_rituximab_each_arm':a['flyer']['total_rituximab'],'TTF_registered_vs_PFS_published':[a['flyer']['register_primary'],a['flyer']['primary_publication']],'China_phase_API_vs_article':[a['china_registration']['phase'],q['study_phase']],'China_rituximab_experimental_registered_detail_and_article':[a['china_registration']['experimental_description_adjuvant_R'],q['drug_cycles_from_randomization_rituximab_only'][0]]}}


def image_checks(raw,v):
    from PIL import Image
    with tempfile.TemporaryDirectory() as d:
        td=Path(d); p=raw/'china-rct.pdf'
        subprocess.run(['pdfimages','-f','7','-l','7','-j',str(p),str(td/'shi')],check=True)
        fig=Image.open(td/'shi-001.jpg')
        assert list(fig.size)==v['publication_visuals']['figure2a_full_embed_wh'],fig.size
        f=td/'ocr.png'; fig.crop(tuple(v['publication_visuals']['risk_ocr_crop_box'])).save(f)
        txt=subprocess.check_output(['tesseract',str(f),'stdout','--psm','6'],stderr=subprocess.DEVNULL,env={**os.environ,'OMP_THREAD_LIMIT':'1'},timeout=20).decode()
        counts=[re.findall(r'(\d+)\s*\(\s*(\d+)\s*\)',row) for row in txt.splitlines()]
        counts=[row for row in counts if len(row)>=3]
        assert len(counts)==2,(txt,counts)
        a=v['shanghai_rct']; expected=[[(str(a['risk_at'][i][arm]),str(a['censors_at'][i][arm])) for i in range(3)] for arm in range(2)]
        assert [row[:3] for row in counts]==expected,(txt,counts,expected)
        subprocess.run(['pdfimages','-f','48','-l','48','-j',str(raw/'degro-mint.pdf'),str(td/'mint')],check=True,stderr=subprocess.DEVNULL)
        im=Image.open(td/'mint-000.ppm').convert('RGB'); spec=v['mint_reused']['mint_source_figure']; assert list(im.size)==spec['width_height']
        minted=[]
        for label in ('PFS','OS'):
            zero,hundred=spec[f'axis_{label}_y0_y100']; line={}
            for arm in ('R','noR'):
                ys=[]
                for x in range(spec['x_scan'][0],spec['x_scan'][1]+1):
                    for row in range(hundred-5,hundred+165):
                        r,g,b=im.getpixel((x,row)); color=(r-max(g,b)>30 and g<110) if arm=='R' else (min(g,b)-r>65 and r<110)
                        if color:ys.append(row)
                mid=median(ys);line[arm]={'center_y':mid,'fraction_pct':regular(100*(zero-mid)/(zero-hundred)),'ink_y_span':[min(ys),max(ys)]}
            minted.append([label,line])
        return {'risk_ocr':[row[:3] for row in counts],'risk_plot_image_sha256':sha256(fig.tobytes()).hexdigest(),'mint_source_panel_b_d_pixel_support':dict(minted)}


def raw_checks(raw,v):
    ans={}
    for a in json.loads((ROOT/'sources.json').read_text())['sources']:
        p=raw/a['file']; h=sha256(p.read_bytes()).hexdigest(); assert h==a['sha256'],(p.name,h)
        t=canon(paper_peek(p,a['format'])); missing=[x for x in a['anchors'] if canon(x) not in t]; assert not missing,(p.name,missing)
        ans[p.name]={'sha256':h,'checked_anchors':len(a['anchors'])}
    for fn,sample in [('china-reg.json',v['china_registration']),('flyer-reg.json',v['flyer'])]:
        r=json.loads((raw/fn).read_text())['protocolSection'];assert r['identificationModule']['nctId']==sample['NCT']
    ans['china-rct.pdf'].update(image_checks(raw,v))
    return ans


def main():
    ap=ArgumentParser();ap.add_argument('--raw-dir',type=Path);args=ap.parse_args()
    v=json.loads((ROOT/'source-values.json').read_text());x=run(v)
    if args.raw_dir:x['raw_checks']=raw_checks(args.raw_dir,v)
    print(json.dumps(x,indent=2,ensure_ascii=False,sort_keys=True))
if __name__=='__main__':main()
