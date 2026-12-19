"""Recompute WM figure and publication aggregate checks. Never output the per-column matrix."""
from argparse import ArgumentParser
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import json
from urllib.request import Request, urlopen

import fitz
from lxml import etree
import numpy as np
from PIL import Image
from scipy.stats import binomtest, chi2_contingency, fisher_exact


def norm(s):
    return ' '.join(s.replace('\u00ad','').replace('\u200b','').replace('％','%').split())


def tex(e):
    return norm(''.join(e.itertext()))


def pull(s, xp='//body//p'):
    root=etree.fromstring(s)
    return ' '.join(tex(p) for p in root.xpath(xp))


def require(t,*ks):
    assert all(k in t for k in ks),[k for k in ks if k not in t]


def pdf(d,k):
    return fitz.open(stream=d[k+'.pdf'],filetype='pdf')


def pg(doc,k):
    return norm(doc[k-1].get_text())


def infer(n,p,n_dec):
    w=.50000001*10**(-n_dec)
    t=[i for i in range(n+1) if abs(100*i/n-p)<w]
    assert len(t)==1,(n,p,t)
    return t[0]


def matrix(img, rect):
    """Classify chart tiles from a local source, with no serialization of tile identities."""
    arr=np.asarray(img,dtype=np.int16)
    x0,x1,y0,y1=rect
    cx=x0+(np.arange(39)+.5)*(x1-x0)/39
    cy=y0+(np.arange(10)+.5)*(y1-y0)/10
    m=[]
    for y in cy:
        row=[]
        for x in cx:
            r,g,b=np.median(arr[round(y)-2:round(y)+3,round(x)-2:round(x)+3],axis=(0,1))
            if g-r>=30 and g-b>=30: v=1
            elif b-r>=36 and g-r>=25: v=0
            elif max(r,g,b)-min(r,g,b)<=18 and min(r,g,b)>145: v=-1
            else: raise AssertionError('unclassified official figure color')
            row.append(v)
        m.append(row)
    return np.asarray(m,dtype=np.int8)


def cnt(x):
    return int(np.sum(x))


def tests(a):
    d={'Pearson_uncorrected':float(chi2_contingency(a,correction=False).pvalue),
       'likelihood_ratio':float(chi2_contingency(a,correction=False,lambda_='log-likelihood').pvalue)}
    if len(a)==2: d['Fisher_two_sided']=float(fisher_exact(a).pvalue)
    return d


def tissue(d,optional_jpeg=None):
    doc=pdf(d,'tissue')
    assert 11 in [r[0] for r in doc[2].get_images()]
    p=fitz.Pixmap(fitz.csRGB,fitz.Pixmap(doc,11))
    assert (p.width,p.height,p.n)==(1772,720,3)
    ru=Image.frombytes('RGB',(p.width,p.height),p.samples)
    m=matrix(ru,(203,1649,47,567))
    # The publisher-indexed figure rendition is a second digitization check
    # when independently retrieved from the article page.
    if optional_jpeg is not None:
        q=Image.open(BytesIO(optional_jpeg)).convert('RGB')
        assert q.size==(694,249)
        assert np.array_equal(m,matrix(q,(72,651,0,208)))
    assert (cnt(m[0]==1),cnt(m[0]==0))==(32,7)
    ref=m[0]
    assert np.array_equal(ref,(m[1:]==1).any(axis=0))
    assert np.all((m[1:]>=0).sum(axis=0)>=2)
    zz=pull(d['tissue.xml'])
    require(zz,'似然比χ2检验','113例次','49例采用NGS','51例采用AS-PCR',
            '骨髓MYD88突变阳性率为81%（16例），外周血MYD88突变阳性率为53%（17例）',
            'P＝0.040','P＝0.030','39例患者进行了≥2次')
    require(pull(d['tissue.xml'],'//fig[@id="figure1"]/caption'),
            '1次MYD88突变阳性即认为该患者阳性')
    require(pg(doc,3),'75%', '0.030')
    names=['ref','NGS_LN','AS_PCR_PB','AS_PCR_LN','NGS_BM','AS_PCR_BM','Sanger_LN','NGS_PB','Sanger_PB','Sanger_BM']
    per={}
    for i in range(1,10):
        present=m[i]>=0
        t=m[i]==1
        agree=(m[i]==ref)&present
        other_ref=(np.delete(m[1:],i-1,axis=0)==1).any(axis=0)
        per[names[i]]={'present':cnt(present),'positive':cnt(t),'matches_published_composite':cnt(agree),
                       'matches_other_rows_composite':cnt((m[i]==other_ref)&present),
                       'sole_positive_in_figure':cnt(t&~other_ref)}
    assert [(per[k]['matches_published_composite'],per[k]['present']) for k in ['NGS_LN','NGS_BM','NGS_PB','AS_PCR_LN','AS_PCR_BM','AS_PCR_PB']]==[(18,18),(13,13),(3,4),(14,15),(10,11),(14,16)]
    fitag={}
    for key,idx,full in [('NGS',(1,4,7),49),('AS_PCR',(2,3,5),51),('Sanger',(6,8,9),13)]:
        a=(m[list(idx)]>=0)
        has=cnt(a.any(axis=0))
        assays=cnt(a)
        fitag[key]={'figure_assay_cells':assays,'figure_distinct_columns':has,
                    'repeated_assignments':assays-has,'full_report_assay_count':full,
                    'maximum_distinct_if_same_full_assay_pool':full-(assays-has)}
    paired={}
    for a,b in [(1,4),(1,7),(4,7),(3,2),(5,2)]:
        present=(m[a]>=0)&(m[b]>=0)
        carg=(m[a]==ref)&present
        barg=(m[b]==ref)&present
        x,y=cnt(carg&~barg),cnt(barg&~carg)
        paired[names[a]+'_vs_'+names[b]]={'matched_columns':cnt(present),
                                        'discordants':[x,y],
                                        'exact_two_sided':(float(binomtest(x,x+y).pvalue) if x+y else (1.0 if cnt(present) else None))}
    tbl_as={}
    # Positivity denominators stated in §4 and the only integer compatible with each rounded value.
    for key,den,pct in [('AS_PCR_PB',17,53),('AS_PCR_LN',18,78),('AS_PCR_BM',16,81),
                        ('NGS_PB',9,67),('NGS_LN',21,86),('NGS_BM',19,90)]:
        if key=='NGS_BM':
            candidates=[x for x in range(den+1) if round(round(100*x/den,1))==pct]
            assert candidates==[17]
            total=candidates[0]
            rounding='two-stage rounding via 89.5% would yield the printed 90%'
        else:
            total=infer(den,pct,0)
            rounding='ordinary nearest whole percent'
        tbl_as[key]={'full_positive_inferred':total,'full_denominator':den,'figure_positive':per[key]['positive'],
                     'figure_denominator':per[key]['present'],'figure_minus_full_positives':per[key]['positive']-total,
                     'rounding':rounding}
    assert tbl_as['AS_PCR_PB']['full_positive_inferred']==9 and tbl_as['AS_PCR_PB']['figure_positive']==10
    g_as=tests([[13,3],[9,8]])
    assert round(g_as['likelihood_ratio']/2,3)==.040
    src={'LN_vs_PB':tests([[18,0],[3,1]]),'BM_vs_PB':tests([[13,0],[3,1]]),
         'three_groups':tests([[18,0],[13,0],[3,1]]),
         'raw_tissue_pooled_vs_PB':tests([[31,0],[3,1]])}
    assert round(src['LN_vs_PB']['Pearson_uncorrected'],3)==.030
    return dict(n_full=66,n_figure=39,figure_assay_tiles=cnt(m[1:]>=0),figure_reference_positive=32,
                graph_row_frequencies=per,assay_versus_donor=fitag,full_vs_plot_positivity=tbl_as,
                reported_NGS_composite_accuracy_P=.030,published_likelihood_ratio_approach=True,
                reported_AS_PCR_BM_vs_PB_positivity_P=.040,AS_PCR_BM_vs_PB_positivity_alternatives=g_as,
                half_likelihood_ratio_tail_as_fingerprint=g_as['likelihood_ratio']/2,
                declared_NGS_accuracy_contrasts=src,NGS_three_group_fixed_margin_exact=4/35,
                paired_reference_agreement=paired,figure_obj=11,figure_pdf_page=3,decoded_native_rgb_sha256=sha256(p.samples).hexdigest())


def registry(d):
    doc=pdf(d,'wm1274')
    zz=pull(d['wm1274.xml'])
    require(zz,'1,420 LPL/WM','1,274 patients with newly diagnosed WM','47 patients in the oligosecretory WM group and 607',
            '83.0% and 70.3%','IQR]: 6.4-10.5','Among the 34 evaluable oligosecretory patients, 21 (61.8%) achieved ≥PR',
            '8 (23.5%) achieved <PR','85.3% and 76.0%','CR 5.4%, ≥PR 57.1%, minor response 13.6%',
            '5 oligosecretory WM patients achieved CR','559 patients')
    require(pg(doc,2),'39/47 (83.0)','427/607 (70.3)','84 (67-105)','<35 g/L','14/26 (53.8)','496/912 (54.4)')
    n=(34,559)
    on=(5,21,8)
    hi=tuple(infer(n[1],k,1) for k in (5.4,57.1,13.6))
    assert hi==(30,319,76)
    p=lambda cnt,den:100*cnt/den
    rates={'oligosecretory_inclusive_PR_plus_MR':p(on[1]+on[2],n[0]),
           'oligosecretory_add_CR_separately':p(sum(on),n[0]),
           'measurable_inclusive_PR_plus_MR':p(hi[1]+hi[2],n[1]),
           'measurable_add_CR_separately':p(sum(hi),n[1])}
    check={ 'MYD88':tests([[39,8],[427,180]]),
            'CR':tests([[5,29],[30,529]])}
    assert round(check['MYD88']['Pearson_uncorrected'],3)==.065 and round(check['CR']['Fisher_two_sided'],3)==.043
    return dict(centers=35,source_frame=1420,analysis=1274,cohorts=[80,1194],
                printed_mutation_sentence_counts=[47,607],table_tested=[47,607],
                table_mutation_positive=[39,427],table_mutation_rate=[39/47,427/607],
                hb_IQR_body_g_per_L=[64,105],hb_IQR_table_g_per_L=[67,105],
                response_assessed=list(n),CR_PR_bucket_and_other_response={'oligosecretory':on,'measurable':hi},
                response_inclusive_and_exclusive_readings_percent=rates,controls=check,
                biopsies_high_positive_tested=[[14,26],[496,912]],biopsies_table_cutoff='>50%',biopsies_text_cutoff='≥50%',
                flow_cytometry_threshold_is_different_measure=True)


def cytogenetics(d):
    doc=pdf(d,'cyto')
    a=pull(d['cyto.xml'])
    require(a,'albumin <35 g/dL','34/60','5/5','194 had FISH results','23 had a single abnormality',
            'four had two abnormalities, and one had three','285 had serum immunoglobulin M','17 had immunoglobulin G','three had immunoglobulin A')
    require(pg(doc,3),'albumin <35 g/dL','34/60','5/5')
    require(pg(doc,2),'6/28','5/66','11/184','9/171','1/36','2/100')
    dct=[(6,28),(5,66),(11,184),(9,171),(1,36),(2,100)]
    assert sum(m for m,n in dct)==23+2*4+3
    return dict(all=305,paraprotein_types_IgM_IgG_IgA=[285,17,3],FISH_people=194,FISH_any_positive_people=28,FISH_total_positive_marker_counts=34,
                per_marker_positive_tested=dct,published_albumin_threshold_g_per_dL=35,
                literal_threshold_g_per_L=350,same_center_registry_threshold_g_per_L=35,
                albumin_subgroup_count=[5,5,34,60])


def main():
    a=ArgumentParser()
    a.add_argument('--cache',type=Path,default=Path('wm-sources'))
    a.add_argument('--download',action='store_true')
    a.add_argument('--output',type=Path)
    z=a.parse_args()
    spec=json.loads(Path(__file__).with_name('sources.json').read_text(encoding='utf-8'))
    if z.download: z.cache.mkdir(exist_ok=True,parents=True)
    d={}
    for s in spec['inputs']:
        name=s['file']; p=z.cache/name
        if z.download and not p.exists():
            with urlopen(Request(s['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=75) as r:
                p.write_bytes(r.read())
        t=p.read_bytes()
        assert (len(t),sha256(t).hexdigest())==(s['bytes'],s['sha256']),p
        d[name]=t
    extra=spec['optional_independent_figure_check']
    p=z.cache/extra['file']
    j=p.read_bytes() if p.exists() else None
    if j is not None: assert (len(j),sha256(j).hexdigest())==(extra['bytes'],extra['sha256'])
    out={'Zhang66':tissue(d,j),'Xiong1274':registry(d),'XiongCMJ305':cytogenetics(d)}
    s=json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2)+'\n'
    if z.output:z.output.write_text(s,encoding='utf-8')
    else:print(s,end='')


if __name__=='__main__':
    main()
