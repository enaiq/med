"""Verify aggregate, label, and citation-level thoracic NUT publication claims."""
from argparse import ArgumentParser
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import json, os, re, subprocess
from urllib.request import Request, urlopen

import fitz
from lxml import etree as E
import numpy as np
from PIL import Image


def norm(s):
    return ' '.join(s.replace('\u00ad','').replace('\u200b','').replace('ﬁ','fi').replace('ﬂ','fl').split())


def tx(a):
    return norm(''.join(a.itertext()))


def xml(d,k):
    return E.fromstring(d[k+'.xml'])


def pdf(d,k):
    return fitz.open(stream=d[k+'.pdf'],filetype='pdf')


def alltext(e,xp):
    return ' '.join(tx(x) for x in e.xpath(xp))


def pg(d,p):
    return norm(d[p-1].get_text())


def ck(t,*subs):
    assert all(s in t for s in subs),[s for s in subs if s not in t]


def tab(e,key):
    return [[tx(c) for c in row.xpath('th|td')]
            for row in e.xpath(f'//table-wrap[@id="{key}"]//tr')]


def im(d,page,ref):
    assert ref in [a[0] for a in d[page-1].get_images()]
    q=fitz.Pixmap(d,ref)
    if q.n!=3: q=fitz.Pixmap(fitz.csRGB,q)
    assert q.n==3
    return q


def ocr(f,box=None):
    if box:
        im=Image.frombytes('RGB',(f.width,f.height),f.samples)
        s=BytesIO()
        im.crop(box).save(s,format='PNG')
        b=s.getvalue()
    else:
        b=f.tobytes('png')
    out=subprocess.run(['tesseract','stdin','stdout','--psm','11','-l','eng'],input=b,
                       capture_output=True,check=True,env=dict(os.environ,OMP_THREAD_LIMIT='1'))
    return norm(out.stdout.decode())


def pooled(d):
    z=xml(d,'pool62')
    p=pdf(d,'pool62')
    cap=alltext(z,'//fig[@id="f7"]/caption')
    ck(cap,'survival was significantly longer in patient with pleural effusion','P = 0.002')
    tn=tab(z,'T1')
    th=tab(z,'T2')
    f=next(v for v in tn if v[0]=='Pleural effusion, %')
    h=next(v for v in th if v[0]=='Pleural effusion (vs. None)')
    assert f==['Pleural effusion, %','45','29 (64.44%)']
    assert h[1:]==['2.68 (1.36 - 5.31)','0.005','3.70 (1.52-9.03)','0.004']
    ck(pg(p,9),'significantly longer','pleural effusion','P = 0.002')
    i=im(p,9,101)
    assert (i.width,i.height)==(1535,1422)
    rgb=np.frombuffer(i.samples,np.uint8).reshape(i.height,i.width,3).astype(np.int16)
    r,g,b=rgb.transpose(2,0,1)
    red=(r-g>=35)&(r-b>=30)
    blue=(b-r>=35)&(b-g>=27)
    def level(q,x,y0=10,y1=444):
        v=np.flatnonzero(q[y0:y1,x])+y0
        assert len(v) and int(v.max()-v.min())<14,(x,v.tolist())
        return float(np.median(v))
    xb=1125
    yr,yb=level(red,xb),level(blue,xb)
    assert yb-yr>100
    # Panel B: y=29 maps to 100%; y=433 to 0%.
    percent=lambda a:100*(433-a)/(433-29)
    # In the lower part of panel B, text “None” is red and “Pleural effusion” blue.
    assert int(red[553:588,800:912].sum())>int(blue[553:588,800:912].sum())+50
    assert int(blue[602:649,793:908].sum())>int(red[602:649,793:908].sum())+50
    ck(ocr(i,(792,223,1510,665)),'Pleural effusion','None','29','16')
    # Same published plate, panel A marks female red and male blue.
    assert int(red[548:590,1:100].sum())>int(blue[548:590,1:100].sum())+50
    assert int(blue[603:655,1:100].sum())>int(red[603:655,1:100].sum())+50
    assert level(red,237)<level(blue,237)
    j=im(p,5,47)
    assert (j.width,j.height)==(1343,1279)
    o=ocr(j)
    ck(o,'PubMed','Web of Science','788','534','254','201','53','24','29')
    ck(alltext(z,'//abstract//p'),'Twenty-nine records, including ours, involving 62 cases')
    ck(alltext(z,'//body//p'),'29 studies in our analysis, providing data on 61 cases','An additional 61 cases')
    a,b0,pool,after=254,534,788,254
    assert a+b0==pool and after-201==53 and 53-24==29
    return dict(pooled_people=62,source_report_count_in_fulltext=29,source_cases_in_fulltext=61,
                self_reported_cases=1,abstract_includes_self_in_29=True,
                effusion=[29,16],fig7B_effusion_curve='blue',fig7B_none_curve='red',
                fig7B_caption_claim='with effusion longer',fig7B_caption_logrank_P=.002,
                effusion_unadjusted_HR=2.68,effusion_adjusted_HR=3.70,
                fig7B_percent_near_10months=dict(pleural_effusion=percent(yb),none=percent(yr)),
                fig7B_fig_pdf_page=9,fig7B_fig_pdf_xref=101,
                fig7_decoded_sha256=sha256(i.samples).hexdigest(),
                fig5_fig_pdf_page=5,fig5_fig_pdf_xref=47,
                fig5_decoded_sha256=sha256(j.samples).hexdigest(),
                figure5=dict(db_input=[a,b0],reported_total=pool,after_dedup=after,
                             floor_if_only_cross_database_dedup=max(a,b0),min_additional_WoS_reduction=b0-after,
                             title_excluded=201,fulltext=53,fulltext_excluded=24,final_studies=29))


def citation(d):
    s=xml(d,'sholl')
    a=alltext(s,'//abstract//p')
    ck(a,'eight cases','one additional case from 166','Median overall survival was 2.2 months')
    g=xml(d,'refs-pubmed')
    gx=g.xpath('//PubmedArticle[MedlineCitation/PMID="29356890"]')[0]
    q=alltext(gx,'.//Article/Abstract/AbstractText')
    ck(q,'119','Median OS for the entire cohort was only 5 months')
    c=xml(d,'cn2021')
    t=alltext(c,'//body//p')
    ck(t,'8例患者的平均生存期仅2.2个月','119例NUT癌的5.5个月平均生存期','其中位生存期仅5个月')
    row=next(v for v in tab(c,'Table2') if 'Sholl' in v[0])
    assert 'Median 2.2' in row[-1]
    r=E.HTML(d['repeated21.html'])
    k=alltext(r,'//p')
    ck(k,'average survival time of 8 patients was only 2.2 months','5.5-month average survival time of 119 cases')
    q=xml(d,'repeated25')
    ck(alltext(q,'//body//p'),'average overall survival (OS) of the eight patients was 2.2 months',
       'average OS of 5.5 months of 119 patients with primary pulmonary NMC')
    ck(pg(pdf(d,'repeated25'),3),'2.2 months','5.5 months of 119')
    return dict(Sholl_original_median_months=2.2,Sholl_referral_count=8,
                Sholl_inhouse_pos_tested=[1,166],Giridhar_original_all_sites_count=119,
                Giridhar_original_median_months=5,
                cn2021_Table2_Sholl_estimator='median',cn2021_discussion_labels=['mean','mean'],
                cn2021_discussion_pair=[2.2,5.5],other_reports_repeating_pair=['Diagn Pathol 2021','Respirol Case Rep 2025'],
                later_2025_labels_119_as_primary_pulmonary=True)


def site(d):
    a=xml(d,'chau')
    ax=alltext(a,'//abstract//p')
    ck(ax,'group A is nonthoracic primary','n = 12, median OS = 36.5 months','group B is nonthoracic primary',
       'n = 45, median OS = 10 months','group C is thoracic primary','n = 67, median OS = 4.4 months')
    ck(alltext(a,'//fig/caption'),'Nonthoracic primary tumors include head and neck, bone, soft tissue')
    sec=alltext(xml(d,'review23'),'//body//p')
    ck(sec,'group A was non-thymic primary','group B was non-thymic primary',
       'n = 12, median OS = 36.5 months','n = 45, median OS = 10 months','n = 67, median OS = 4.4 months')
    sec2=alltext(xml(d,'transfer26'),'//body//p')
    ck(sec2,'group A included non-thymic primary','group B included non-thymic primary','124 cases',
       '36.5 months','10 months','4.4 months')
    ck(pg(pdf(d,'review23'),4)+' '+pg(pdf(d,'review23'),5),'non-thymic')
    groups=[12,45,67]
    assert sum(groups)==124
    return dict(registry_survival_tree_n=124,group_sizes=groups,group_median_OS_months=[36.5,10,4.4],
                original_registration_groups=['nonthoracic','nonthoracic','thoracic'],
                subsequent_A_B_labels=['non-thymic','non-thymic'])


def material(d):
    w=xml(d,'cam')
    s=alltext(w,'//body//p')
    orig=xml(d,'fish-origin')
    candidates=[tx(p) for p in w.xpath('//body//p') if 'Probes of NUT were' in tx(p)]
    assert len(candidates)==1
    g=candidates[0].split('Probes of NUT were',1)[1].split('.')[0]
    # Compare code token membership in the two locus clauses without outputting probe reads.
    ids=set(re.findall(r'\b\w*\d\w*\b',g))
    raw=[tx(x) for x in orig.xpath('//body//p') if 'Probes used for the 15q14 NUT breakpoint' in tx(x)]
    assert len(raw)==1 and len(ids)==4
    pre,post=raw[0].split('Probes used for the 19p13.1 BRD4 breakpoint',1)
    assert all(x in pre for x in ids) and all(x not in post for x in ids)
    caption=alltext(w,'//fig[@id="cam44096-fig-0003"]/caption')
    ck(caption,'red and green probes covering BRD4 and NUT','doublets demonstrate fusion')
    assert re.search(r'BRD4[^\w]{1,2}NUT rearrangement was confirmed in 11 patients \(91\.7%\)',s)
    doc=pdf(d,'cam')
    ck(pg(doc,2),'Dual','NUT')
    fp=[k for k in range(1,len(doc)+1) if 'doublets demonstrate fusion' in pg(doc,k)]
    assert fp, 'Figure 3 captions'
    return dict(figure_3_pdf_page=fp[0],case_pool=12,reported_specific_partner_calls=11,
                named_method_probe_count_at_15q14_NUTM1=4,named_method_probe_count_at_19p13_1_BRD4=0,
                original_probe_locations_are_distinct=True,
                figure_color_labels=['BRD4','NUTM1'],
                figure_calls_two_locus_coincidence=True)


def main():
    a=ArgumentParser()
    a.add_argument('--download',action='store_true')
    a.add_argument('--cache',type=Path,default=Path('nut-sources'))
    a.add_argument('--output',type=Path)
    arg=a.parse_args()
    sp=json.loads(Path(__file__).with_name('sources.json').read_text(encoding='utf-8'))
    if arg.download: arg.cache.mkdir(parents=True,exist_ok=True)
    d={}
    for c in sp['inputs']:
        name=c['file']; p=arg.cache/name
        if arg.download and not p.exists():
            req=Request(c['url'],headers={'User-Agent':'Mozilla/5.0'})
            with urlopen(req,timeout=75) as src: p.write_bytes(src.read())
        v=p.read_bytes()
        assert (len(v),sha256(v).hexdigest())==(c['bytes'],c['sha256']),p
        d[name]=v
    z={'Zhao62':pooled(d),'mortality_citation_lineage':citation(d),'registry_site_lineage':site(d),'Xie12_molecular_labels':material(d)}
    s=json.dumps(z,ensure_ascii=False,sort_keys=True,indent=2)+'\n'
    if arg.output: arg.output.write_text(s,encoding='utf-8')
    else: print(s,end='')


if __name__=='__main__':
    main()
