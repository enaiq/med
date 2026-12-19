#!/usr/bin/env python3
"""Independent Wilms audit; downloads only fixed public sources; emits aggregates."""
import argparse
import gzip
import hashlib
import io
import json
import re
import tarfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen

import fitz
import numpy as np
from lxml import etree
from PIL import Image
from scipy import ndimage, stats
from scipy.optimize import linear_sum_assignment

HERE = Path(__file__).resolve().parent
NCBI = 'https://pmc-oa-opendata.s3.amazonaws.com/'
PUBMED = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=27806786,33657693,33850811&retmode=xml'
GEO = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197047'
SOURCES = {
    '13289429.pdf': (NCBI+'PMC13289429.1/PMC13289429.1.pdf','PDF p14 Fig 5D–F, image xref 203, RGB 2008×2406'),
    '13289429.xml': (NCBI+'PMC13289429.1/PMC13289429.1.xml','Methods Data acquisition / Prognostic; Results Fig 5; Data availability'),
    '8039786.xml': (NCBI+'PMC8039786.1/PMC8039786.1.xml','Table 1 vital status and Supplement DOI'),
    'tp2021-s1.pdf': (NCBI+'PMC8039786.1/tp-10-03-525-supplementary.pdf','NLM archive Table S1: first event, EFS time, vital status, OS time'),
    'tp2021-publisher-s1.pdf': ('https://cdn.amegroups.cn/static/public/TP-20-318-supplementary.pdf','Publisher Table S1, PDF p1; EFS/OS time in days'),
    'pubmed-historical.xml': (PUBMED,'Original authors’ indexed abstracts: PMID 27806786 / 33657693 (and comparator 33850811)'),
    'GSE197047-series.txt': (GEO+'&targ=self&view=full&form=text','Series summary, overall design and supplementary accession path'),
    'GSE197047-quick.txt': (GEO+'&targ=gsm&view=quick&form=text','16 Sample records: source_name_ch1 and library strategy'),
    'GSE197047-expression.txt.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE197nnn/GSE197047/suppl/GSE197047_gene_expression.txt.gz','Original GEO expression matrix, header columns only'),
    'timeROC_0.4.tar.gz': ('https://cran.r-project.org/src/contrib/Archive/timeROC/timeROC_0.4.tar.gz','R/timeROC_3.R, compute_iid_ss_competing_risks_2.R, ComputeIIDKM.R, and confint_ipcwROC.R'),
    '9510599.xml': (NCBI+'PMC9510599.1/PMC9510599.1.xml','2022 original source, Sample collection; RNA-seq; Data Availability'),
}
ROW = re.compile(r'TARGET-50-\w+\s+(?:Female|Male)\s+\d+\s+(.+?)\s+(\d+)\s+(Alive|Dead)\s+(\d+)')
X0, X1, Y0, Y1 = 1477, 1991, 1823, 2049
THRESHOLDS = [(65,34),(85,45),(90,65),(100,85),(120,100)]
ROUND = lambda f: round(float(f), 10)

def pdf_rows(path):
    with fitz.open(path) as d:
        lines = d[0].get_text(sort=True).splitlines()
    lines = [x for x in lines if 'TARGET-50-' in x]
    t = [ROW.search(x) for x in lines]
    # Match the specific source table, then discard every participant code.
    assert len(t) == 124 and all(t) and len({re.search(r'TARGET-50-\w+', x)[0] for x in lines}) == 124
    return [(m[1], int(m[2]), m[3], int(m[4])) for m in t]

def dots(rgb, a, b, blue=False):
    im = rgb[Y0:Y1, X0:X1].astype(np.int16)
    r,g,c = im[:,:,0], im[:,:,1], im[:,:,2]
    j,k = (c,r) if blue else (r,c)
    fg = (j > a) & (j-g > b) & (j-k > b)
    fg[:55,450:] = False  # mask colored legend, retain entire scatter window
    lab, n = ndimage.label(fg)
    centers=[]
    for i, s in enumerate(ndimage.find_objects(lab),1):
        j,k = np.where(lab[s] == i)
        if 7 < j.size < 110:
            centers.append([j.mean()+s[0].start+Y0, k.mean()+s[1].start+X0])
    return np.array(centers, dtype=float).reshape((-1,2))

def count_close(y, comp, tol=.03):
    # Maximize one-to-one matches inside tolerance before minimizing the distance.
    a = abs(y[:,None]-comp[None,:])
    i,j = linear_sum_assignment(a + 1000*(a>tol))
    return int((a[i,j]<=tol).sum())

def logrank(t, group):
    U=V=0.
    for x in np.unique(t):
        keep=t>=x
        event=t==x
        n, m, e, d = keep.sum(), (keep&group).sum(), event.sum(), (event&group).sum()
        U += d-e*m/n
        if n>1:
            V += e*(n-e)*m*(n-m)/(n*n*(n-1))
    chi=U*U/V
    return {'chi2':ROUND(chi),'p':float(stats.chi2.sf(chi,1))}

def fig_and_table(c):
    rows=pdf_rows(c/'tp2021-publisher-s1.pdf')
    # Independent publisher and NLM binary PDFs, equal extracted aggregates & ordering.
    assert rows==pdf_rows(c/'tp2021-s1.pdf')
    xo=etree.parse(str(c/'8039786.xml'))
    table=next(x for x in xo.xpath('//table-wrap') if x.findtext('label')=='Table 1')
    table_rows=[' '.join(''.join(x.itertext()).split()) for x in table.xpath('.//tr')]
    assert any('Alive' in x and '74' in x for x in table_rows),table_rows
    assert any('Dead' in x and '50' in x for x in table_rows),table_rows
    dead=np.sort([z[3] for z in rows if z[2]=='Dead'])
    alive=np.sort([z[3] for z in rows if z[2]=='Alive'])
    efs=np.sort([z[1] for z in rows if z[2]=='Dead'])
    assert (len(dead),len(alive))==(50,74)
    with fitz.open(c/'13289429.pdf') as d:
        assert any(i[0]==203 for i in d[13].get_images())
        with Image.open(io.BytesIO(d.extract_image(203)['image'])) as im:
            rgb=np.asarray(im.convert('RGB'))
    assert rgb.shape==(2406,2008,3)
    tick_rows=[]
    for rough in [2025,1994,1963,1932,1901,1870,1838]:
        win=rgb[rough-5:rough+6,1461:1466].mean(axis=(1,2))
        candidates=np.where(win<165)[0]+rough-5
        assert len(candidates)
        tick_rows.append(int(round(float(np.mean(candidates)))))
    scale, intc=np.polyfit(tick_rows,np.arange(1,8),1)
    calc=[]
    for a,b in THRESHOLDS:
        pts=dots(rgb,a,b)
        anti=dots(rgb,a,b,blue=True)
        assert len(pts)==50 and len(anti)==0
        pts=pts[np.argsort(pts[:,1])]
        y=scale*pts[:,0]+intc
        e=np.sort(y)-dead/365.
        calc.append({'threshold_R_min_exclusive':a,'threshold_red_difference_min_exclusive':b,'red_n':len(pts),
                     'blue_n':len(anti),'os_death_match_max_abs_years':ROUND(abs(e).max()),
                     'os_death_match_mae_years':ROUND(abs(e).mean()),
                     'max_one_to_one_matches_within_point03_years':{'death_os':count_close(y,dead/365.),
                                                                   'death_efs':count_close(y,efs/365.),
                                                                   'alive_os':count_close(y,alive/365.)}})
    pts=dots(rgb,90,65); pts=pts[np.argsort(pts[:,1])]
    assert np.min(np.diff(pts[:,1]))>1
    y=scale*pts[:,0]+intc
    days=np.empty(50,dtype=int)
    days[np.argsort(y)]=dead
    rank=np.arange(len(days))
    # Cutoff in the risk-rank plot between ranks 16 and 17, as in Fig 5D risk table.
    group=rank>=16
    print_auc=[.651,.842,.976]
    print_ci=[[.567,.734],[.782,.902],[.958,.995]]
    with tarfile.open(c/'timeROC_0.4.tar.gz') as f:
        def r_src(n):
            return f.extractfile('timeROC/R/'+n+'.R').read().decode()
        assert 'seAUCstar<-sd(hatIFstar)/sqrt(n)' in r_src('compute_iid_ss_competing_risks_2')
        assert 'qnorm(1-(1-level)/2)' in r_src('confint_ipcwROC')
    auc={}
    normal95=stats.norm.ppf(.975)
    for i,h in enumerate([365,730,1095]):
        cases=rank[days<=h]; controls=rank[days>h]
        order_pair=(cases[:,None]>controls[None,:])
        score=order_pair.mean()
        # With no censored cases and no ties at the cutoff, the censoring
        # influence terms vanish. For a case/control the remaining iid term
        # is its pairwise placement rate minus AUC, divided by its group share.
        n=len(rank)
        iid=np.r_[(order_pair.mean(axis=1)-score)/(len(cases)/n),
                  (order_pair.mean(axis=0)-score)/(len(controls)/n)]
        se=iid.std(ddof=1)/np.sqrt(n)
        one_se=[score-se,score+se]
        ci95=[score-normal95*se,score+normal95*se]
        assert [round(z,3) for z in one_se]==print_ci[i]
        assert round(score,3)==print_auc[i]
        acase=rank[y<=i+1]; acontrol=rank[y>i+1]
        raw_auc=(acase[:,None]>acontrol[None,:]).mean()
        assert abs(raw_auc-score)<1e-12
        auc[str(i+1)]={'days':h,'early_deaths':len(cases),'later_deaths':len(controls),
                       'ordered_pairs':int(len(cases)*len(controls)),
                       'concordant_pairs':int((cases[:,None]>controls[None,:]).sum()),
                       'recalculated_auc':ROUND(score),'Fig5E_auc':print_auc[i],'Fig5E_printed_95CI':print_ci[i],
                       'timeROC_0_4_uncensored_iid_SE':ROUND(se),
                       'auc_plus_minus_one_SE':[ROUND(z) for z in one_se],
                       'timeROC_0_4_pointwise_95CI_normal_unclipped':[ROUND(z) for z in ci95],
                       'min_round_trip_day_separation_from_boundary':int(abs(days-h).min())}
    qs=lambda a:[int(a.min()),float(np.median(a)),int(a.max())]
    return {'Table_S1_total':len(rows),'pdf_rows_same_publisher_and_NLM':True,
            'vital_status_counts':dict(Counter(z[2] for z in rows)),
            'death_os_min_median_max_days':qs(dead),'alive_os_min_median_max_days':qs(alive),
            'death_os_min_median_max_365_day_years':[round(z/365,2) for z in qs(dead)],
            'clinical_days_present_counts':{'death_os':int((dead>0).sum()),'alive_os':int((alive>0).sum())},
            'Fig5F_points':{'pdf_page_1_based':14,'image_xref':203,'RGB_width_height':[2008,2406],
                            'points_xyxy_half_open':[X0,Y0,X1,Y1],'legend_xyxy_in_global_crop':[X0+450,Y0,X1,Y0+55],
                            'tick_y_px':tick_rows,'y_years_slope':ROUND(scale),'y_years_intercept':ROUND(intc),
                            'threshold_controls':calc,
                            'sorted_plot_vs_sorted_source_death_time_r':ROUND(np.corrcoef(np.sort(y),dead)[0,1])},
            'Fig5E_ROC_point_estimates':auc,
            'Fig5D_low_high_n':[int((~group).sum()),int(group.sum())],
            'Fig5D_rebuilt_logrank':logrank(days,group),
            'Fig5D_survivors_at_completed_years_low_high':[
                [int(((days>365*i)&~group).sum()),int(((days>365*i)&group).sum())] for i in range(1,6)
            ]}

def t(x):
    return ' '.join(''.join(x.itertext()).split())

def article(c):
    x=etree.parse(str(c/'13289429.xml'))
    sec=lambda name: [t(p) for p in x.xpath('//*[title=$n]/p',n=name)]
    meth=' '.join(sec('Data acquisition'))
    method_check=' '.join(sec('Prognostic model construction and validation'))
    da=' '.join(sec('Data availability'))
    assert all(a in meth for a in ('Three paired tumor','before chemotherapy','GSE197047','124 primary tumor','six solid tissue normal controls','Survival information was available for 50'))
    assert all(a in method_check for a in ('surv_cutpoint','five-fold','all experienced events','0.49','7.16','1.55'))
    links=[el.get('{http://www.w3.org/1999/xlink}href') for el in x.xpath('//*[title="Data availability"]//ext-link')]
    assert re.findall(r'\bGSE\d+\b', da)==['GSE197047'] and 'TARGET-WT' in da
    return {'primary_wt':124,'non_tumor_solid_controls':6,'wt_in_OS_fig':50,'local_scRNA_tissue_pairs':3,
            'scRNA_summarized_cells':46301,'data_availability_accessions':['GSE197047','TARGET-WT'],
            'data_availability_link_targets':links}

def geo(c):
    series=(c/'GSE197047-series.txt').read_text()
    gsm=(c/'GSE197047-quick.txt').read_text()
    source=Counter(re.findall(r'^!Sample_source_name_ch1 = (.*)$',gsm,re.M))
    strategy=Counter(re.findall(r'^!Sample_library_strategy = (.*)$',gsm,re.M))
    n=len(re.findall(r'^\^SAMPLE = ',gsm,re.M))
    assert source=={'wilms tumor tissue':8,'nontumoral renal tissue':8}
    assert strategy=={'RNA-Seq':16} and n==16 and 'we used 8 paired WT samples' in series
    with gzip.open(c/'GSE197047-expression.txt.gz','rt') as f:
        header=f.readline().rstrip('\r\n').split('\t')
        cols=Counter(len(row.rstrip('\r\n').split('\t')) for row in f if row.strip())
        m=re.compile(r'^(WT_[1-8][NT])_(FPKM|count)$')
    h=[m.fullmatch(z) for z in header[4:]]
    assert header[:4]==['gene_id','gene_name','description','locus'] and set(cols)=={36}
    assert len(h)==32 and all(h)
    ms=Counter(v[2] for v in h)
    unique=Counter(v[1][-1] for v in {m.fullmatch(z)[1]:m.fullmatch(z) for z in header[4:]}.values())
    assert ms=={'count':16,'FPKM':16} and unique=={'T':8,'N':8}
    up=etree.parse(str(c/'9510599.xml'))
    id=up.xpath('//article-meta/article-id[@pub-id-type="doi"]/text()')[0]
    assert id=='10.3389/fimmu.2022.920666' and any('GSE197047' in t(p) for p in up.xpath('//p'))
    return {'GEO_record_count':n,'source_name_counts':dict(source),'library_strategy_counts':dict(strategy),
            'expression_matrix_value_column_count':sum(ms.values()),
            'expression_matrix_value_columns_by_measure':dict(ms),
            'expression_matrix_unique_bulk_sample_count':sum(unique.values()),
            'expression_matrix_records':sum(cols.values()),'original_source_doi':id}

def historical(c):
    xml=etree.parse(str(c/'pubmed-historical.xml'))
    abs_map={}
    for a in xml.xpath('//PubmedArticle'):
        d=a.findtext('./MedlineCitation/PMID')
        abs_map[d]=' '.join(t(p) for p in a.xpath('./MedlineCitation/Article/Abstract/AbstractText'))
    old=abs_map['27806786']; new=abs_map['33657693']
    assert all(x in old for x in ('300','32','81.2','71.7','5 year')),old
    assert all(x in new for x in ('254','7','88.9','80.0','81.2','71.7','3 year')),new
    by={}
    for s,n0,n1,e0,e1 in [('FH',300,254,81.2,88.9),('UFH',32,7,71.7,80.)]:
        by[s]={'WT2009_n':n0,'WT2015_n':n1,'WT2009_5year_EFS_pct':e0,'WT2015_3year_EFS_pct':e1,
               'displayed_different_time_difference_pp':round(e1-e0,1),
               'identifiable_same_3year_difference_percentage_point_bounds':[round(e1-100,1),round(e1-e0,1)]}
    return {'WT2009_total':332,'WT2015_total':261,'by_histology':by,
            'UFH_proportion_pct':[ROUND(100*32/332),ROUND(100*7/261)]}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=HERE/'_cache')
    p.add_argument('--out',type=Path,default=HERE/'results.json')
    p.add_argument('--offline',action='store_true')
    p.add_argument('--record-manifest',action='store_true')
    a=p.parse_args()
    a.cache.mkdir(parents=True,exist_ok=True)
    def ensure(k):
        fp=a.cache/k
        u,l=SOURCES[k]
        if not fp.exists():
            if a.offline: raise FileNotFoundError(fp)
            with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0','Accept-Encoding':'identity'}),timeout=45) as hi:
                b=hi.read()
            fp.write_bytes(b)
        h=fp.read_bytes()
        return k,{'url':u,'locator':l,'sha256':hashlib.sha256(h).hexdigest(),'bytes':len(h)}
    with ThreadPoolExecutor(8) as pool: manifest=dict(pool.map(ensure,SOURCES))
    path=HERE/'sources.json'
    if a.record_manifest:
        path.write_text(json.dumps(manifest,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
    else:
        for k,out in json.loads(path.read_text()).items():
            if manifest[k]['sha256']!=out['sha256']: raise ValueError(f'Public source changed: {k}')
    res={'prognostic_denominator':fig_and_table(a.cache),'article_number_assertions':article(a.cache),
         'bulk_GEO_lineage':geo(a.cache),'national_historical_EFS':historical(a.cache)}
    a.out.write_text(json.dumps(res,ensure_ascii=False,sort_keys=True,indent=2)+'\n')

if __name__=='__main__': main()
