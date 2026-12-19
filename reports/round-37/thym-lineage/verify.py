#!/usr/bin/env python3
"""Thymoma publication/data provenance; outputs no individual cases or barcodes."""
import argparse, csv, gzip, hashlib, io, json, math, re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen
import fitz
import numpy as np
from lxml import etree, html
from PIL import Image
from scipy.stats import chi2, chi2_contingency, fisher_exact

H=Path(__file__).resolve().parent
B='https://pmc-oa-opendata.s3.amazonaws.com/'
T='https://toil.xenahubs.net/download/'
P='https://pancanatlas.xenahubs.net/download/'
S={}
for n,k,loc in [
    ('13369092','chen.xml','Official publisher sections: 120 tumor / 339 GTEx and 119 for OS, Fig 5 captions'),
    ('13369092','chen.pdf','Official publication pp4 and 8; Fig 5A/B/C embedded raster xref28 2032×622'),
    ('9732137','lai.xml','Network medicine upstream Table 1 THYM group counts'),
    ('11988181','paladin.xml','PALADIN Table 1 THYM group counts and data availability'),
    ('12034663','abca.xml','ABCA1 original Fig 1C caption and GEPIA methods'),
    ('11104441','galnt.pdf','GALNT6 original PDF page 5 Fig 1B annotations'),
    ('9237438','cd247.xml','Hub genes study original Fig 6D caption and expression validation Results'),
]:
    p='PMC'+n+'.1'
    S[k]=(B+p+'/'+p+'.'+k.rsplit('.',1)[1],loc)
S['gtex-v8.txt']=('https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt','GTEx original SampleAttributesDS v8; SMTS and SMTSD')
S['gtex-v10.txt']=('https://storage.googleapis.com/adult-gtex/annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt','GTEx original SampleAttributesDS v10; SMTS and SMTSD')
S['xena-toil-gtex-pheno.gz']=(T+'GTEX_phenotype.gz','UCSC Xena Toil direct GTEx cohort sample taxonomy')
S['xena-toil-project-pheno.gz']=(T+'TcgaTargetGTEX_phenotype.txt.gz','UCSC Xena Toil combined Resource for Cancer Comparisons: study, detailed tissue and sample type')
S['HiSeqV2.gz']=('https://tcga.xenahubs.net/download/TCGA.THYM.sampleMap/HiSeqV2.gz','UCSC TCGA-THYM public gene-expression matrix; YTHDF1 row only, TCGA primary/adjacent header')
S['xena-Survival_SupplementalTable_S1_20171025_xena_sp.txt']=(P+'Survival_SupplementalTable_S1_20171025_xena_sp','TCGA Pan-Cancer Clinical Data Resource: OS event / OS.time, THYM row subset')
S['cmutd-pheno-immutable.txt']=('https://raw.githubusercontent.com/cmutd/TCGA_GTEx/0132fa8b853ac3d9e60bb79b275ec5e938c68545/data/GTEx_pheno.txt','Public auxiliary pipeline cohort labels; not a source of 339 for Chen')
S['PALADIN.rmd']=('https://raw.githubusercontent.com/Alessio-Galimi/PALADIN/0367186b83bc126b0a452bf09e9c80e1dd8ae2ae/PALADIN.rmd','Public code of 2025 article, reads Lai per-disease THYM input artifacts')
S['GSE177522-quick.txt']=('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE177522&targ=gsm&view=quick&form=text','Peer-reviewed MEN1 tumor vs normal study: original per-GSM source_name_ch1')
S['GSE177522-series.txt']=('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE177522&targ=self&view=full&form=text','Original NIH study accession overall design')
S['7011.html']=('https://jtd.amegroups.org/article/view/7011/html','ChART TNM grouped archive source, 2370 and 1198')
S['6962.html']=('https://jtd.amegroups.org/article/view/6962/html','ChART early-stage surgery source, 2104 and 1047')
S['6962-t1.jpg']=('https://cdn.amegroups.cn/journals/pbpc/files/journals/2/articles/6962/public/6962-PB7-4757-R1.jpg','Gu 2016 Table1 print image readouts, rows sex, stage, resection and adjuvant counts')
S['normal-or-case-case.json']=('https://toil.xenahubs.net/data/','Official Xena fetch, tcga_RSEM_gene_tpm ENSG00000149658.17, sample order from HiSeqV2 primary header')
S['normal-or-case-blood.json']=('https://toil.xenahubs.net/data/','Official Xena fetch, gtex_RSEM_gene_tpm ENSG00000149658.17, filtered whole-blood orders from Xena GTEx phenotype')
S['6964.html']=('https://jtd.amegroups.org/article/view/6964/html','ChART postoperative chemotherapy, 2306 and 1700')

def csvrows(c,f,enc='utf-8'):
    s=gzip.open(c/f,'rt',encoding=enc,newline='') if f.endswith('.gz') else (c/f).open(encoding=enc,newline='')
    with s:return list(csv.DictReader(s,delimiter='\t'))
def xml(c,f):
    return etree.parse(str(c/f))
def t(x):
    return ' '.join(''.join(x.itertext()).split())
def one(a,f):
    return next(k for k in a if f(k))
def count_publisher(x):
    w=x.xpath('//table-wrap[label]')[0]
    return [t(z) for z in one(w.xpath('.//tr'),lambda r:'THYM' in t(r)) if getattr(z,'tag',None) in ('td','th')]
def source_audit(c):
    z=xml(c,'chen.xml')
    pw=one(map(t,z.xpath('//body//p')),lambda v:'339 Genotype-Tissue Expression (GTEx) normal thymus samples' in v)
    assert '120 TCGA-THYM tumor samples' in pw and '119 patients with complete overall survival' in pw
    assert 'UCSC Xena TCGA/GTEx RNA-seq compendium' in pw
    s={}
    for label in ('v8','v10'):
        qs=csvrows(c,'gtex-'+label+'.txt')
        det=Counter(r['SMTSD'] for r in qs)
        gross=Counter(r['SMTS'] for r in qs)
        assert len({r['SAMPID'] for r in qs})==len(qs)
        n=lambda d:sum(i for n,i in d.items() if 'thym' in n.lower())
        assert n(gross)==n(det)==0
        s[label]={'official_sample_metadata_n':len(qs),'detailed_tissue_labels':len(det),'broad_tissue_labels':len(gross),
                  'thymus_detailed_and_broad':[n(det),n(gross)],'positive_control_counts':{x:det[x] for x in ['Thyroid','Spleen','Whole Blood']}}
    a=csvrows(c,'xena-toil-gtex-pheno.gz')
    d=Counter(x['body_site_detail (SMTSD)'] for x in a)
    assert not any('thym' in k.lower() for k in d)
    b=csvrows(c,'xena-toil-project-pheno.gz','latin-1')
    comb=Counter(k['_sample_type'] for k in b if k['_study']=='TCGA' and k['primary disease or tissue']=='Thymoma')
    assert comb=={'Primary Tumor':119,'Solid Tissue Normal':2}
    assert not any(any('thym' in str(q.get(col,'')).lower() for col in ('detailed_category','primary disease or tissue','_primary_site')) for q in b if q['_study']=='GTEX')
    u={x['Sample']:x['body_site_detail (SMTSD)'] for x in a}
    alt=csvrows(c,'cmutd-pheno-immutable.txt')
    aa=[r['sample'] for r in alt if r['tissue']=='THYM']
    ac=Counter(u[k] for k in aa)
    assert len(aa)==len(set(aa))==595
    assert ac=={'Whole Blood':456,'Cells - EBV-transformed lymphocytes':139}
    x,y=xml(c,'lai.xml'),xml(c,'paladin.xml')
    assert count_publisher(x)[:3]==['Thymoma (THYM)','119','339']
    assert count_publisher(y)[:3]==['339','119','THYM']
    assert 'lai_csbj_network-medicine-pancancer/code_data/Raw data/TCGA/' in (c/'PALADIN.rmd').read_text()
    ab=xml(c,'abca.xml')
    assert any('THYM (Tumor N = 118; Normal N = 339)' in t(x) for x in ab.xpath('//fig/caption'))
    with fitz.open(c/'galnt.pdf') as gal:
        g=gal[4].get_text()
    assert 'Normal (n=339)' in g or any('339' in x for x in g.splitlines())
    blood_rows=[x['Sample'] for x in a if x['body_site_detail (SMTSD)']=='Whole Blood']
    blood_vals=np.asarray(json.loads((c/'normal-or-case-blood.json').read_text())[0],dtype=float)
    filtered={k for i,k in enumerate(blood_rows) if np.isfinite(blood_vals[i])}
    combo={r['sample'] for r in b if r['_study']=='GTEX' and r['detailed_category']=='Whole Blood'}
    assert len(combo)==337 and combo==filtered
    return {'Toil_actual_whole_blood_identity_verification':{'annotation_site_count':len(blood_rows),
            'finite_YTHDF1_values':len(filtered),'combined_phenotype_whole_blood':len(combo),
            'exact_finite_and_combined_whole_blood_sets_equal':True,
            'combined_GTEx_Whole_Blood_plus_two_TCGA_solid_normals':len(combo)+comb['Solid Tissue Normal']},
            'published_Chen_THYM_tumor_GTex_normal':[120,339],'GTEx_official':s,
            'Xena_Toil_GTEx':{'cohort_records':len(a),'tissue_labels':len(d),'thymus':0,
                             'positive_control_counts':{i:d[i] for i in ('Thyroid','Spleen','Whole Blood')}},
            'Xena_Toil_combined_TCGA_Thymoma':dict(comb),'Xena_Toil_combined_GTEx_thymus':0,
            'auxiliary_unrelated_595_mapping_to_Xena_tissues':dict(ac),
            'older_publication_count_chain_tumor_normal':{
                '10.1016/j.csbj.2022.11.037':[119,339],'10.3390/cancers17071144':[119,339],
                '10.2147/IJGM.S459953':[118,339],'10.3389/fonc.2025.1513992':[118,339]}}

def logrank(ti,v,h):
    U=V=0.
    for x in np.unique(ti[v]):
        at=ti>=x; event=(ti==x)&v
        n=at.sum(); p=(at&h).sum(); d=event.sum(); o=(event&h).sum()
        U+=o-d*p/n
        if n>1:V+=d*(n-d)*p*(n-p)/(n*n*(n-1))
    x=U*U/V
    return float(x),float(chi2.sf(x,1))
def curve(c):
    with gzip.open(c/'HiSeqV2.gz','rt') as s:
        rd=csv.reader(s,delimiter='\t');keys=next(rd)[1:]
        val=one(rd,lambda r:r[0]=='YTHDF1')[1:]
    assert len(keys)==len(val)==122
    ex={k:float(v) for k,v in zip(keys,val) if k.endswith('-01')}
    assert len(ex)==120 and sum(k.endswith('-11') for k in keys)==2
    r=csvrows(c,'xena-Survival_SupplementalTable_S1_20171025_xena_sp.txt')
    r=[a for a in r if a['cancer type abbreviation']=='THYM' and a['sample'].endswith('-01')]
    q={a['sample']:(float(a['OS.time']),int(a['OS'])) for a in r if a['OS.time'] and a['OS'] in ('0','1')}
    zz=[(ex[k],*q[k]) for k in sorted(set(ex)&set(q))]
    x,d,v=np.array(zz).T;v=v.astype(bool)
    assert len(x)==119 and v.sum()==9
    def tab(z):
        return {'high_low_n':[int(z.sum()),int((~z).sum())],
                'high_low_dead':[int((v&z).sum()),int((v&~z).sum())],
                'at_risk_by_1000_days_through_4000':[[int(((d>=k)&z).sum()),int(((d>=k)&~z).sum())] for k in range(0,4001,1000)],
                'logrank_chi2_and_p':logrank(d,v,z)}
    tcga_hi=tab(x>np.median(x));tcga_ge=tab(x>=np.median(x))
    vv=np.asarray(json.loads((c/'normal-or-case-case.json').read_text())[0],float)
    a2=[(j,*q[k]) for k,j in zip(ex,vv) if k in q and np.isfinite(j)]
    assert len(vv)==len(ex)==120 and len(a2)==118
    x,d,v=np.array(a2).T;v=v.astype(bool)
    assert v.sum()==8
    toil=tab(x>np.median(x))
    fig=figure(c)
    return {'published_text_OS_n':119,'published_Fig5B_OS_table_0_days':[60,60],'published_Fig5B_high_low_at_1000_days':[8,23],
            'published_Fig5B_high_low_at_2000_days':[2,2],'published_Fig5B_logrank_p_printed':'<0.0001',
            'independent_Xena_enriched_primary_tumor_n':len(ex),'independent_TCGACDR_primary_tumor_OS_available_n':len(q),
            'actual_expression_survival_joint_n':119,'actual_death_n':9,
            'TCGA_HiSeqV2_median_split_gt_vs_le':tcga_hi,
            'TCGA_HiSeqV2_median_split_ge_vs_lt':tcga_ge,
            'Xena_Toil_RSEM_TPM_primary_joint_118_deaths_8':toil,'Fig5B_and_C_pixels':fig}

def figure(c):
    with fitz.open(c/'chen.pdf') as p:
        assert any(v[0]==28 for v in p[7].get_images())
        a=np.asarray(Image.open(io.BytesIO(p.extract_image(28)['image'])).convert('RGB'),dtype=np.int16)
    assert a.shape==(622,2032,3)
    r,g,b=a.transpose(2,0,1)
    test=[]
    for z in (50,56,64,70):
        red=(r-g>z)&(r-b>z)&(g<177)
        probes=[(757,759,92),(767,769,107),(781,784,140),(790,793,154),(794,796,162),(804,806,192),
                (809,811,206),(815,817,214),(823,825,224),(831,835,242),(843,848,257),(875,878,277),(889,940,308)]
        y=[]
        for x0,x1,p in probes:
            v=np.flatnonzero(red[p-7:p+8,x0:x1].sum(axis=1)>=(x1-x0)//2+1)+p-7
            assert len(v)
            y.append(float(np.median(v)))
        assert min(np.diff(y))>=5
        tx=np.flatnonzero(red[248:266,843:847].sum(axis=1)>=3)+248
        assert len(tx) and max(tx)-min(tx)<10
        s=(373-float(np.median(tx)))/(373-74)
        endpoint=np.argwhere(red[66:81,1988:1998])
        assert len(endpoint)>6
        test.append({'threshold':z,'probe_xy_boxes_x0_x1_ycenter':probes,'red_centerlines_y_pixels':y,
                     'Fig5B_high_survival_fraction_near_1000':s,'Fig5C_red_terminal_pixel_y_range':
                     [int(endpoint[:,0].min()+66),int(endpoint[:,0].max()+66)]})
    return {'pdf_page':8,'xref':28,'dims_px':[2032,622],'high_curve_y0_y1_ticks':[373,74],
            'high_curve_1000d_x_window_half_open':[843,847],'high_survival_conservative_upper':.42,
            'minimum_possible_KM_at_n_risk_8_and_no_more_than_9_deaths':8/17,
            'min_prior_high_group_events_under_S_upper_point42':math.ceil(8*(1/.42-1)),
            'distinct_descents_between_probed_visible_plateaus':12,
            'simple_9_total_relative_to_visible_high_group_declines':[9,12],
            'Fig5C_full_x_rank_100_terminal_ES_near_1':True,'test_rgb_thresholds':test}

def histology(c):
    x=xml(c,'cd247.xml')
    p=one(map(t,x.xpath('//body//p')),lambda w:'GSE177522 also verify' in w)
    assert 'in thymic carcinoma (Figure 6D)' in p
    fig=one(map(t,x.xpath('//fig/caption')),lambda w:'Expression levels of 15 hub genes in GSE177522' in w)
    assert '11 cases of thymic carcinoids' in fig
    s=(c/'GSE177522-quick.txt').read_text()
    source=Counter(re.findall(r'^!Sample_source_name_ch1 = (.+)$',s,re.M))
    assert sum(source.values())==19
    out={k:sum(n for a,n in source.items() if a.lower().startswith(k)) for k in ('thymic carcinoid','thymoma','normal thymus')}
    assert out=={'thymic carcinoid':11,'thymoma':2,'normal thymus':6},source
    chart={}
    for f,name in [('7011','TNM'),('6962','early_surgery'),('6964','postoperative_chemotherapy')]:
        x=html.parse(str(c/(f+'.html')))
        z=' '.join(t(p) for p in x.xpath('//p'))
        expect={'TNM':(2370,1198),'early_surgery':(2104,1047),'postoperative_chemotherapy':(2306,1700)}[name]
        assert all(f'{q:,}' in z for q in expect)
        chart[name]=list(expect)
    def comp(groups):
        return [float(chi2_contingency(groups,correction=False).pvalue),
                float(chi2_contingency(groups,correction=True).pvalue),
                float(fisher_exact(groups).pvalue)]
    chart_t1={k:{'counts':a,'reported_p':p,'Pearson_Yates_Fisher_two_sided_p':comp(a)}
              for k,a,p in [('sex',[[377,419],[127,124]],.371),('stage',[[523,273],[178,73]],.126),
               ('resection_R0_R1',[[786,10],[247,4]],.267),('adjuvant',[[554,217],[154,93]],.007)]}
    assert abs(chart_t1['sex']['Pearson_Yates_Fisher_two_sided_p'][0]-.371)<.001
    assert abs(chart_t1['stage']['Pearson_Yates_Fisher_two_sided_p'][0]-.126)<.001
    chart_t1['adjuvant']['radiochemotherapy_percentage_printed_and_recalculated_in_first_column']=[28.5,100*217/(554+217)]
    mt=[]
    for k in range(1,797-554):
        p1=100*554/(554+k)
        p2=100*k/(554+k)
        if round(p1,1)==71.5 and round(p2,1)==28.5:
            p=comp([[554,k],[154,93]])[0]
            if round(p,3)==.007:mt.append([k,p])
    assert len(mt)==1 and mt[0][0]==221
    chart_t1['adjuvant']['unique_integer_that_matches_printed_percentages_and_pearson_p']=mt[0]
    return {'ChART_Gu_Table1_public_print_calculations':chart_t1,'GSE177522_original_registered_groups':out,'Results_wording':'thymic carcinoma',
            'Fig6D_and_GEO_wording':'thymic carcinoids','ChART_originals_reported_source_population_then_analysis':[chart]}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=H/'_cache');p.add_argument('--out',type=Path,default=H/'results.json')
    p.add_argument('--offline',action='store_true');p.add_argument('--record-manifest',action='store_true')
    a=p.parse_args();a.cache.mkdir(parents=True,exist_ok=True)
    def obtain(k):

        u,l=S[k];f=a.cache/k
        if not f.exists():
            if a.offline:raise FileNotFoundError(f)
            params=None;h={'User-Agent':'Mozilla/5.0','Accept-Encoding':'identity'}
            if k.startswith('normal-or-case'):
                if k.endswith('case.json'):
                    with gzip.open(a.cache/'HiSeqV2.gz','rt') as mat:
                        ids=[r for r in next(csv.reader([next(mat)],delimiter='\t'))[1:] if r.endswith('-01')]
                    ds='tcga_RSEM_gene_tpm'
                else:
                    ids=[r['Sample'] for r in csvrows(a.cache,'xena-toil-gtex-pheno.gz') if r['body_site_detail (SMTSD)']=='Whole Blood']
                    ds='gtex_RSEM_gene_tpm'
                arr=json.dumps(ids,separators=(',',':')).replace(',',' ')
                params=('(fetch [{:table "'+ds+'" :columns ["ENSG00000149658.17"] :samples '+arr+'}])').encode()
                h['Content-Type']='text/plain'
            with urlopen(Request(u,data=params,headers=h),timeout=70) as z:f.write_bytes(z.read())
        b=f.read_bytes()
        v={'url':u,'locator':l,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
        if k.endswith('.html'):
            v['publisher_paragraphs_sha256']=hashlib.sha256(' '.join(t(x) for x in html.fromstring(b).xpath('//p')).encode()).hexdigest()
        return k,v
    for k in ('HiSeqV2.gz','xena-toil-gtex-pheno.gz'):obtain(k)
    with ThreadPoolExecutor(13) as q: s=dict(q.map(obtain,S))
    mp=H/'sources.json'
    if a.record_manifest:mp.write_text(json.dumps(s,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
    else:
        for k,v in json.loads(mp.read_text()).items():
            fp='publisher_paragraphs_sha256' if k.endswith('.html') else 'sha256'
            if v[fp]!=s[k][fp]:raise ValueError(f'Public source changed: {k}')
    out={'normal_thymus_lineage':source_audit(a.cache),'YTHDF1_survival_version':curve(a.cache),'thymic_specimen_histology':histology(a.cache)}
    a.out.write_text(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
