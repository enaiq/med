#!/usr/bin/env python3
"""Evidence cross-check of four papers, using articles, public figure facsimiles and aggregate CSV only."""
import argparse
import csv
from fractions import Fraction
from hashlib import sha256
import itertools
import json
import math
from pathlib import Path
import re
import subprocess
import urllib.request
from xml.etree import ElementTree as ET

from PIL import Image
from scipy.stats import t as student


def prepare(cache, offline):
    cache.mkdir(parents=True, exist_ok=True)
    manifest = json.loads(Path(__file__).with_name('source-links.json').read_text(encoding='utf-8'))
    for v in manifest['inputs']:
        path = cache / v['file']
        if not path.exists():
            if offline:
                raise FileNotFoundError(path)
            req = urllib.request.Request(v['url'], headers={'User-Agent':'Mozilla/5.0 (public-document reproducibility audit)'})
            with urllib.request.urlopen(req, timeout=45) as res:
                blob = res.read()
            if sha256(blob).hexdigest() != v['sha256']:
                raise ValueError(f'new source snapshot for {path.name}')
            path.write_bytes(blob)
        if sha256(path.read_bytes()).hexdigest() != v['sha256']:
            raise ValueError(f'expected source digest for {path.name}')


def plain(node):
    return ' '.join(' '.join(node.itertext()).split())


def xml_text(path, xpath):
    return ' '.join(plain(p) for p in ET.parse(path).findall(xpath))


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def benjamini_hochberg(seq):
    result = [None] * len(seq)
    prev = 1.0
    for rank, i in reversed(list(enumerate(sorted(range(len(seq)),key=seq.__getitem__),1))):
        prev = min(prev, len(seq)*seq[i]/rank)
        result[i] = prev
    return result


def pooled_t(means, sds, ns):
    s1,s2=sds
    n1,n2=ns
    m1,m2=means
    df=n1+n2-2
    svar=((n1-1)*s1*s1+(n2-1)*s2*s2)/df
    t=(m2-m1)/math.sqrt(svar*(1/n1+1/n2))
    return t, float(2*student.sf(abs(t),df))


def contrast(means, sds, ns):
    t,p=pooled_t(means,sds,ns)
    closed_bounds=[pooled_t(a[:2],a[2:],ns)[1] for a in itertools.product(*[(i-.005,i+.005) for i in means+sds])]
    return {'input_means_cn_ad':means,'input_sample_sds_cn_ad':sds,'n_cn_ad':ns,'t_ad_minus_cn':t,'p_two_sided':p,
            'p_rounding_range': [min(closed_bounds), max(closed_bounds)]}


def auc_grid(display, pos, neg):
    # Each strict favorable pair adds one, each tied pair adds a half.
    a = Fraction(display)
    den = pos*neg
    n = [Fraction(i,2) for i in range(2*den+1)
         if a-Fraction(1,2000) <= Fraction(i,2*den) < a+Fraction(1,2000)]
    return [float(x) if x.denominator==2 else int(x) for x in n]


def yu(cache):
    src=str(cache/'Yu.pdf')
    page=lambda p: subprocess.check_output(['pdftotext','-f',str(p),'-l',str(p),'-layout',src,'-'],text=True)
    p3,p4,p5=map(page,(3,4,5))
    a=re.sub(r'\s+', '', p3); b=re.sub(r'\s+', '',p4); c=re.sub(r'\s+', '',p5)
    for token in ('GSE5281','87名AD患者和74名健康者','GSE33000'):
        assert token in a,(token,'p162')
    for token in ('GLM模型的曲线下面积最小','0.843','0.832','0.811','0.876','20.97±4.62','23.71±5.38','63.50±9.79','67.13±7.48','2.64±0.52','3.06±0.61','0.112','GSE33000'):
        assert token in b,(token,'p163')
    assert '外部验证分析箱形' in c
    abstract=xml_text(cache/'Liang-abstract.xml','.//AbstractText')
    assert '34 AD-afflicted' in abstract and '14 healthy elderly' in abstract
    counts=[87,74]; upper=[34,14]; assert sum(counts)==161
    a={'RF':.843,'SVM':.832,'XGB':.811,'GLM':.876}
    return {'inferred_source_if_entire_regional_archive_within_published_sampling_frame': {
                'regional_arrays_ad_cn':counts,'published_source_recruitment_ad_cn':upper,'regional_arrays':sum(counts),
                'donor_ceiling':sum(upper),'minimum_arrays_after_each_donor_first':sum(counts)-sum(upper)},
            'model_auc_printed':a,'model_auc_small_to_large':sorted(a,key=a.get),
            'glm_minus_next_highest':round(a['GLM']-a['RF'],3),'model_stage_gse5281':'feature selection and model comparison',
            'separate_gse33000':'external expression contrast for five selected genes, Figure 1',
            'hospital_per_arm':30,
            'hospital_Hcy_published':'<0.01','hospital_Hcy':contrast([20.97,23.71],[4.62,5.38],[30,30]),
            'hospital_MDA_control':contrast([2.64,3.06],[.52,.61],[30,30]),
            'hospital_age_control_printed_p':.112,
            'hospital_age_control':contrast([63.50,67.13],[9.79,7.48],[30,30])}


def cd44(cache, obs):
    wang=ET.parse(cache/'Wang.xml')
    list0={r[1]:r[2] for n in wang.findall('.//table-wrap') if n.findtext('label')=='Table 1'
           for r in ([plain(x) for x in tr.findall('td')] for tr in n.findall('.//tr')) if len(r)>=3}
    # Column alignment is stable in the publisher JATS form.
    assert '219 AD, 70 control' in list0['GSE125583'] and '84 AD, 33 control' in list0['GSE95587']
    for key in ('GSE109887','GSE61196'):
        assert key not in list0
    p=xml_text(cache/'Wang.xml','.//body//p'); assert 'fourteen independent datasets' in p
    assert 'more than half' in p
    t2=next(n for n in wang.findall('.//table-wrap') if n.findtext('label')=='Table 2')
    assert 'half of datasets' in plain(t2) and '\u2265' in plain(t2)
    table2={r[0]:[int(r[-2]),int(r[-1])] for tr in t2.findall('.//tr')
            if len(r:=[plain(x) for x in tr.findall('td')])==6}
    src=ET.parse(cache/'Srinivasan.xml')
    assert 'Of 289 total samples, 89 were from subjects' in xml_text(cache/'Srinivasan.xml','.//p')
    table=next(n for n in src.findall('.//table-wrap') if 'new subjects in this study' in plain(n))
    nrow=next(tr for tr in table.findall('.//tr') if [plain(i) for i in tr.findall('td')][:1]==['N'])
    raw=[int(plain(i)) for i in nrow.findall('td')[1:] if plain(i).isdigit()]
    assert raw==[33,84,42,158],raw
    a=[219,70]; b=[raw[1],raw[0]]; reta=[raw[3],raw[2]]
    dup=[x-y for x,y in zip(a,reta)]
    combined=[x+y for x,y in zip(a,b)]; unique=[x-y for x,y in zip(combined,dup)]
    assert sum(dup)==89 and sum(unique)==317
    # Read dot masks at the selected Figure 2B raster coordinates using the
    # darker nominally filled center, off-axis to remove the vertical strokes.
    im=Image.open(cache/'Wang-gr2.jpg').convert('L')
    assert im.size==(713,981)
    total={k:[0,0] for k in table2}
    dots={}
    for j,case in enumerate(obs['CD44_Figure_2B']):
        hits=[]
        for x,count,mask in zip(case['x_centers'],case['intersection_counts'],case['visual_membership']):
            evidence=[min(im.getpixel((x-3,y)),im.getpixel((x+3,y))) for y in case['y_centers']]
            hit=[v<185 for v in evidence]
            assert hit==[d=='1' for d in mask],(case['direction'],x,evidence,mask)
            hits.append(mask)
            for i,flag in enumerate(hit):
                if flag:
                    total[case['region_order'][i]][j]+=count
        dots[case['direction']]=hits
    assert total==table2,(total,table2)
    return {'paper_independent_bulk_series':14,
            'table1_pair_counts_ad_cn':{'GSE125583':a,'GSE95587':b},
            'duplicate_donors_same_fusiform':{'ad_cn':dup,'combined_draws_ad_cn':combined,'both_full_archives_unique_ad_cn':unique,
                 'combined_draws':sum(combined),'both_full_archives_unique_n':sum(unique)},
            'figure_3E_source_and_printed_p':obs['CD44_Figure_3E'],
            'figure_3_caption_body_swap':{'C':'AD versus disease groups in figure, severity in filed caption',
                                         'E':'severity in figure, AD versus disease groups in filed caption'},
            'figure_2B_region_totals_up_down':total,'figure_2B_verified_masks':dots,
            'region_inclusion_wording':{'methods':'more than half','table2':'at least half','region_archive_counts':[8,8,4,6]}}


def pyro(cache, obs):
    p=re.sub(r' +([,.])', r'\1', xml_text(cache/'Pyro.xml','.//body//p'))
    assert 'GSE5281, for differential expression genes analysis' in p
    assert '10 AD patients and 13 control samples' in p
    assert 'in independent dataset GSE5281' in p
    assert 'integrated dataset from GSE28146, GSE48350, and GSE5281' in p
    assert 'hippocampus tissue data from GSE5281' in p
    panels=obs['Pyro_Figure_8_rocs']
    p5281=panels['B_GSE5281_hippocampus']; independent=panels['F_GSE36980_hippocampus']
    return {'GSE5281_hippocampus_n_ad_cn':[10,13],
            'GSE5281_hippocampus_role':['diagnosis-label differential screen in section 2.3',
                                        'feature-model selection in section 3.3','independent wording for HSP90B1 in section 3.6',
                                        'single-gene ROC on Figure 8B'],
            'transcribed_figure8_auc':panels,
            'figure8B_favorable_pair_equivalent_if_n_is_10x13':{k:auc_grid(v,10,13) for k,v in p5281.items()},
            'figure8B_minus_F_same_tissue_different_archive':{k:float(Fraction(v)-Fraction(independent[k])) for k,v in p5281.items()}}


def gem(cache):
    root=ET.parse(cache/'Zhang.xml')
    method=xml_text(cache/'Zhang.xml','.//body//p')
    s14=root.find('.//supplementary-material[@id="pone.0355062.s014"]')
    assert 'Out-of-fold AUCs for all 72 fixed pipelines' in plain(s14)
    assert 'stratified 10-fold cross-validation using out-of-fold' in method
    assert 'no test-based feature selection' in method
    fit={}
    fields=(
       ('GSE118553','Z-GSE118553_TC_model_performance.csv','Z-12h_GSE118553_models.py','.fit(x,y)','predict_proba(xt)',[45,25]),
       ('GSE36980','Z-external_model_performance.csv','Z-12e_GSE36980_models.py','.fit(X,y)','predict_proba(d[genes].to_numpy())',[10,19]))
    for name,file,script,fit_scope,pred_scope,wants in fields:
        rr=rows(cache/file); cc=(cache/script).read_text(encoding='utf-8')
        assert 'discovery_GSE132903_labelblind_mean_features.csv' in cc
        assert fit_scope in cc and pred_scope in cc and len(rr)==72
        assert all([int(x['n_AD']),int(x['n_CN'])]==wants for x in rr)
        main=next(x for x in rr if (x['model'],x['selector'])==('Logistic_L2','all'))
        fit[name]={'n_ad_cn':wants,'all_gene_L2':{k:float(main[k]) for k in ('auc','ci_low','ci_high')},
                   'all_72_auc_range':[min(float(x['auc']) for x in rr),max(float(x['auc']) for x in rr)],
                   'auc_exact_0_5_count':sum(float(x['auc'])==.5 for x in rr)}
    stats=rows(cache/'Z-SEAAD_GEM_statistics.csv')
    gem={}
    for label in ('dementia_vs_normal','ADNC_High_vs_NotADRef'):
        ss=[x for x in stats if x['comparison']==label]
        calc=benjamini_hochberg([float(x['p_value']) for x in ss])
        assert len(ss)==4 and max(abs(a-float(x['q_BH'])) for a,x in zip(calc,ss))<1e-13
        gem[label]={x['dataset']:{'n_case':int(x['n_case']),'n_control':int(x['n_control']),
                                  'n_total':int(x['n_case'])+int(x['n_control']),
                                  'delta':float(x['delta']),'p':float(x['p_value']),'q':q} for x,q in zip(ss,calc)}
    overlaps=rows(cache/'Z-SEAAD_APOE_donor_overlap.csv')
    assert len(overlaps)==16
    obs={a['subset1']+'|'+a['subset2']:{b:int(a[b]) for b in ('shared_donors','n1','n2')} for a in overlaps}
    ga=xml_text(cache/'Gabitto.xml','.//body//p')
    assert 'Area 9 (A9) in the same 84 donors' in ga
    aw=(cache/'Allen-release.md').read_text()
    assert 'All 84 donors from the previous MTG release' in aw
    bas=rows(cache/'Z-AUC_results.csv')
    fur={x['population']+'|'+x['method']:{k:(int(x[k]) if k.startswith('n_') else float(x[k]))
                    for k in ('n_AD','n_CN','auc','ci_low','ci_high')} for x in bas}
    return {'suppl_figure14_discovery_fit_only_external_scores':fit,
            'suppl_figure13_SEAAD_aggregate_contrasts':gem,'SEAAD_84_core_and_printed_subgroups':{
            'at_least_one_subset_total_above_84':max(x['n_total'] for x in gem['dementia_vs_normal'].values())-84,
            'unadjusted_endpoints_q_below_0_05':{k:sum(x['q']<.05 for x in v.values()) for k,v in gem.items()}},
            'SEAAD_complete_case_overlaps_not_raw_figure_denominator':obs,
            'GSE125583_positive_control_known_deoverlap':fur}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,default=Path('public-inputs'))
    ap.add_argument('--offline',action='store_true')
    arg=ap.parse_args()
    prepare(arg.cache,arg.offline)
    obs=json.loads(Path(__file__).with_name('figure-transcription.json').read_text(encoding='utf-8'))
    d={'Yu_domestic':yu(arg.cache),'Wang_Fudan_CD44':cd44(arg.cache,obs),
       'Wang_North_Sichuan':pyro(arg.cache,obs),'Zhang_SEAAD_GEM':gem(arg.cache)}
    print(json.dumps(d,indent=2,ensure_ascii=False,sort_keys=True,allow_nan=False))

if __name__=='__main__':
    main()
