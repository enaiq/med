#!/usr/bin/env python3
"""Round 58. Read original public artifacts and emit aggregate findings only."""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import gzip
from hashlib import sha256
import itertools
import json
import math
from pathlib import Path
import re
import subprocess
import tarfile
import urllib.request
from zipfile import ZipFile
from PIL import Image

OA = 'https://pmc-oa-opendata.s3.amazonaws.com/'
MATRIX_IDS = (10320, 31403, 14767, 2712, 11151, 53224)
MATRIX_URL = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{bucket}nnn/GSE{n}/matrix/GSE{n}_series_matrix.txt.gz'
RAW_URL = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{bucket}nnn/GSE{n}/suppl/GSE{n}_RAW.tar'
GDC_QUERY = {
    'op': 'and',
    'content': [{'op': 'in', 'content': {'field': k, 'value': [v]}} for k,v in
                [('cases.project.project_id','TARGET-WT'), ('analysis.workflow_type','STAR - Counts')]],
}
from urllib.parse import urlencode
GDC_URL = 'https://api.gdc.cancer.gov/files?' + urlencode({
    'size':999,'fields':'file_id,file_name,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type',
    'filters':json.dumps(GDC_QUERY,separators=(',',':')),
})
INPUTS = {
    **{f'GSE{n}.matrix.gz': MATRIX_URL.format(n=n,bucket=str(n)[:-3]) for n in MATRIX_IDS},
    'GPL96.annot.gz':'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz',
    'GPL570.annot.gz':'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz',
    'cupro-Fig10.jpg':OA+'PMC11536559.1/12911_2024_2716_Fig10_HTML.jpg',
    '12911_2024_2716_MOESM3_ESM.zip':OA+'PMC11536559.1/12911_2024_2716_MOESM3_ESM.zip',
    'geometry-code.zip':OA+'PMC6076422.1/mmc4.zip',
    'domestic2.pdf':'https://www.j-smu.com/CN/article/downloadArticleFile.do?attachType=PDF&id=19090',
    'sichuan-article.html':'https://journal.scu.edu.cn/info/1104/7214.htm',
    'gdc-open-wt-rna.json': GDC_URL,
    'gdc-version.json':'https://api.gdc.cancer.gov/status',
}
RAW = {f'GSE{n}.raw.tar': RAW_URL.format(n=n,bucket=str(n)[:-3]) for n in (10320,31403)}
SELECT = ('PMCH', 'CCR5', 'CCR7', 'RGS1', 'KNG1')

def sha(path):
    with path.open('rb') as f:
        return sha256_file(f)

def sha256_file(f):
    digest=sha256()
    for b in iter(lambda:f.read(1024*1024), b''):
        digest.update(b)
    return digest.hexdigest()

def fetch(path, url):
    req = urllib.request.Request(url, headers={'User-Agent':'Mozilla/5.0 (Public research verification)'})
    with urllib.request.urlopen(req, timeout=150) as response, path.with_suffix(path.suffix+'.partial').open('wb') as target:
        for b in iter(lambda:response.read(1024*1024),b''):
            target.write(b)
    path.with_suffix(path.suffix+'.partial').replace(path)

def mat(path, wanted=()):
    d=defaultdict(list); e={}
    with gzip.open(path,'rt',encoding='utf-8-sig') as f:
        reader=csv.reader(f,delimiter='\t')
        for row in reader:
            if not row: continue
            k,*v=row
            if k.startswith('!Sample_') or k.startswith('!Series_platform_id'):
                d[k].append(v)
            if k.startswith('!series_matrix_table_begin'):
                break
        if wanted:
            hdr=next(reader)
            assert hdr[0]=='ID_REF' and hdr[1:]==d['!Sample_geo_accession'][0]
            for row in reader:
                if row and row[0] in wanted:
                    assert len(row)==len(hdr)
                    e[row[0]]=[float(x) for x in row[1:]]
    return d,e

def keys(d):
    idx={}
    for i,t in enumerate(d['!Sample_title'][0]):
        p=re.search(r'WT\d{2}-\d{3}',t)
        if p: idx[p.group(0)]=i
    assert len(idx)==len(d['!Sample_title'][0])
    return idx

def annot(p,symbols):
    out=defaultdict(list)
    with gzip.open(p,'rt',encoding='utf-8-sig',errors='replace') as f:
        reader=csv.reader(f,delimiter='\t')
        for row in reader:
            if row and row[0]=='ID':
                gid=row.index('Gene symbol');break
        for row in reader:
            if len(row)>gid and row[gid] in symbols:
                out[row[gid]].append(row[0])
    assert all(out[x] for x in symbols)
    return dict(out)

def summarize_auc(scores,y):
    a=[x for x,k in zip(scores,y) if k]; b=[x for x,k in zip(scores,y) if not k]
    u2=sum(2 if x>z else 1 if x==z else 0 for x in a for z in b)
    return {'auc':float(Fraction(u2,2*len(a)*len(b))),'false_label':len(b),'true_label':len(a),
            'two_times_mann_whitney_u':u2,
            'difference_of_means':math.fsum(a)/len(a)-math.fsum(b)/len(b)}

def average_columns(rows):
    return [math.fsum(x)/len(x) for x in zip(*rows)]

def track_bioinfo(cache):
    anno=annot(cache/'GPL570.annot.gz',SELECT)
    keep=set(itertools.chain.from_iterable(anno.values()))
    a,ax=mat(cache/'GSE11151.matrix.gz',keep); b,bx=mat(cache/'GSE53224.matrix.gz',keep)
    assert a['!Series_platform_id']==b['!Series_platform_id']
    assert len(a['!Sample_title'][0])==67 and len(b['!Sample_title'][0])==53
    title=a['!Sample_title'][0]
    pos=[i for i,s in enumerate(title) if s.lower().startswith("wilms' tumor;")]
    norm=[i for i,s in enumerate(a['!Sample_characteristics_ch1'][0]) if s=='normal kidney']
    adult=[i for i in norm if title[i].lower().startswith('adult')]
    types=Counter(title[i].split(';')[0] for i in norm)
    assert all(x=='Wilms tumor tissue' for x in b['!Sample_source_name_ch1'][0])
    assert (len(pos),len(norm),len(adult))==(4,5,3)
    result={}
    combined_labels=[True]*53+[False]*5
    def exact_p(scores,y):
        observed=abs(summarize_auc(scores,y)['auc']-.5)
        n=sum(y)
        flags=set(range(len(y)))
        vals=[abs(summarize_auc(scores,[i in subset for i in flags])['auc']-.5)
              for subset in map(set,itertools.combinations(range(len(y)),n))]
        return sum(x>=observed-1e-12 for x in vals)/len(vals)
    for k in SELECT:
        ps=[p for p in anno[k] if p in ax and p in bx]
        assert ps
        sa=average_columns([[math.log2(max(x,1e-3)) for x in ax[p]] for p in ps])
        sb=average_columns([[math.log2(max(x,1e-3)) for x in bx[p]] for p in ps])
        s_within=[sa[i] for i in pos+norm]; y_within=[True]*4+[False]*5
        s_adult=[sa[i] for i in pos+adult]; y_adult=[True]*4+[False]*3
        result[k]={'probes_used':ps,'cross_accession':summarize_auc(sb+[sa[i] for i in norm],combined_labels),
                   'same_series_all':summarize_auc(s_within,y_within),
                   'same_series_all_exact_permutation_p':exact_p(s_within,y_within),
                   'same_series_adult_controls':summarize_auc(s_adult,y_adult)}
    return {'GSE11151_WT':len(pos),'GSE11151_normal_types':dict(types),'GSE53224_WT':len(b['!Sample_title'][0]),
            'AUC_using_source_only_for_stated_53vs5':1.0,
            'minimum_number_of_53_WT_from_GSE53224_given_original_source_labels':53-len(pos),
            'source_only_AUC_bounds_for_any_53_WT_and_5_normals_from_these_archives':[(53-len(pos)/2)/53,1.0],'fixed_higher_expression_sensitivity':result}

def nested_design(cache):
    ano=annot(cache/'GPL96.annot.gz',('TGFA',))['TGFA']
    a,ae=mat(cache/'GSE10320.matrix.gz',ano); b,be=mat(cache/'GSE31403.matrix.gz',ano)
    assert len(a['!Sample_title'][0])==144 and len(b['!Sample_title'][0])==224
    c,_=mat(cache/'GSE14767.matrix.gz')
    ia=keys(a);ib=keys(b);ic=keys(c)
    la=[x=='Relapse' for x in a['!Sample_characteristics_ch1'][0]]
    lb=[x=='relapse: Yes' for x in b['!Sample_characteristics_ch1'][2]]
    assert sum(la)==53 and sum(lb)==61
    keys_ab=ia.keys()&ib.keys()
    gg=a['!Sample_geo_accession'][0]; hg=b['!Sample_geo_accession'][0]
    same_gsm=set(gg)&set(hg)
    shared=Counter(f'10320_{"relapse" if la[ia[k]] else "no"}__31403_{"relapse" if lb[ib[k]] else "no"}' for k in keys_ab)
    ab_exclusions=[(a,ae,la,ia,ib),(b,be,lb,ib,ia)]
    out_gene={}
    for tbl,e,labels,index,other in ab_exclusions:
        n=len(labels)
        arm='GSE10320' if n==144 else 'GSE31403'
        subsets={'all':list(range(n)),
                 'shared_registry_keys':[i for k,i in index.items() if k in other],
                 'exclude_all_shared_registry_keys':[i for k,i in index.items() if k not in other]}
        out_gene[arm]={k:{p:summarize_auc([v[i] for i in ix],[labels[i] for i in ix]) for p,v in e.items()}
                       for k,ix in subsets.items()}
    with ZipFile(cache/'geometry-code.zip') as z:
        crumb=next(n for n in z.namelist() if n.endswith('.csv'))
        prior={r['GSM']:r for r in csv.DictReader(z.read(crumb).decode('cp1252',errors='replace').splitlines())}
    prior_counts=Counter((x['GSE'], x['Duplicate2']) for x in prior.values())
    prior_pair=Counter(prior[gg[ia[k]]]['Duplicate2']+'__'+prior[hg[ib[k]]]['Duplicate2'] for k in keys_ab)
    result={'GSE10320_rows':len(gg),'GSE31403_rows':len(hg),'GSE14767_rows':len(ic),
            'duplicate_series_GSMs':len(same_gsm),'joint_GEO_title_keys':len(keys_ab),
            'distinct_title_keys_in_two_accessions':len(ia.keys()|ib.keys()),
            'same_keys_GSE14767_GSE31403':len(ic.keys()&ib.keys()),
            'same_keys_GSE14767_GSE10320':len(ic.keys()&ia.keys()),
            'relapse_label_joint_counts':dict(shared),
            'among_shared_GSE31403_stages':dict(Counter(b['!Sample_characteristics_ch1'][0][ib[k]] for k in keys_ab)),
            'geometry_2018_prior_archive_flags':{'_'.join(k):v for k,v in prior_counts.items()},
            'geometry_2018_flags_for_the_matching_keys':dict(prior_pair),
            'reported_gene_positive_direction_single_probe_sensitivity':out_gene}
    return result, {101:(gg,ia,la),314:(hg,ib,lb)}

def target_wt(cache):
    fs=json.loads((cache/'gdc-open-wt-rna.json').read_text())['data']; assert fs['pagination']['pages']==1
    dedup=defaultdict(set)
    for h in fs['hits']:
        for c in h['cases']:
            for s in c['samples']:
                dedup[s['sample_type']].add((c['submitter_id'],s['submitter_id']))
    p={k:{'source_specimens':len(v),'source_cases':len({a for a,b in v})} for k,v in dedup.items()}
    v=json.loads((cache/'gdc-version.json').read_text())
    by_person=defaultdict(set)
    for typ,vv in dedup.items():
        for person,_ in vv:by_person[person].add(typ)
    collapsed=Counter('|'.join(sorted(q)) for q in by_person.values())
    return {'GDC_release':v.get('data_release'),'source_file_count':len(fs['hits']),'types':p,
            'distinct_specimens':len(set().union(*dedup.values())),'distinct_cases':len(by_person),
            'case_level_specimen_type_combinations':dict(collapsed)}

def cupro(cache):
    with ZipFile(cache/'12911_2024_2716_MOESM3_ESM.zip') as z:
        def read(s):
            n=next(n for n in z.namelist() if n.endswith('/'+s))
            f=z.read(n)
            return f.decode('ascii'),sha256(f).hexdigest()
        main,mh=read('20.model.txt'); external,eh=read('22.testROC.txt')
    assert re.search(r'mod_svm\s*=\s*train\(Type\s*~\s*\., data = train, method = "svmRadial"',main)
    assert re.search(r'inputFile\s*=\s*"test.normalize.txt"',external)
    gene=re.search(r'geneFile\s*=\s*"([^"]+)"',external).group(1)
    default=re.search(r'geneFile=="'+re.escape(gene)+r'"\)\{\s*model=train\(Type\s*~\s*\., data = train, method = "(.*?)"',external).group(1)
    assert 'train<-data[inTrain,]' in external and 'test<-data[-inTrain,]' in external
    assert re.search(r'pred1=predict\(model, newdata=test, type="prob"\)',external)
    ratio=float(re.search(r'createDataPartition\(y=data\$Type, p=(\d\.\d)',external).group(1));assert ratio==.7
    npos=124-math.ceil(ratio*124)
    nneg=51-math.ceil(ratio*51)
    im=Image.open(cache/'cupro-Fig10.jpg').convert('RGB')
    assert im.size==(798,695)
    horizontals=[]
    for y in (566,527,513,498,483,478,473):
        scan=[x for x in range(608,793) if (p:=im.getpixel((x,y)))[0]-max(p[1:])>50]
        runs=([v for _,v in g] for _,g in itertools.groupby(enumerate(scan),lambda a:a[1]-a[0]))
        best=max(runs,key=len)
        assert len(best)>=12
        x1=round((best[0]-609)*nneg/181)
        x2=round((best[-1]-609)*nneg/181)
        y2=round((649.5-y)*npos/181.5)
        horizontals.append([x1,x2,y2])
    assert horizontals[0][0]==0 and horizontals[-1][1]==nneg
    assert all(a[1]==b[0] and a[2]<b[2] for a,b in itertools.pairwise(horizontals))
    u=sum((b-a)*c for a,b,c in horizontals)
    rounded=round(u/(npos*nneg),3);assert rounded==.847
    gt_normal=45; nt_normal=6
    series_baseline={ 'full_175':(gt_normal+0.5*nt_normal)/(gt_normal+nt_normal),
       'conditional_on_15_negatives_min_max':[(nneg-.5*nt_normal)/nneg,1.0]}
    return {'figure_10d_axis_origin_and_end':[[609,649.5],[790,468]],'figure_10d_horizontal_CountCoordinates':horizontals,
            'published_points':{'AUC':.847,'bootstrapped_interval':[.732,.942]},
            'from_trace':{'held_out_n':[npos,nneg],'held_out_samples_total':npos+nneg,
                          'MannWhitney_U':u,'AUC':u/(npos*nneg)},
            'from_external_label_stratification':{'fit_n':[124-npos,51-nneg],'test_n':[npos,nneg],'train_fraction':ratio},
            'author_companion_zip':{'20.model.txt_sha256':mh,'22.testROC.txt_sha256':eh,
                                    'default_feature_file':gene,'default_fit_algorithm':default,
                                    'fits_train_from_external_matrix':True,'predicts_test_from_same_external_matrix':True},
            'source_only_conditional_baseline':series_baseline}

def clinical_print(cache):
    path=cache/'domestic2.pdf'
    base=subprocess.check_output(['pdftotext','-layout',str(path),'-']).decode()
    assert 'HR=1.814' in base and ('P=0.002' in base or 'P=0.002' in base.replace(' ',''))
    assert '68' in base and 'LASSO' in base
    # Figure lettering and values were transcribed from the original p.735 raster.
    fig={'n_high':68,'n_low':68,'hr':1.767,'95ci':[1.207,2.585],'logrank_p':.00338}
    s=(math.log(fig['95ci'][1])-math.log(fig['95ci'][0]))/(2*1.95996398454)
    return {'abstract_HR_and_logrank_p':[1.814,.002], 'p735_figure_5D_OS':fig,
            'p735_figure_5E_AUC_CI_3_5_7_years':
                [[.718,.628,.808],[.804,.712,.896],[.817,.708,.925]],
            'approx_wald_p_using_figure_HR_and_CI':math.erfc(abs(math.log(fig['hr'])/s)/math.sqrt(2)),
            'figure_3D_to_G_n':[136,127,127,136],
            'p735_figure_5_print_panel_actual':['A_LASSO_path','B_cross_validation','C_risk_score','D_KM_OS','E_time_ROC']}

def tumor_controls(cache):
    d,_=mat(cache/'GSE2712.matrix.gz')
    t=d['!Sample_title'][0]
    p=[x for x in t if x.startswith('WT')]
    assert len(p)==18
    g=Counter(re.sub(r'R\d+$','',x) for x in p)
    return {'WT_measurements':len(p),'WT_distinct_source_prefixes':len(g),'repeated_WT_prefixes':sum(v>1 for v in g.values()),
            'WT_prefix_multiplicity':dict(Counter(g.values())),'CCSK_measurements':sum(x.startswith('CCSK') for x in t),
            'fetal_kidney_measurements':sum(x.startswith('FK') for x in t)}

def cel(cache, match):
    def by_gsm(name):
        agg={}
        with tarfile.open(cache/name,'r') as t:
            for m in t.getmembers():
                if not m.isfile() or not (g:=re.search(r'GSM\d+',m.name)): continue
                with gzip.GzipFile(fileobj=t.extractfile(m)) as file:
                    agg[g[0]]=sha256_file(file)
        return agg
    a=by_gsm('GSE10320.raw.tar'); b=by_gsm('GSE31403.raw.tar')
    ga,ka,ya=match[101];gb,kb,yb=match[314]
    shared=ka.keys()&kb.keys()
    counts=Counter()
    for k in shared:
        if ga[ka[k]] in a and gb[kb[k]] in b:
            equal=(a[ga[ka[k]]]==b[gb[kb[k]]])
            counts['checked']+=1
            counts['byte_identical']+=equal
            counts['discordant_relapse_and_byte_identical']+=equal and ya[ka[k]]!=yb[kb[k]]
    return {'decoded_CEL_files_by_series':[len(a),len(b)],'unrestricted_unique_cross_archive_CEL_fingerprints':len(set(a.values())&set(b.values())),
            'registry_title_linked':len(shared),'aggregate_CEL_comparisons':dict(counts)}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--fetch',action='store_true')
    parser.add_argument('--raw-cel',action='store_true',help='include two original CEL tarballs (about 913 MB combined)')
    args=parser.parse_args()
    ik=dict(INPUTS)
    if args.raw_cel: ik.update(RAW)
    if args.fetch:
        args.cache.mkdir(parents=True,exist_ok=True)
        for name,url in ik.items():
            f=args.cache/name
            if not f.exists():fetch(f,url)
    a,link=nested_design(args.cache)
    ans={'source_inputs':{name:{'url':url,**({'sha256':sha(args.cache/name)} if not name.startswith('gdc-') and not name.endswith('.html') else {'hash_status':'live_reference'})} for name,url in ik.items()},
         'figure_5_domestic_Gao':clinical_print(args.cache),
         'Sichuan_2018_source_confounding':track_bioinfo(args.cache),
         'Scissor_cross_archive_title_and_endpoint':a,'Training_GSE2712_measurement_units':tumor_controls(args.cache),
         'CUPRO_external_refit':cupro(args.cache), 'GDC_open_inventory':target_wt(args.cache)}
    if args.raw_cel:ans['decoded_raw_CEL_comparison']=cel(args.cache,link)
    print(json.dumps(ans,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False))

if __name__=='__main__': main()
