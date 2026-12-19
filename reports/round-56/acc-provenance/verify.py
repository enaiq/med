#!/usr/bin/env python3
"""Reproduce the aggregate source audit, without materializing patient rows."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import struct
from subprocess import check_call, check_output
import tarfile
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent


def arguments():
    p = ArgumentParser(description=__doc__)
    p.add_argument('--cache-dir', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--offline', action='store_true')
    return p.parse_args()


def file_hash(p):
    with p.open('rb') as f:
        return sha256_stream(f)


def sha256_stream(f):
    h = sha256()
    for x in iter(lambda: f.read(1 << 20), b''):
        h.update(x)
    return h.hexdigest()


def stage_inputs(args, entries):
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    def ensure(z):
        f = args.cache_dir / z['file']
        if not f.exists():
            if args.offline:
                raise FileNotFoundError(f)
            tmp = f.with_suffix(f.suffix+'.part')
            check_call(['curl','-fsSL','--retry','2','--max-time','240',z['url'],'-o',str(tmp)])
            if file_hash(tmp) != z['sha256'] or tmp.stat().st_size != z['bytes']:
                raise ValueError('Source snapshot mismatch: '+f.name)
            tmp.replace(f)
        elif file_hash(f) != z['sha256'] or f.stat().st_size != z['bytes']:
            raise ValueError('Source snapshot mismatch: '+f.name)
        return f.name, f
    with ThreadPoolExecutor(max_workers=8) as p:
        return dict(p.map(ensure, entries))


def metadata(path):
    d = defaultdict(list)
    with gzip.open(path,'rt',encoding='utf-8-sig') as f:
        for r in csv.reader(f,delimiter='\t'):
            if not r:
                continue
            if r[0] == '!series_matrix_table_begin':
                break
            if r[0].startswith('!'):
                d[r[0]].append(r[1:])
    q = {k[8:]:v[0] for k,v in d.items() if k.startswith('!Sample_') and len(v)==1}
    q['characteristics'] = d['!Sample_characteristics_ch1']
    n = len(q['geo_accession'])
    assert n == len(set(q['geo_accession'])) == len(q['title']) == len(q['source_name_ch1'])
    return d, q


def label(s):
    s = s.casefold()
    if 'cell line' in s or 'h295r' in s:
        return 'cell_line'
    if 'normal' in s:
        return 'normal_tissue'
    if 'carcinoma' in s:
        return 'acc_tissue'
    if 'adenoma' in s:
        return 'adenoma'
    return 'other'


def target_metadata(files):
    all_meta = {}
    for g in ['GSE90713','GSE143383','GSE12368','GSE10927','GSE33371','GSE75415']:
        series,m = metadata(files[g+'.gz'])
        lab = [label(x if g != 'GSE12368' and g != 'GSE75415' else t) for x,t in zip(m['source_name_ch1'],m['title'])]
        # fix title labels for pediatric GSE75415, explicitly use source characteristic
        if g=='GSE75415':
            typ = next(x for x in m['characteristics'] if x[0].startswith('histologic type:'))
            lab = [label(y) for y in typ]
        part = {}
        if g == 'GSE90713':
            v = next(x for x in m['characteristics'] if x[0].startswith('patient:'))
            part = {x:y.split(': ',1)[-1] for x,y,k in zip(m['geo_accession'],v,lab) if k=='acc_tissue'}
        if g == 'GSE143383':
            part = {x:re.fullmatch(r'ACC-(\d+)T\d*',y).group(1) for x,y,k in zip(m['geo_accession'],m['title'],lab) if k=='acc_tissue'}
        all_meta[g]=(dict(zip(m['geo_accession'],lab)),part,series['!Series_platform_id'][0],m)
    return all_meta


def u32(b, offset):
    return struct.unpack_from('>I',b,offset)[0]


def name_at(b, offset):
    n = u32(b,offset)
    return b[offset+4:offset+4+2*n].decode('utf-16be'),offset+4+2*n


def intensity_and_instrument_id(b):
    assert b[:2]==b';\x01' and u32(b,2)==1
    group=u32(b,6)
    ds=u32(b,group+4)
    start=u32(b,ds)
    stop=u32(b,ds+4)
    name,p=name_at(b,ds+8)
    assert name=='Intensity' and u32(b,p)==0 and u32(b,p+4)==1
    col,p=name_at(b,p+8)
    assert col=='Intensity' and b[p]==6 and u32(b,p+1)==4 and p+9==start
    n=u32(b,p+5)
    assert n==732*732 and stop==start+n*4+1
    gid_at=14+u32(b,10)
    size=u32(b,gid_at)
    instrument_id=b[gid_at+4:gid_at+4+size].decode('ascii')
    return memoryview(b)[start:stop-1],instrument_id


def sample_key(m):
    return re.match(r'(GSM\d+)_',Path(m.name).name).group(1)


def get_cel(t,m):
    return gzip.decompress(t.extractfile(m).read())


def make_cel_index(t, known):
    d={}
    for m in t.getmembers():
        if not m.isfile() or not m.name.upper().endswith('.CEL.GZ'):
            continue
        gsm=sample_key(m)
        assert gsm in known
        b=get_cel(t,m)
        I,gid=intensity_and_instrument_id(b)
        h=sha256(b).hexdigest()
        assert h not in d
        d[h]=(m,gsm,known[gsm],sha256(I).hexdigest(),gid)
    assert set(x[1] for x in d.values())==set(known)
    return d


def pair_tissues(files,d):
    g1,g2='GSE90713','GSE143383'
    m1,p1,_,_=d[g1]
    m2,p2,_,_=d[g2]
    with tarfile.open(files[g1+'.tar']) as a, tarfile.open(files[g2+'.tar']) as b:
        A=make_cel_index(a,m1)
        B=make_cel_index(b,m2)
        both=set(A)&set(B)
        tests=Counter(); labels=Counter(); fwd=defaultdict(set); rev=defaultdict(set)
        for h in sorted(both):
            pa,id1,l1,i1,gid1=A[h]; pb,id2,l2,i2,gid2=B[h]
            tests['decompressed_full_bytes_equal'] += get_cel(a,pa)==get_cel(b,pb)
            tests['intensity_block_hash_equal'] += i1==i2
            tests['instrument_file_id_equal'] += gid1==gid2
            labels[l1+' -> '+l2] += 1
            if l1==l2=='acc_tissue':
                fwd[p1[id1]].add(p2[id2]); rev[p2[id2]].add(p1[id1])
        assert len(both)==len(A)==len(B)==63 and all(v==63 for v in tests.values())
        assert labels=={'acc_tissue -> acc_tissue':57,'normal_tissue -> normal_tissue':5,'cell_line -> cell_line':1}
        intensity={g:len(set(x[3] for x in y.values())) for g,y in [(g1,A),(g2,B)]}
        within_equal={g:(len(y)*(len(y)-1)//2) for g,y in [(g1,A),(g2,B)]}
    return dict(sizes={g1:len(A),g2:len(B)},same_gsm=len(set(m1)&set(m2)),
                shared_full_cel_hash=len(both),pairwise_tests=dict(tests),source_label_pairs=dict(labels),
                distinct_instrument_intensities=intensity,float32_values_each=732*732,
                within_accession_distinct_CEL_pairs=within_equal,
                cross_accession_nonmatching_pairs=len(A)*len(B)-len(both),
                published_group_code_counts={g1:len(fwd),g2:len(rev)},
                within_series_repeated_groups={g1:sum(v>1 for v in Counter(p1.values()).values()),g2:sum(v>1 for v in Counter(p2.values()).values())},
                first_group_maps_to_multiple_second=sum(len(v)>1 for v in fwd.values()),
                second_group_maps_to_multiple_first=sum(len(v)>1 for v in rev.values()),
                material_in_union=dict(Counter(m1.values())),
                combined_public_GEO_2023_deduplicated={'human_ACC_tissue':sum(v=='acc_tissue' for v in m1.values())+sum(v=='acc_tissue' for v in d['GSE12368'][0].values()),
                                                      'normal_tissue':sum(v=='normal_tissue' for v in m1.values())+sum(v=='normal_tissue' for v in d['GSE12368'][0].values()),'cell_line':1})


def fingerprints(path):
    columns=[]; hs=[]; rh=sha256(); n=0; rows=False
    with gzip.open(path,'rt',encoding='utf-8-sig') as f:
        for r in csv.reader(f,delimiter='\t'):
            if not r:
                continue
            if r[0]=='!series_matrix_table_begin':
                rows=True
                continue
            if r[0]=='!series_matrix_table_end':
                break
            if not rows:
                continue
            if r[0]=='ID_REF':
                columns=r[1:];hs=[sha256() for _ in columns];continue
            assert len(r)==len(columns)+1
            rh.update(r[0].encode()+b'\n');n+=1
            for h,v in zip(hs,r[1:]):
                h.update(v.encode()+b'\n')
    return n,rh.hexdigest(),{g:h.hexdigest() for g,h in zip(columns,hs)}


def controls(fs,d):
    res={g:fingerprints(fs[g+'.gz']) for g in ['GSE10927','GSE33371','GSE12368']}
    ctrl={}
    for a,b in [('GSE10927','GSE33371'),('GSE10927','GSE12368')]:
        n,h,x=res[a];m,k,y=res[b]
        assert n==m==54675 and h==k
        ctrl[a+' vs '+b]=dict(probes_in_identical_order=n,full_column_matches=len(set(x.values())&set(y.values())),shared_GSM=len(set(x)&set(y)))
    sm=d['GSE10927'][3]
    how=next(x for x in sm['characteristics'] if x[0].lower().startswith('cinical characteristics:'))
    normal=[v.casefold() for k,v in zip(sm['source_name_ch1'],how) if label(k)=='normal_tissue']
    ctrl['clinical_origins_of_GSE10927_normal_tissues']={
        'renal_cell_carcinoma':sum('renal cell carcinoma' in v for v in normal),
        'metastatic_lung_carcinoma':sum('metastatic lung carcinoma' in v for v in normal),
        'adrenocortical_adenoma':sum('adrenalectomy for aca' in v for v in normal),
        'pheochromocytoma':sum('pheochromocytoma' in v for v in normal),
        'cortical_hyperplasia':sum('hyperplasia' in v for v in normal),
        'total_normal_tissues':len(normal)}
    return ctrl


def xena(fs):
    with gzip.open(fs['xena.gz'],'rt',encoding='latin-1') as f:
        d=list(csv.DictReader(f,delimiter='\t'))
    sets={}
    for study in ('TCGA','GTEX'):
        rr=[x for x in d if x['_study']==study and x['_primary_site'].casefold()=='adrenal gland']
        if study=='TCGA':
            rr=[x for x in rr if x['primary disease or tissue']=='Adrenocortical Cancer']
        else:
            assert {x['primary disease or tissue'] for x in rr}=={'Adrenal Gland'}
        sets[study]={'official_sample_type_count':dict(Counter(x['_sample_type'] for x in rr)),
                     'distinct_study_donor_prefixes':len({ '-'.join(x['sample'].split('-')[:(3 if study=='TCGA' else 2)]) for x in rr}),
                     'metadata_tissue_taxonomy':sorted({x['primary disease or tissue'] for x in rr})}
    return sets


def pages(pdf):
    return [re.sub(r'\s+',' ',v).strip() for v in check_output(['pdftotext','-layout',str(pdf),'-']).decode().split('\f') if v.strip()]


def locate(pp,*substrings):
    q=[x.casefold() for x in substrings]
    ii=[n for n,x in enumerate(pp,1) if all(y in x.casefold() for y in q)]
    assert ii,(q,len(pp))
    return ii


def paper_fig(xml,id_):
    f=ET.parse(xml).find(f".//fig[@id='{id_}']")
    assert f is not None
    return ''.join(f.find('caption').itertext()),f.find('graphic').get('{http://www.w3.org/1999/xlink}href')


def original_text_and_figures(fs):
    yang=pages(fs['Yang.pdf']); zot=pages(fs['Frontiers2023.pdf']); shi=pages(fs['Shi.pdf']); ad=pages(fs['Adreno-A.pdf']); fojo=pages(fs['fojo.pdf']); ctm=pages(fs['PMC11707433.1.pdf'])
    roc=dict(genes=['CDK1','AURKA','CCNB2','BIRC5','CCNB1','TYMS','TOP2A'],
             discovery=[.993,.982,.975,.979,.968,.926,.972],
             asserted_independent=[.968,.905,.986,.965,.961,.993,.961])
    xx=locate(yang,'independent dataset, we employed dataset gse143383','0.993, 0.982','0.968, 0.905')
    gg,yn=paper_fig(fs['Yang.xml'],'Fig5')
    assert 'ROC' in gg and yn=='12672_2025_2396_Fig5_HTML.jpg'
    fig,fn=paper_fig(fs['Frontiers2023.xml'],'f1')
    assert fn=='fendo-14-1250033-g001.jpg' and all(g in fig for g in ('GSE90713','GSE143383','GSE12368','Venn'))
    cf,cn=paper_fig(fs['PMC11707433.jats'],'ctm270182-fig-0003')
    assert cn=='CTM2-15-e70182-g009.jpg' and 'GSE143383' in cf
    ff,cn4=paper_fig(fs['PMC11707433.jats'],'ctm270182-fig-0004')
    assert cn4=='CTM2-15-e70182-g006.jpg' and 'normal adrenal tissue' in ff
    return {
      'Yang_2025':{'pp_independent_roc':xx,'pp_claim_416_45_91_43':locate(yang,'gse143383 dataset, derived','416 patients','45 patients','91 patients','43 patients'),
                   'pp_figure_5':locate(yang,'fig. 5','(auc) calculation'), 'figure_5_file':yn,'auc_reported':roc},
      'Frontiers_2023':{'pp_reported_127_and_16':locate(zot,'127 acc and 16 normal tissues','206 genes'),
                        'pp_novel_claim':locate(zot,'gse143383 in this study','has not been analyzed previously'),
                        'figure_1_file':fn,'printed_degs_total':206},
      'Shi_2021':{'pp_two_validation_sets':locate(shi,'the analysis of two validation sets','gse90713','gse143383')},
      'Zalivako_2026':{'pp_table_2':locate(ad,'gse143383 58','gse90713 57','affymetrix primeview'),
                        'pp_merged_413':locate(ad,'10 independent gene expression omnibus','final cohort of 413 samples'),
                        'reported_two_partition_sizes':[58,57],'reported_all_merged':413,
                        'minimum_equal_CEL_if_subsets_of_63':58+57-63,
                        'equal_CEL_if_five_normals_excluded_in_both':58+57-58,
                        'max_distinct_human_tumor_record_if_five_normals_excluded_in_both':413-(58+57-58)-1},
      'Fojo_source':{'pp_RNA_63':locate(fojo,'applied on 63 samples including 43 patients','5 normal adrenal tissue controls')},
      'CENPM_2025':{'pp_WGCNA_GTEx_TCGA':locate(ctm,'the rna sequencing','128 normal adrenal glands','gse143383'),
                    'pp_local_adjacent_tissue':locate(ctm,'corresponding tumour-adjacent normal','15 acc patients'),
                    'figure_3_file':cn,'figure_4_file':cn4}
    }



def roc_from_matrices(fs,d,roc):
    genes=roc['genes']
    ps=defaultdict(set)
    with fs['GPL16043.annot'].open(encoding='utf-8-sig',errors='replace') as f:
        field=None
        for rr in csv.reader(f,delimiter='\t'):
            if not rr: continue
            if rr[0]=='ID':
                field=rr.index('Gene Symbol');continue
            if field is None or rr[0].startswith('!') or len(rr)<=field:continue
            gene=rr[field].strip()
            if gene in genes:ps[gene].add(rr[0])
    assert set(ps)==set(genes)
    all_probes=set().union(*ps.values())
    data={}; rows={}
    for g in ['GSE90713','GSE143383']:
        mat={}; keys=None; ordinal=0; probe_rows={}
        lab=d[g][0]
        with gzip.open(fs[g+'.gz'],'rt',encoding='utf-8-sig') as f:
            for rr in csv.reader(f,delimiter='\t'):
                if not rr:continue
                if rr[0]=='!series_matrix_table_end':break
                if rr[0]=='ID_REF':keys=rr[1:];continue
                if keys is not None:
                    ordinal+=1
                if rr[0] in all_probes:
                    assert keys is not None and len(keys)+1==len(rr)
                    probe_rows[rr[0]]=ordinal
                    ca=[float(x) for k,x in zip(keys,rr[1:]) if lab[k]=='acc_tissue']
                    na=[float(x) for k,x in zip(keys,rr[1:]) if lab[k]=='normal_tissue']
                    assert len(ca)==57 and len(na)==5
                    u2=sum(2*(x>y)+(x==y) for x in ca for y in na)
                    mat[rr[0]]=u2
        assert set(mat)==all_probes
        data[g]=mat; rows[g]=probe_rows
    lookup={}
    for gene, aucA, aucB in zip(genes,roc['discovery'],roc['asserted_independent']):
        got=[probe for probe in sorted(ps[gene]) if round(data['GSE90713'][probe]/570,3)==aucA]
        assert len(got)==1,(gene,got)
        selected=got[0]
        a=data['GSE90713'][selected]; z=data['GSE143383'][selected]
        lookup[gene]=dict(platform_gene_symbol_probes=len(ps[gene]),probe_used_both=selected,
                          discovery_concordance_count_times_two=a,validation_concordance_count_times_two=z,
                          discovery_calculated=a/570,validation_calculated=z/570,
                          validation_matrix_probe_row_one_based=rows['GSE143383'][selected],
                          validation_printed=aucB,rounded_validation_matches_label=round(z/570,3)==aucB)
    observed=Counter(round(row['validation_calculated'],3) for row in lookup.values())
    assert observed==Counter(roc['asserted_independent'])
    matrix_order=sorted(lookup,key=lambda gene:lookup[gene]['validation_matrix_probe_row_one_based'])
    matrix_order_auc=[round(lookup[gene]['validation_calculated'],3) for gene in matrix_order]
    assert matrix_order_auc==roc['asserted_independent']
    return dict(by_gene=lookup,independently_fixed_validation_probe_from_discovery=True,
                validation_source_matrix_order_genes=matrix_order,validation_source_matrix_order_auc=matrix_order_auc,
                printed_validation_AUC_order_exactly_equals_source_row_order=True,
                printed_validation_legend_gene_order=genes,
                rank_sum_class_counts={'ACC_tissue':57,'normal_tissue':5,'excluded_cell_line':1},
                declared_precision_decimals=3,discovery_fig5A_rounding_are_equal=7,
                fig5B_equal_AUC_multiset=True,fig5B_per_gene_mismatches=sum(not r['rounded_validation_matches_label'] for r in lookup.values()),
                numerator_is_2_times_case_control_concordances_half_ties=True,rank_auc_denominator_times_two=570,
                tie_comment='Equal rounded AUCs remain indistinguishable as rank magnitudes only.')


def main():
    args=arguments()
    doc=json.loads((HERE/'sources.json').read_text())
    fs=stage_inputs(args,doc['assets'])
    d=target_metadata(fs)
    results={'raw_CEL':pair_tissues(fs,d),'controls':controls(fs,d),'metadata':{},'Xena_Toil':xena(fs),'published_locations':original_text_and_figures(fs)}
    results['Yang_Fig5_rank_AUC']=roc_from_matrices(fs,d,results['published_locations']['Yang_2025']['auc_reported'])
    for g,(y,p,plat,m) in d.items():
        results['metadata'][g]=dict(assay_records=len(y),sample_material_counts=dict(sorted(Counter(y.values()).items())),official_platforms=plat)
    args.out.write_text(json.dumps(results,ensure_ascii=False,sort_keys=True,indent=2)+'\n',encoding='utf-8')


if __name__=='__main__':
    main()
