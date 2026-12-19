#!/usr/bin/env python3
"""Independent aggregate reproduction; all public record keys stay local."""
import argparse
import collections as co
import csv
import gzip
import hashlib
import json
import re
import subprocess
import zipfile
from pathlib import Path

import fitz
import numpy as np
from lxml import etree
from scipy.stats import pearsonr, t

HERE = Path(__file__).resolve().parent
GENES = {"B4GALT1", "PPP1R3B", "MICB", "HHAT", "DSC2", "DNA2", "SCARA3", "NEAT1"}
WGCNA = [('blue', .532, 6.3e-7, .05e-7),
         ('yellow', .567, 7.5e-8, .05e-8),
         ('green', -.564, 9.3e-8, .05e-8),
         ('turquoise', -.475, 1.3e-5, .05e-5),
         ('brown', -.517, 1.5e-6, .05e-6),
         ('grey', -.772, 2e-16, .5e-16)]
M = r'[+-]?(?:[0-9]+(?:\.[0-9]+)?|\.[0-9]+)'

def get(path, entry, offline):
    p=path / entry["file"]
    if not p.is_file():
        if offline:
            raise FileNotFoundError(p)
        print_url=entry["url"]
        range_args = ["--range",entry["byte_range"]] if "byte_range" in entry else []
        subprocess.run(["curl", "-fLsS", "--retry", "2", "--max-time", "120",
                        *range_args, print_url, "-o", str(p)+".part"],check=True)
        Path(str(p)+".part").replace(p)
    actual=hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
    if actual!=entry["sha256"]:
        raise ValueError(f"Digest changed for {p.name}: {actual}")
    return p

def norm(s):
    return ' '.join(s.split())

def text(p):
    return norm(' '.join(etree.parse(str(p)).getroot().itertext()))

def tprob(r,n):
    return float(2*t.sf(abs(r)*np.sqrt((n-2)/(1-r*r)),n-2))

def matrix(p, want_exp=True):
    m={}
    a={}
    with gzip.open(p, "rt", encoding='utf-8', errors='strict') as stream:
        for line in stream:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith(("!Sample_geo_accession", "!Sample_characteristics_ch1",
                                    "!Sample_source_name_ch1", "!Sample_description")):
                continue
            k,*vv=next(csv.reader([line],delimiter="\t"))
            if k=="!Sample_characteristics_ch1":
                for i,v in enumerate(vv):
                    p,sep,x=v.partition(': ')
                    if sep and p.lower() in {"diagnosis","disease status","patient diagnosis","disease state",
                                                 "subject id","brain region"}:
                        m.setdefault(p.lower(), {})[i]=x
            else:
                m[k]=vv
        hdr=next(csv.reader([next(stream)],delimiter="\t"))
        assert hdr[1:]==m['!Sample_geo_accession']
        if want_exp:
            for line in stream:
                if line.startswith("!"):
                    break
                pid,values=line.rstrip('\r\n').split('\t',1)
                a[pid.strip('"')]=np.fromstring(values,sep="\t")
            assert all(v.shape==(len(hdr)-1,) for v in a.values())
    return m,a

def label(m, i, key):
    return m[key][i]

def brain_summary(m, inds):
    return {
        "array_count": dict(co.Counter(m['patient diagnosis'][i] for i in inds)),
        "unique_donors": {d:len({m['subject id'][i] for i in inds if m['patient diagnosis'][i]==d})
                          for d in {m['patient diagnosis'][i] for i in inds}},
        "regions": dict(co.Counter(m['patient diagnosis'][i]+": "+m['brain region'][i] for i in inds)),
        "arrays_per_donor": dict(sorted(co.Counter(co.Counter(m['subject id'][i] for i in inds).values()).items())),
    }

def shi_fig(p, brain, serum):
    d=fitz.open(p)
    a=d[4]
    assert "136 cases" in norm(d[1].get_text())
    assert "91 cases of AD, 56 cases of VaD" in norm(d[1].get_text())
    txt=norm(a.get_text())
    assert '(A) Volcano map of miRNAs; (B) cluster map of miRNAs; (C) volcano map of lncRNAs; (D) cluster' in txt
    w=a.get_text("words")
    assert {r[4] for r in w if r[4].startswith("GSE")}=={"GSE122063","GSE120584"}
    br={s:i for i,s in enumerate(brain['!Sample_geo_accession'])}
    se={s:i for i,s in enumerate(serum['!Sample_geo_accession'])}
    all_ids=[r for r in w if re.fullmatch("GSM[0-9]+",r[4])]
    by={"B": [r[4] for r in all_ids if 400<r[1]<450],
        "D": [r[4] for r in all_ids if 235<r[1]<270]}
    bv=[br[g] for g in by["B"]]; sv=[se[g] for g in by["D"]]
    assert len(bv)==len(set(bv))==80 and len(sv)==len(set(sv))==379 and len(all_ids)==459
    assert set(bv)=={i for i,x in brain['patient diagnosis'].items() if x!="Alzheimer's disease"}
    assert set(sv)=={i for i,x in serum['diagnosis'].items() if x in {'VaD','NC'}}
    return {"pdf_page":5,"text_label_count":len(all_ids),
            "B":brain_summary(brain,bv),
            "D":dict(co.Counter(serum['diagnosis'][i] for i in sv)),
            "figure_caption_orders_A_B_miRNA_C_D_lncRNA":True,
            "both_panels_include_entire_organism_groups":True}, bv

def wgcna(p):
    doc=fitz.open(p)
    im=doc[5].get_images()[0]
    p6=fitz.Pixmap(doc,im[0])
    assert (p6.width,p6.height)==(1767,1247)
    ans={}
    for name,r,v,ph in WGCNA:
        nset=[n for n in range(3,137) if tprob(abs(r)+.0005,n)<=v+ph and tprob(abs(r)-.0005,n)>=v-ph]
        ans[name]={"printed_r_signed_left":r,"printed_p":v,"compatible_n_Pearson":nset,
                   "p_at_80_fixed_r":tprob(r,80),"p_at_19_fixed_r":tprob(r,19)}
    assert all(v["compatible_n_Pearson"]==[77] for v in ans.values())
    return {"pdf_page":6,"embedded_rgb_size":[p6.width,p6.height],
            "rgb_sha256":hashlib.sha256(p6.samples).hexdigest(),"rows":ans,
            "pearson_n_grid":[3,136],"figure_3D_native_crop_xyxy":[938,545,1767,1247]}

def sample_xy(z,n):
    p=fitz.open(stream=z.read(n+'.pdf'),filetype='pdf')[0]
    txt=norm(p.get_text()).replace('−','-')
    b=np.array(re.findall(r'/F1 1 Tf 2 Tr 6\.89 0 0 6\.89 ('+M+') ('+M+r') Tm \(l\) Tj',
                         p.read_contents().decode('latin1')),float)
    mat=re.search(r'R\s*=\s*('+M+r')\s*,\s*p\s*=\s*('+M+r'(?:e[+-]?\d+)?)',txt)
    return b,(float(mat[1]),float(mat[2])) if mat else (None,None)

def read_platform(source):
    with gzip.open(source,'rt',errors='strict') as f:
        for line in f:
            if line.startswith('!platform_table_begin'): break
        head=next(f).rstrip(chr(10)).split(chr(9))
        need=('ID','SPOT_ID','GENE_SYMBOL','REFSEQ')
        ix=[head.index(k) for k in need]
        out={}
        for line in f:
            if line.startswith('!platform_table_end'): break
            a=line.rstrip(chr(10)).split(chr(9))
            out[a[ix[0]]]={q:a[i] for i,q in zip(ix[1:],need[1:])}
        assert len(out)==62976
    return out

def shi_supp(archive,m,D,platform):
    idx=[i for i,v in m['patient diagnosis'].items() if v!="Alzheimer's disease"]
    raw=np.stack([x[idx] for x in D.values()])
    ids=np.array(list(D))
    U=raw-raw.mean(axis=1,keepdims=True)
    un=np.linalg.norm(U,axis=1,keepdims=True)
    U=np.divide(U,un,out=np.zeros_like(U),where=un>0)
    subjects=np.array([m['subject id'][i] for i in idx]); regions=np.array([m['brain region'][i] for i in idx])
    donors=sorted(set(subjects))
    map_by_name={probe:platform[probe]["GENE_SYMBOL"] for probe in ids}
    status=np.array([m['patient diagnosis'][i]=='Vascular dementia' for i in idx])
    out={}; zx={}
    with zipfile.ZipFile(archive) as zz:
        for gene in sorted(GENES):
            a,(rp,pp)=sample_xy(zz,gene)
            assert len(a)==80
            x,y=a.T
            x=(x-x.min())/(x.max()-x.min())
            zx[gene]=x
            pr=pearsonr(x,y)
            Y=y-y.mean(); C=U@Y/np.linalg.norm(Y)
            k=np.argsort(-C)[:2]
            item={"points":len(x),"printed": {"r":rp,"p":pp},"decoded_pearson_r":float(pr.statistic),
                  "decoded_pearson_p_same_80_points":float(pr.pvalue),
                  "array_order_top_probe":str(ids[k[0]]),"array_order_top_probe_r":float(C[k[0]]),
                  "array_order_runner_up_r":float(C[k[1]])}
            found_probe=str(ids[k[0]])
            official_symbol=platform[found_probe]['GENE_SYMBOL']
            candidate_intended=[i for i,probe in enumerate(ids) if gene==map_by_name[probe]]
            assert candidate_intended
            int_top=max(candidate_intended,key=lambda i:C[i])
            item['GPL16699_at_unique_vector_match']=platform[found_probe]
            item['printed_gene_available_annotated_probes']=len(candidate_intended)
            item['printed_gene_best_ordered_vector_r']=float(C[int_top])
            item['printed_gene_best_numeric_probe']=str(ids[int_top])
            item['printed_gene_matches_platform_symbol']=official_symbol==gene
            assert C[k[0]]>.9999999 and C[k[1]]<.99999
            if official_symbol!=gene: assert C[int_top]<.97
            if C[k[0]]>.9999999 and C[k[1]]<.99999:
                official=raw[k[0]]
                for region in ("both","frontal cortex","temporal cortex"):
                    restr=np.full(raw.shape[1],True) if region=="both" else regions==region
                    bins=[(subjects==g)&restr for g in donors]
                    dx=np.array([x[u].mean() for u in bins])
                    dy=np.array([official[u].mean() for u in bins])
                    br=pearsonr(dx,dy)
                    item['19_donor_collapsed_'+region.replace(' ','_')]={"r":float(br.statistic),"p":float(br.pvalue)}
                item['diagnosis_preserving_donor_shuffle']=round(float(permute_strata(bins=[subjects==g for g in donors],
                        x=x, y=official, status=status)),12)
            out[gene]=item
    check=max(float(np.max(np.abs(zx[g]-zx["NEAT1"]))) for g in zx)
    assert [g for g,v in out.items() if v['printed_gene_matches_platform_symbol']]==['NEAT1']
    return {"gene_reports":out,"max_normalized_NKT_x_delta_vs_NEAT1_in_plot_order":check,
            "unchanged_GPL_gene_name_count":1,"different_GPL_gene_name_count":7,
            "GPL_annotation_table_rows":len(platform),"matrix_probes_scanned":len(ids)}

def permute_strata(bins,x,y,status):
    dx=np.array([x[u].mean() for u in bins]); dy=np.array([y[u].mean() for u in bins])
    klass=np.array([status[u][0] for u in bins])
    for z in (dx,dy):
        for v in (True,False): z[klass==v]-=z[klass==v].mean()
        z/=np.linalg.norm(z)
    ref=abs(float(dx@dy)); rng=np.random.default_rng(871223)
    score=0; B=9999
    for k in range(B):
        cand=dy.copy()
        for v in (True,False): cand[klass==v]=rng.permutation(cand[klass==v])
        score+=abs(float(dx@cand))>=ref-1e-12
    return (score+1)/(B+1)

def cross_exact(m,D,j,E):
    p=sorted(D.keys()&E.keys())
    a=np.ascontiguousarray(np.stack([D[k] for k in p],axis=1))
    b=np.ascontiguousarray(np.stack([E[k] for k in p],axis=1))
    same_d={sid:i for i,sid in enumerate(m['!Sample_geo_accession'])}
    same_e={sid:i for i,sid in enumerate(j['!Sample_geo_accession'])}
    q=co.defaultdict(list)
    for i,row in enumerate(a): q[hashlib.sha256(row.tobytes()).digest()].append(i)
    raw_pairs=[]
    for j0,row in enumerate(b):
        for i in q.get(hashlib.sha256(row.tobytes()).digest(),[]):
            if np.array_equal(a[i],row): raw_pairs.append((i,j0))
    common=same_d.keys()&same_e.keys()
    common_equal=sum(np.array_equal(a[same_d[s]],b[same_e[s]]) for s in common)
    return raw_pairs, {"common_probe_count":len(p),"common_GSM":len(common),
                       "same_GSM_and_every_probe_identical":int(common_equal),
                       "exact_pairs_any_GSM":len(raw_pairs),
                       "exact_pairs_different_GSM":len(raw_pairs)-int(common_equal)}

def li_paper(jats,base,hep,nt,br,pc):
    tree=etree.parse(str(jats))
    def table(i):
        cols=tree.xpath(f"//table-wrap[@id='{i}']//tr")
        return [[norm(''.join(c.itertext())) for c in row] for row in cols]
    table1=table("Tab1"); table2=table("Tab2"); table4=table("Tab4")
    assert any(r[:6]==['Glioma','40(38)','50(48)','25(24)','–','170(164)'] for r in table1)
    assert any('82.15%' in ' '.join(r) for r in table4)
    outs={}
    for g,(m,D) in [('GSE113740',hep),('GSE120584',nt),('GSE117064',br),('GSE139031',pc)]:
        q,c=cross_exact(*base,m,D)
        count_base=co.Counter(base[0]['disease status'][i] for i,j in q)
        c['matching_train_classes']=dict(count_base)
        if g=="GSE139031":
            assert len({i for i,j in q})==len({j for i,j in q})==len(q)
            c['matching_train_target_class_and_external_title_class']=dict(co.Counter(
                base[0]['disease status'][i]+' → '+m.get('!Sample_description',m['!Sample_source_name_ch1'])[j]
                for i,j in q))
        outs[g]=c
    c=outs['GSE113740']
    assert c['same_GSM_and_every_probe_identical']==329 and c['common_probe_count']==2565
    assert c['matching_train_classes']['Glioma']==25 and c['matching_train_classes']['Non-cancer control']==10
    output={"comparison_to_training_GSE113486":outs,
        "source_containment_after_whole_training_source_removal":{"glioma":0,"non_cancer_control":0,"other_cancers":0},
        "minimum_post_outlier_same_training_measurements":{"glioma":[25-(40-38)-(25-24),24],
                                                         "non_cancer_control":[10-(100-97)-(10-10),10],
                                                         "other_cancers":[282-sum([1,22,3,2,1,1,1,3,3,2,2,2]),282]},
        "Table2_GSE113740_rows":[r for r in table2 if 'GSE113740' in ' '.join(r)],
        "meningioma_table4":{"printed_positive":13,"printed_n":16,"printed_percentage":82.15,
                             "arithmetic_percentage":100*13/16}}
    return output

def main():
    pp=argparse.ArgumentParser()
    pp.add_argument('--offline',action='store_true')
    pp.add_argument('--cache',type=Path,default=HERE/'.inputs')
    arg=pp.parse_args()
    if not arg.offline: arg.cache.mkdir(parents=True,exist_ok=True)
    src=json.loads((HERE/'source-links.json').read_text())
    I={v['file']:get(arg.cache,v,arg.offline) for v in src}
    bm,bD=matrix(I['GSE122063.gz'])
    ser=matrix(I['GSE120584.gz'])
    old,old_inds=shi_fig(I['Wang.pdf'],bm,ser[0])
    new,new_inds=shi_fig(I['Shi-updated.pdf'],bm,ser[0])
    assert old==new and old_inds==new_inds
    e=text(I['Shi-erratum.xml'])
    assert "flowchart in Figure 1" in e and "and the UniProt" in e
    wg=wgcna(I['Shi-updated.pdf'])
    assert wg==wgcna(I['Wang.pdf'])
    res={"dementia_cortex_all_arrays":brain_summary(bm,list(range(len(bm['!Sample_geo_accession'])))),
         "dementia_serum_all_arrays":dict(co.Counter(ser[0]['diagnosis'].values())),
         "Shi_Fig2_before_and_after_erratum_same":new,
         "Shi_Fig3D_pearson_effective_n":wg,
         "Shi_Supplement_NKT":shi_supp(I['Shi-data.zip'],bm,bD,read_platform(I['GPL16699.platform-prefix.gz'])),
         "Li_Glioma_cross_archive":li_paper(I['glioma.xml'],
                              matrix(I['GSE113486.gz']),matrix(I['GSE113740.gz']),ser,
                              matrix(I['GSE117064.gz']),matrix(I['GSE139031.gz']))}
    print(json.dumps(res,indent=2,sort_keys=True,allow_nan=False,ensure_ascii=False))

if __name__=='__main__':
    main()
