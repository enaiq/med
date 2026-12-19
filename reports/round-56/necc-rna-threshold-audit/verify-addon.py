#!/usr/bin/env python3
"""Original S11 classifications and S14 reported GO term inputs (public aggregates)."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import urllib.request
from zipfile import ZipFile
import xml.etree.ElementTree as ET

from openpyxl import load_workbook
from scipy.stats import hypergeom

HERE=Path(__file__).resolve().parent
W='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'


def inputs(cache,offline):
    cache.mkdir(parents=True,exist_ok=True)
    def read(q):
        key,s=q
        dest=cache/s['file']
        if not dest.exists():
            if offline: raise FileNotFoundError(dest)
            temp=dest.with_suffix(dest.suffix+'.part')
            req=urllib.request.Request(s['url'],headers={'User-Agent':'MedicalAggregateSourceCheck/1.0'})
            with urllib.request.urlopen(req,timeout=90) as a,temp.open('wb') as b:
                while bte:=a.read(1024*1024): b.write(bte)
            temp.replace(dest)
        with dest.open('rb') as f:
            if hashlib.file_digest(f,'sha256').hexdigest()!=s['sha256']:
                raise ValueError(f'Changed publication asset {dest.name}')
        return key,dest
    cfg=json.loads((HERE/'sources-addon.json').read_text())
    with ThreadPoolExecutor(max_workers=3) as p:
        return dict(p.map(read,cfg.items()))


def verify_text(z):
    x=ET.parse(z['article_xml'])
    body=' '.join(' '.join(''.join(node.itertext()).split()) for node in x.iter('p'))
    assert '1671 significantly upregulated and 706 downregulated transcripts' in body
    assert 'Supplementary Fig. 6a and Supplementary Tables 10 and 11' in body
    with ZipFile(z['supp_docx']) as f:
        x=ET.fromstring(f.read('word/document.xml'))
    sup=[' '.join(''.join(t.text or '' for t in p.iter(W+'t')).split()) for p in x.iter(W+'p')]
    cap,=[v for v in sup if v.startswith('Supplementary Fig. 6. Transcriptomic profiling')]
    assert 'paired t' in cap.replace('‑',' ')
    assert '|log₂ fold change| > 1' in cap
    assert 'P < 0.05' in cap


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--cache',type=Path,default=HERE/'source_cache')
    a.add_argument('--offline',action='store_true')
    opt=a.parse_args(); z=inputs(opt.cache,opt.offline)
    verify_text(z)
    w=load_workbook(z['RNA_tables'],read_only=True,data_only=True)
    s=iter(w['Table S11 diff_rna'].values)
    assert next(s)[1:]==('Symbol','FC','pvalue','significance')
    labels=Counter(); flags=Counter(); cross=Counter(); by_id=defaultdict(list)
    for j,line in enumerate(s,2):
        _,gene,f,p,lab=line
        assert isinstance(f,(int,float)) and isinstance(p,(int,float))
        alternative='Up' if p<.05 and f>2 else 'Down' if p<.05 and f<.5 else 'Stable'
        labels[lab]+=1; flags[alternative]+=1; cross[lab,alternative]+=1
        by_id[gene].append((j,f,p,lab,alternative))
    assert sum(labels.values())==15903
    assert labels['Up']==1671 and labels['Down']==706
    assert flags['Up']==885 and flags['Down']==391
    assert cross['Up','Stable']==786 and cross['Down','Stable']==315
    rows=iter(w['Table S14 figure1f'].values)
    assert next(rows)[:8]==('GO_ID','Term','Category','Test','Ref','TestAll','RefAll','geneID')
    GO={}
    for i,r in enumerate(rows,2):
        key,term,_,test,ref,test_all,ref_all,genes,p,fdr,*_=r
        symbols=genes.split(',')
        assert len(set(symbols))==test
        unique=[by_id[k][0] for k in symbols if len(by_id[k])==1]
        old=Counter(z[3] for z in unique);new=Counter(z[4] for z in unique)
        go={'row':i,'term':term,'annotated_hits':test,'pathway_reference_count':ref,
            'tested_go_set_n':test_all,'reference_background_n':ref_all,
            'S11_unique_symbol_matches':len(unique),'S11_reported_label_among_matched':dict(sorted(old.items())),
            'S11_P_FC_threshold_label_among_matched':dict(sorted(new.items())),
            'below_threshold_displayed_S11_Up_n':sum(u[3]=='Up' and u[4]=='Stable' for u in unique),
            'printed_P':p,'direct_hypergeom_upper_tail_P':float(hypergeom.sf(test-1,ref_all,ref,test_all)),
            'printed_FDR':fdr}
        if i==2:
            assert old=={'Up':20,'Stable':5} and new=={'Up':20,'Stable':5}
            assert abs(go['direct_hypergeom_upper_tail_P']-p)<1e-19
            go['S11_labeled_Stable_excluded_hits']=[{'symbol':k,'S11_excel_row':by_id[k][0][0],
                                               'FC':by_id[k][0][1],'P':by_id[k][0][2]}
                                               for k in symbols if len(by_id[k])==1 and by_id[k][0][3]=='Stable']
            assert all(j['P']>.05 and j['FC']>2 for j in go['S11_labeled_Stable_excluded_hits'])
            go['conditional_P_with_20_hits_same_other_counts']=float(hypergeom.sf(19,ref_all,ref,test_all))

        GO[key]=go
    out={'S11_total_rows':sum(labels.values()),'S11_unique_gene_symbols':len(by_id),
         'S11_as_labeled_counts':dict(sorted(labels.items())),'S11_recomputed_counts':dict(sorted(flags.items())),
         'published_label_then_threshold_label':{a+'/'+b:n for (a,b),n in sorted(cross.items())},
         'published_directional_labels_excluded_by_caption_gate':cross['Up','Stable']+cross['Down','Stable'],
         'S14_fig1f_GO_source_trace':GO}
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
