#!/usr/bin/env python3
"""Recheck salivary ACC source identifiers, CEL duplication and aggregate effects.

Python 3.11+, NumPy, SciPy. With --offline, use cached official inputs.
The output excludes sample IDs, raw measurements and cross-file mappings.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import re
import subprocess
import tarfile
import xml.etree.ElementTree as ET

import numpy as np
from scipy.stats import mannwhitneyu, t, ttest_rel, wilcoxon
    
NCBI = "https://ftp.ncbi.nlm.nih.gov/geo"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com"
GSES = ("36820", "57901", "59700", "59701", "59702", "88804", "153002")
MATS = ("36820","59701","88804","153002")
RAWS = ("88804","153002")
SOURCES = {
    **{f"GSE{x}.txt": f"{GEO}?acc=GSE{x}&form=text&view=brief&targ=all" for x in GSES},
    **{f"GSE{x}.gz": f"{NCBI}/series/GSE{x[:-3]}nnn/GSE{x}/matrix/GSE{x}_series_matrix.txt.gz" for x in MATS},
    **{f"GSE{x}_RAW.tar": f"{NCBI}/series/GSE{x[:-3]}nnn/GSE{x}/suppl/GSE{x}_RAW.tar" for x in RAWS},
    "GPL6244.gz": f"{NCBI}/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz",
    "GPL570.gz": f"{NCBI}/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
    "Yan.xml": f"{PMC}/PMC12853080.1/PMC12853080.1.xml",
    "Yan-fig3.jpg": f"{PMC}/PMC12853080.1/ol-31-03-15467-g02.jpg",
    "Yan.pdf": "https://www.spandidos-publications.com/10.3892/ol.2026.15467/download",
    "Yang.xml": f"{PMC}/PMC12800263.1/PMC12800263.1.xml",
    "PRAME.xml": f"{PMC}/PMC13521806.1/PMC13521806.1.xml",
    "PRAME.pdf": f"{PMC}/PMC13521806.1/PMC13521806.1.pdf",
    "PRAME-actual-Fig1.webp": f"{PMC}/PMC13521806.1/CTM2-16-e70787-g005.webp",
    "NMJ.xml": f"{PMC}/PMC10961157.1/PMC10961157.1.xml",
    "Hao-article.html": "https://ebhyxbwk.njournal.sdu.edu.cn/CN/10.6040/j.issn.1673-3770.0.2022.278",
}
VERIFY = [f"GSE{x}.txt" for x in GSES] + [f"GSE{x}.gz" for x in MATS] + [f"GSE{x}_RAW.tar" for x in RAWS] + [
    "GPL6244.gz","GPL570.gz","PRAME.xml","NMJ.xml","Yan.xml"
]
GENE_PANEL = ("DLGAP5","NUF2","PLIN2","PRAME","MYB")
HAO_SIX = ("DTL","CENPU","BUB1B","ANLN","CENPF","TOP2A")
HAO_FOUR = ("CDK1","NUSAP1","CCNB2","KIF11")
# Columns in official GSE88804 _series_matrix_ (1-based, in Fig. 1B order);
# inspect PMC13521806 PDF physical page 5, panel B, top-right chart.
PLOT_1B_TUMOR_COLUMNS = (12,3,11,4,10,5,7)
PLOT_1B_NORMAL_COLUMNS = (18,22,21,19,20,16,17)

def file_sha(path):
    with path.open("rb") as h:
        return hashlib.file_digest(h,"sha256").hexdigest()

def fresh_fetch(path,url,offline):
    if path.is_file():
        return path
    if offline:
        raise FileNotFoundError(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    subprocess.run(["curl","--fail","--silent","--show-error","--location",
                    "--retry","2","--max-time","240","-o",str(tmp),url],check=True)
    tmp.replace(path)
    return path

def classification(series, title, source):
    if series=="36820":
        return "xenograft" if "mouse host" in source else "normal"
    if series=="88804":
        return {"ACC case":"surgical", "ACC xenograft":"xenograft","NSG":"normal"}[source]
    if series=="153002":
        return {"tumor tissue FF":"surgical","normal tissue FF":"normal"}[source]
    if series=="59701":
        return "normal" if title.casefold().startswith("match norma") else "surgical"
    raise ValueError(series)

def matrix(series,path):
    meta={}
    probes={}
    using_data = False
    with gzip.open(path,"rt",encoding="utf8",errors="strict") as f:
        for row in csv.reader(f,delimiter="\t"):
            if not row:
                continue
            if row[0]=="!series_matrix_table_begin":
                using_data=True
            elif row[0]=="!series_matrix_table_end":
                break
            elif not using_data:
                meta[row[0]]=row[1:]
            elif row[0]=="ID_REF":
                assert meta["!Sample_geo_accession"]==row[1:]
            else:
                probes[row[0]]=np.asarray(row[1:],dtype=float)
    gsm=meta["!Sample_geo_accession"]
    title=meta["!Sample_title"]
    sources=meta["!Sample_source_name_ch1"]
    labels=np.asarray([classification(series,k,v) for k,v in zip(title,sources,strict=True)])
    return gsm,title,labels,probes

def raw_cels(path):
    values={}
    with tarfile.open(path,"r|*") as tr:
        for member in tr:
            name=Path(member.name).name
            if not name.lower().endswith(".cel.gz"):
                continue
            k=re.match(r"^(GSM\d+)_",name)[1]
            b=tr.extractfile(member).read()
            raw=gzip.decompress(b)
            assert k not in values and len(raw)>1_000_000
            values[k]=(hashlib.sha256(raw).digest(),hashlib.sha256(b).digest(),len(raw))
    assert len({v[0] for v in values.values()})==len(values)
    return values

def get_series_metadata(path):
    lines=path.read_text(encoding="utf8").splitlines()
    def vals(tag): return [x.split(" = ",1)[1] for x in lines if x.startswith(f"!{tag} = ")]
    return {"title":vals("Series_title")[0], "design":vals("Series_overall_design")[0],
            "platforms": vals("Series_platform_id"),"entries":set(vals("Series_sample_id")),
            "super_sub_links":[x for x in vals("Series_relation") if x.startswith(("SubSeries","SuperSeries"))],
            "organisms":sorted(set(vals("Sample_organism_ch1")))}
    
def probe_table(path,genes):
    d={g:[] for g in genes}
    with gzip.open(path,"rt",encoding="utf8") as f:
        for row in csv.reader(f,delimiter="\t"):
            if len(row) >= 3 and re.fullmatch(r"\d+(?:_[A-Za-z]+)*",row[0]) and row[2] in d:
                d[row[2]].append(row[0])
    return {g:ids for g,ids in d.items() if ids}

def f8(x):
    return float(f"{float(x):.11g}")

def quant(x):
    return [f8(np.min(x)),f8(np.median(x)),f8(np.max(x))] if len(x) else None

def stats(x,y):
    v=x.var(ddof=1)/len(x)
    w=y.var(ddof=1)/len(y)
    se=np.sqrt(v+w)
    df=(v+w)**2/(v*v/(len(x)-1)+w*w/(len(y)-1))
    diff=x.mean()-y.mean()
    prob=2*t.sf(abs(diff/se),df)
    margin=t.ppf(.975,df)*se
    cmp=x[:,None]-y[None,:]
    return {"n":[len(x),len(y)],"difference":f8(diff),"se_welch":f8(se),"p_welch":f8(prob),
            "ci95_welch":[f8(diff-margin),f8(diff+margin)],
            "p_mann_whitney_asymptotic":f8(mannwhitneyu(x,y,alternative="two-sided",method="asymptotic").pvalue),
            "auc_higher_is_tumor":f8(((cmp>0).sum()+.5*(cmp==0).sum())/cmp.size)}

def pairs_59701(titles):
    seen={}
    for col,title in enumerate(titles):
        fusion,rep=re.search(r"fusion (positive|negative) tumor; biological rep(\d+)",title,re.I).groups()
        role="normal" if title.casefold().startswith("match norma") else "surgical"
        p=seen.setdefault((fusion,int(rep)),{})
        assert role not in p
        p[role]=col
    assert len(seen)==12 and all(set(t)=={"normal","surgical"} for t in seen.values())
    return ([p["surgical"] for _,p in sorted(seen.items())],
            [p["normal"] for _,p in sorted(seen.items())])

def get_xml_text(node):
    return " ".join("".join(node.itertext()).split())

def paper_checks(source):
    pr=ET.parse(source["PRAME.xml"])
    cm=ET.parse(source["NMJ.xml"])
    method=[get_xml_text(p) for p in pr.findall(".//p") if "Transcriptome datasets GSE57901" in get_xml_text(p)]
    results=[get_xml_text(p) for p in pr.findall(".//p") if "12 tumour and 12" in get_xml_text(p)]
    assert len(method)==len(results)==1 and "GSE88804" in method[0] and "edgeR" in method[0]
    assert "GSE59701" in results[0] and re.search(r"7 tumour and 7",results[0])
    fig1=next(f for f in pr.findall(".//fig") if f.findtext("label").casefold()=="figure 1")
    assert "microarrays" in get_xml_text(fig1.find("caption"))
    assert fig1.find("graphic").get("{http://www.w3.org/1999/xlink}href") == "CTM2-16-e70787-g005.webp"
    data=[get_xml_text(p) for p in cm.findall(".//p") if "comprised nine ACC tissues" in get_xml_text(p)]
    assert len(data)==1 and "eight cancer tissues and three normal tissues" in data[0]
    assert "GPL571" in data[0] and "30 ACC and seven normal samples" in data[0]
    return {"PRAME":{"methods_2_15_first_accession":"GSE57901","results_3_1_first_accession":"GSE59701",
            "results_3_1_n":[[12,12],[7,7]],"figure_1_ab_arrays":True},
            "Cureus":{"published_three_group_n":[[9,7],[30,7],[8,3]],
                      "published_GSE36820_platform":"GPL571",
                      "selected_GSE88804_surgical_CEL_overlap_range":[9-2,9],
                      "selected_GSE88804_CEL_control_overlap":7}}

def sensitivity(m, common_a, common_b, probes):
    a_ids,a_title,a_labels,a=m["88804"]
    b_ids,b_title,b_labels,b=m["153002"]
    k_ids,k_title,k_labels,k=m["59701"]
    train_t,train_n=pairs_59701(k_title)
    fig_t=[n-1 for n in PLOT_1B_TUMOR_COLUMNS]
    fig_n=[n-1 for n in PLOT_1B_NORMAL_COLUMNS]
    assert set(a_labels[fig_t])=={"surgical"} and set(a_labels[fig_n])=={"normal"}
    assert set(fig_t+fig_n) <= set(common_a)
    a_t=np.flatnonzero(a_labels=="surgical")
    a_n=np.flatnonzero(a_labels=="normal")
    b_full_t=np.flatnonzero(b_labels=="surgical")
    b_n=np.flatnonzero(b_labels=="normal")
    b_cloned_t=[j for j in common_b if b_labels[j]=="surgical"]
    b_cloned_n=[j for j in common_b if b_labels[j]=="normal"]
    b_new_t=[j for j in b_full_t if j not in common_b]
    genes={}
    for gene in GENE_PANEL:
        genes[gene]={}
        for q in probes.get(gene,[]):
            if not q in a or not q in b or not q in k:
                continue
            genes[gene][q]={
                "GSE59701_12_pairs_unpaired_descriptive":stats(k[q][train_t],k[q][train_n]),
                "GSE88804_in_Fig1B":stats(a[q][fig_t],a[q][fig_n]),
                "GSE88804_omitted_surgical_vs_same_controls":stats(a[q][[i for i in a_t if i not in fig_t]],a[q][a_n]),
                "GSE88804_all_surgical":stats(a[q][a_t],a[q][a_n]),
                "GSE153002_added_tumors_vs_same_controls":stats(b[q][b_new_t],b[q][b_n]),
                "GSE153002_original_deduplicated":stats(b[q][b_full_t],b[q][b_n]),
                # Deliberately replicate published GSE153002 processed values only.
                "GSE153002_repeated_as_independent_scenario":stats(
                    b[q][list(b_full_t)+b_cloned_t],b[q][list(b_n)+b_cloned_n]),
            }
    return {"fig1b_selected_surgical_normal":[len(fig_t),len(fig_n)],
            "fig1b_exact_CELs_repeated_in_GSE153002":[sum(i in common_a for i in fig_t),sum(i in common_a for i in fig_n)],
            "fig1b_archive_omitted_surgical_xenografts":[int(len(a_t)-len(fig_t)),int((a_labels=="xenograft").sum())],
            "fixed_marker_sensitivity":genes}

def yan_validation(m,source):
    y=ET.parse(source["Yan.xml"])
    assert any("30 ACC samples and 7 normal samples" in get_xml_text(p) for p in y.findall(".//p"))
    assert any("Mann" in get_xml_text(p) and "independent samples" in get_xml_text(p) for p in y.findall(".//p"))
    assert any("merged dataset" in get_xml_text(p) and "GSE153002" in get_xml_text(p) for p in y.findall(".//fig"))
    _,_,d,t=m["36820"]
    probes=probe_table(source["GPL570.gz"],["NUF2"])["NUF2"]
    assert probes==["223381_at"]
    x=t[probes[0]][d=="xenograft"]
    z=t[probes[0]][d=="normal"]
    test=mannwhitneyu(x,z,alternative="two-sided",method="exact")
    assert test.statistic==len(x)*len(z)
    return {"chip_probe":probes[0], **stats(x,z), "tumor_type":"human tumor xenograft grown in mouse",
            "p_mann_whitney_exact_two_sided":f8(test.pvalue),
            "complete_separation":True,
            "significance_reproduced_by_exact_not_continuity_corrected_asymptotic_at_0_01": bool(
                test.pvalue < .01 <= mannwhitneyu(x,z,method="asymptotic").pvalue)}

def hao_sensitivity(m, probes):
    gsm,titles,label,k=m["59701"]
    tt,nn=pairs_59701(titles)
    S=np.asarray(list(itertools.product([-1,1],repeat=len(tt))))
    out={}
    for g in HAO_SIX+HAO_FOUR:
        ps=[p for p in probes[g] if p in k]
        assert len(ps)==1
        x=k[ps[0]][tt];y=k[ps[0]][nn];d=x-y
        out[g]={"probe":ps[0],"reported_significant_higher":g in HAO_SIX,**stats(x,y),
                "p_paired_t":f8(ttest_rel(x,y).pvalue),
                "p_paired_wilcoxon_exact":f8(wilcoxon(x,y,method="exact").pvalue),
                "p_paired_sign_flip_exact":f8(np.mean(np.abs(S@d)>=abs(d.sum())-1e-10))}
    for metric in ("p_welch","p_paired_t","p_paired_wilcoxon_exact","p_paired_sign_flip_exact"):
        order=sorted(out,key=lambda x:out[x][metric])
        final=1.
        for i in range(len(order)-1,-1,-1):
            name=order[i]
            final=min(final,out[name][metric]*len(order)/(i+1))
            out[name][f"bh_{metric}"]=f8(final)
    return out

def rma_validate(m,i,j):
    a=m["88804"][3];b=m["153002"][3]
    p=sorted(set(a)&set(b))
    A=np.stack([a[x] for x in p]);B=np.stack([b[x] for x in p])
    both=np.column_stack((A,B))
    r_raw=np.corrcoef(both.T)[:A.shape[1],A.shape[1]:]
    # Remove array-wide gene profile separately in each study so the comparison
    # tests sample residuals rather than common high/low abundance genes.
    A-=np.median(A,axis=1,keepdims=True)
    B-=np.median(B,axis=1,keepdims=True)
    r_res=np.corrcoef(np.column_stack((A,B)).T)[:A.shape[1], A.shape[1]:]
    mask=np.ones(r_res.shape,dtype=bool);mask[i,j]=False
    return {"shared_probes":len(p),"paired_Pearson_raw_min_median_max":quant(r_raw[i,j]),
            "paired_Pearson_centered_min_median_max":quant(r_res[i,j]),
            "nonmatched_centered_max":f8(r_res[mask].max()),
            "paired_centered_mutual_top":sum(int(r_res[k].argmax()==l and r_res[:,l].argmax()==k) for k,l in zip(i,j,strict=True)),
            "all_pair_comparisons":int(r_res.size)}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path,default=Path(".cache"))
    parser.add_argument("--offline",action="store_true")
    parser.add_argument("--sources",action="store_true",help="show all public source paths")
    args=parser.parse_args()
    if args.sources:
        print(json.dumps(SOURCES,indent=2,sort_keys=True));return
    source={k:fresh_fetch(args.cache/k,SOURCES[k],args.offline) for k in VERIFY}
    m={series:matrix(series,source[f"GSE{series}.gz"]) for series in MATS}
    meta={series:get_series_metadata(source[f"GSE{series}.txt"]) for series in GSES}
    for x in MATS:
        assert set(m[x][0])==meta[x]["entries"], x
    assert meta["57901"]["organisms"]==["Saccharomyces cerevisiae"]
    assert meta["59701"]["organisms"]==["Homo sapiens"]
    p_metadata={x:{k:v for k,v in info.items() if k in ("organisms","platforms","super_sub_links")} |
        {"archive_n":len(info["entries"])} for x,info in meta.items()}
    p_metadata["59702"]["children_disjoint_and_exact_union"]=(
        not (meta["59700"]["entries"] & meta["59701"]["entries"])
        and meta["59700"]["entries"] | meta["59701"]["entries"] == meta["59702"]["entries"])
    assert p_metadata["59702"]["children_disjoint_and_exact_union"] and "same set of tumors" in meta["59702"]["design"]
    ra,rb=(raw_cels(source[f"GSE{x}_RAW.tar"]) for x in RAWS)
    a_gsm,b_gsm=(m[x][0] for x in RAWS)
    assert set(a_gsm)==set(ra) and set(b_gsm)==set(rb) and not set(a_gsm)&set(b_gsm)
    b_rev={rb[x][0]:i for i,x in enumerate(b_gsm)}
    i,j=zip(*[(i,b_rev[ra[k][0]]) for i,k in enumerate(a_gsm) if ra[k][0] in b_rev],strict=True)
    ac,bc=(m[x][2] for x in RAWS)
    assert len(i)==20 and all(ac[k]==bc[l] for k,l in zip(i,j,strict=True))
    assert Counter(ac[list(i)])=={"surgical":13,"normal":7}
    assert Counter(m["36820"][2])=={"xenograft":11,"normal":3}
    gene_set=GENE_PANEL+HAO_SIX+HAO_FOUR
    probes=probe_table(source["GPL6244.gz"],gene_set)
    result={
        "archive_tissue_counts":{x:dict(Counter(v[2])) for x,v in m.items()},
        "official_series":p_metadata,
        "exact_CEL":{
            "gzip_CEL_counts":[len(ra),len(rb)],
            "shared_GSM_count":len(set(a_gsm)&set(b_gsm)),
            "literal_CEL_matches":len(i),
            "by_tissue":dict(Counter(ac[list(i)])),
            "same_gzip_container_among_matches":sum(int(ra[a_gsm[k]][1]==rb[b_gsm[l]][1]) for k,l in zip(i,j,strict=True)),
            "unmatched_by_tissue_left":dict(Counter(ac[[x for x in range(len(ac)) if x not in i]])),
            "unmatched_by_tissue_right":dict(Counter(bc[[x for x in range(len(bc)) if x not in j]])),
            "shared_decompressed_CEL_size_min_median_max":quant([ra[a_gsm[k]][2] for k in i]),
            "merged_surgery_and_normal_nominal_distinct": [int((ac!="xenograft").sum()+len(bc)),len(bc)],
            "merged_all_nominal_distinct": [len(ac)+len(bc),len(ac)+len(bc)-len(i)]
        },
        "published_checks":paper_checks(source),
        "PRAME_selected_and_downstream_sensitivity":sensitivity(m,i,j,probes),
        "Hao_12_pair_validation":hao_sensitivity(m,probes),
        "Yan_GSE36820_Fig3C_source_reproduction":yan_validation(m,source),
        "independent_preprocessed_matrix_fingerprints":rma_validate(m,i,j),
        "frozen_binary_input_sha256":{k:file_sha(source[k]) for k in VERIFY if not k.endswith(".txt")},
    }
    print(json.dumps(result,indent=2,ensure_ascii=False,sort_keys=True,allow_nan=False))

if __name__=="__main__":
    main()
