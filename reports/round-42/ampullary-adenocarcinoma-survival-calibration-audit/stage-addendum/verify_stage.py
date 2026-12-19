#!/usr/bin/env python3
"""Contrast published cluster survival curves with aggregate published clinical strata."""
import argparse, hashlib, io, json, re, tarfile
from collections import Counter
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
import fitz
import numpy as np
from openpyxl import load_workbook
from scipy.stats import chi2

HERE=Path(__file__).resolve().parent


def read(name, directory):
    links=json.loads((HERE/"stage-sources.json").read_text())["inputs"]
    item=links[name]
    if directory:
        b=(directory/name).read_bytes()
    else:
        with urlopen(Request(item["url"],headers={"User-Agent": "Publication aggregate audit/1.0"}),timeout=60) as handle:
            b=handle.read()
    assert hashlib.sha256(b).hexdigest()==item["sha256"],name
    return b


def fl(x): return float(f"{x:.12g}")


def logrank(t,e,g,strata):
    """One common stratified multi-group logrank; conventional tied-time covariance."""
    k=np.unique(g).size
    labels,group=np.unique(g,return_inverse=True)
    U=np.zeros(k)
    V=np.zeros((k,k))
    active=0
    for s in np.unique(strata):
        keep=(strata==s)
        active += bool(np.any(e&keep))
        for h in np.unique(t[e&keep]):
            n=np.bincount(group[(t>=h)&keep], minlength=k)
            d=np.bincount(group[(t==h)&e&keep], minlength=k)
            N=n.sum(); D=d.sum()
            F=n/N
            U+=d-F*D
            if N>1:
                V+=D*(N-D)/(N-1)*(np.diag(F)-np.outer(F,F))
    assert np.linalg.matrix_rank(V)==k-1
    z=U[1:]@np.linalg.solve(V[1:,1:], U[1:])
    return {"n": len(t), "events": int(e.sum()), "levels_used": int(len(np.unique(strata))),
            "levels_with_events": active, "df": k-1, "chi_square":fl(z), "p":fl(chi2.sf(z,k-1))}


def replay(directory):
    b=read("41421_2024_742_MOESM1_ESM.xlsx",directory)
    wb=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    cells=list(wb["Supplenebtary Table 1a"].values)
    h=cells[0];rows=cells[1:]
    assert len(rows)==len({r[0] for r in rows})==198
    def col(name):
        return np.array([row[h.index(name)] for row in rows])
    t,e=col("OS TIME"),col("OS STATUS")=="deceased"
    path=col("PathologySubtype")
    stage=col("TNM")
    assert set(stage)=={"TIS","I","II","III","IV"}
    coarse=np.where(np.isin(stage,["III","IV"]),"III_or_IV","TIS_to_II")
    masks={"all_four_histologies":np.ones(len(rows),dtype=bool),"ampac_without_dac":path!="Duodenum"}
    strata={"none":np.full(len(rows),"all"),"histology":path,"TNM_as_printed":stage,"TNM_two_levels":coarse,
            "histology_x_TNM_two_levels":np.char.add(np.char.add(path,"/"),coarse)}
    root=ET.fromstring(read("article.xml",directory))
    titles={"immune_subtype_methods":"Immune subtype analysis","proteomic_subtype_methods":"Consensus clustering analysis"}
    for title in titles.values():
        sec=next(s for s in root.findall(".//sec") if (s.findtext("title") or "").lower()==title.lower())
        text=" ".join("".join(sec.itertext()).split()).lower()
        assert "clusteralg" in text and "pam" in text and "spearman" in text
        assert "survival" in text
    with fitz.open(stream=read("41421_2024_742_MOESM6_ESM.pdf",directory), filetype="pdf") as pdf:
        supplement = {}
        for lab, page in (("S7",15),("S10",22)):
            content=" ".join(pdf[page-1].get_text().split())
            assert f"Supplementary Fig. {lab}" in content
            assert "K-means consensus clustering" in content and "1,000 resampled" in content
            assert "2 to 6" in content
            supplement[lab]={"caption_pdf_page":page,"algorithm":"K-means","reps":1000,"k_candidates":[2,3,4,5,6]}
    main_settings={}
    for key,needle in (("proteomic_subtype_methods","10,000"),("immune_subtype_methods","1000")):
        sec=next(s for s in root.findall(".//sec") if (s.findtext("title") or "").lower()==titles[key].lower())
        text=" ".join("".join(sec.itertext()).split())
        assert needle in text
        main_settings[key]={"section_id":sec.get("id"),"algorithm":"PAM","distance":"Spearman",
                            "reps":int(needle.replace(",",""))}
    package=read("ConsensusClusterPlus_1.48.0.tar.gz",directory)
    with tarfile.open(fileobj=io.BytesIO(package),mode="r:gz") as archive:
        source=archive.extractfile("ConsensusClusterPlus/R/ConsensusClusterPlus.R").read().decode()
    assert re.search(r'clusterAlg\s*==\s*"km".*?kmeans\(\s*t\(',source,re.S)
    assert re.search(r'clusterAlg\s*==\s*"pam"\s*\)\s*\{\s*this_assignment\s*<-\s*pam\(',source)
    assert "Changing distance to euclidean" in source
    out={}
    for name, mask in masks.items():
        out[name]={}
        for cl in ("Proteomic Cluster","Immune Cluster"):
            g=col(cl)
            out[name][cl]={q:logrank(t[mask],e[mask],g[mask],s[mask]) for q,s in strata.items()}
            # Fixed baseline prognostic grouping positive control; no alternative outcomes searched.
            out[name]["TNM_as_outcome_blind_baseline_control"]=logrank(t[mask],e[mask],stage[mask],strata["none"][mask])
    return {"stage_margins":dict(Counter(stage)), "main_clustering_settings":main_settings,"supplement_caption_settings":supplement,
            "consensusclusterplus_1_48_0_package_paths":{"km":"stats::kmeans","pam":"cluster::pam","raw_matrix_km_with_character_spearman":"set to Euclidean"},"comparisons":out}


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    args=p.parse_args()
    print(json.dumps(replay(args.source_dir),ensure_ascii=False,indent=2,sort_keys=True))
