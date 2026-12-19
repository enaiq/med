#!/usr/bin/env python3
"""Audit the public CESnet archive; no individual sample identifiers are emitted."""
import argparse
import gzip
import hashlib
import io
import json
import math
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import fitz
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

PIN = "330380a8fa9dd11cde04578e54d756d0837d9090"
RGE_PATH = "code/3_drug_candidate_analysis/creed_zhang_score_correlation.py"
TC_PATH = "code/3_drug_candidate_analysis/calculate_TC_score_significance.py"
F_PATH = "code/3_drug_candidate_analysis/calculate_repurposing_performance.py"
SCORE_PATH = "result/drug_result/co-essentiality/"
OBS = "PIOGLITAZONE HYDROCHLORIDE"
SOURCES = json.loads(Path(__file__).with_name("sources.json").read_text())["inputs"]
H = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def get(fn, d):
    s = SOURCES[fn]
    if d:
        b = (d/fn).read_bytes()
    else:
        req = urllib.request.Request(s["url"],headers={"User-Agent":"Public literature audit / CESnet"})
        with urllib.request.urlopen(req,timeout=150) as f:
            b=f.read()
    digest=hashlib.sha256(b).hexdigest()
    if digest != s["sha256"]:
        raise ValueError(f"{fn} : original hash differs ({digest}); use the frozen copy")
    return b


def positive_tail(n_obs, rounds, mode):
    return n_obs / rounds if mode=="plain" else (n_obs+1) / (rounds+1)


def bh(p):
    x=np.asarray(p)
    N=len(x)
    i=np.argsort(x)
    q=np.zeros(N)
    q[i]=np.minimum(1,np.minimum.accumulate((N*x[i]/np.arange(1,N+1))[::-1])[::-1])
    return q


def pdf_histogram(raw):
    pdf=fitz.open(stream=raw, filetype="pdf")
    page=pdf[0]
    ds=page.get_drawings()
    words=page.get_text("words")
    ylabels=[(int(w[4]),(w[1]+w[3])/2) for w in words if w[4] in ("0","50","100","150","200","250")]
    assert [a for a,_ in ylabels]==[0,50,100,150,200,250]
    ys=-float(np.polyfit(*zip(*ylabels),1)[0])
    bars=sorted([g["rect"] for g in ds if g.get("fill") and abs(g["fill"][0]-.49765)<.0001
                  and 3.67<=g["rect"].width<=3.69 and g["rect"].y1>155.7],key=lambda a:a.x0)
    assert len(bars)==50 and max(abs(x.x1-y.x0) for x,y in zip(bars,bars[1:]))<.003
    f=np.asarray([a.height/ys for a in bars]); v=np.rint(f).astype(int)
    n=int(v.sum())
    arrow=[d["rect"].x0 for d in ds if d.get("color") and d["color"][0]>.5
           and d["color"][1]<.4 and d["color"][2]<.4 and d["rect"].width<.001]
    assert len(arrow)==1
    x=arrow[0]
    x_ticks=sorted({round(g["rect"].x0,2) for g in ds if g["rect"].width<.01 and
                    1.9<g["rect"].height<2.1 and 155.7<g["rect"].y0<155.9})
    assert len(x_ticks)==3
    slope, anchor=np.polyfit(x_ticks,[.00004,.00008,.00012],1)
    above=[j for j,a in enumerate(bars) if a.x0>x]
    inside=[j for j,a in enumerate(bars) if a.x0<=x<=a.x1]
    assert len(inside)==1 and v[inside[0]]==0
    e=int(v[above].sum())
    return {"page_number":1, "gray_rect_x_width_tolerance_pdf_pts":[3.67,3.69], "y_axis_pdf_pts_per_count":float(ys),
            "x_axis_tick_coords_pdf_pts":x_ticks, "x_arrow_pdf_pts":x,"x_arrow_tc":float(slope*x+anchor),
            "freq_round_max_abs_error":float(np.max(abs(f-v))), "bins":v.tolist(),
            "maximum_bin_frequency":int(v.max()),"all_frequencies":n,"observed_bin_1_based":inside[0]+1,
            "observed_bin_frequency":0,"greater_than_observed":e,"empirical_upper_P":positive_tail(e,n,"plain"),
            "plus_one_empirical_upper_P":positive_tail(e,n,"plus")}


def doc_text(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        root=ET.fromstring(z.read("word/document.xml"))
    return ["".join(x.text or "" for x in a.iter(H+"t")) for a in root.iter(H+"p")]


def stats(y,x):
    r=spearmanr(y,x)
    return {"n":int(len(x)),"rho":float(r.statistic),"asymptotic_two_sided_p":float(r.pvalue)}


def counted_k(s,v):
    idx=np.isfinite(s)
    x=np.asarray(s[idx])
    return int(np.sum(abs(x*v-np.rint(x*v))>1e-8))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--source-dir",type=Path)
    a=parser.parse_args()
    with ThreadPoolExecutor(max_workers=4) as workers:
        loads=dict(zip(SOURCES,workers.map(lambda z:get(z,a.source_dir),SOURCES)))
    published=ET.fromstring(loads["pmc.xml"])
    article_text=" ".join("".join(p.itertext()) for p in published.findall(".//body//p"))
    assert "100 randomly selected groups of genes" in article_text
    assert "we measured the significance of the TC score by empirical P value" in article_text
    assert "15 cancer cell lines" in article_text
    assert "3.79" in article_text
    with zipfile.ZipFile(io.BytesIO(loads["supplement.zip"])) as z:
        s12=pd.read_excel(io.BytesIO(z.read("Table S12.xlsx")),header=1)
        s6=pd.read_excel(io.BytesIO(z.read("Table S6.xlsx")),header=1)
        hist=pdf_histogram(z.read("Figure_S25.pdf"))
        captions=doc_text(z.read("Supplementary material captions.docx"))
    caption=next(p for p in captions if "fraction of the number of random DAGs against 100 permutations" in p)
    assert "100 permutations" in caption
    cb_cv=loads["hela.ttl"].decode()
    assert 'cello:name\t"Uterus, cervix"' in cb_cv
    repo=zipfile.ZipFile(io.BytesIO(loads[f"authors-{PIN}.zip"]))
    def git(p):return repo.read(f"CESnet-repurposing-{PIN}/"+p)
    def csv(p,**kw):return pd.read_csv(io.BytesIO(git(p)),**kw)
    def text(p):return git(p).decode("utf-8").replace("\r\n","\n").splitlines()
    cbytes=gzip.decompress(loads["lincs-cell.txt.gz"])
    sbytes=gzip.decompress(loads["lincs-sig.txt.gz"])
    c0=pd.read_csv(io.BytesIO(cbytes),sep="\t",dtype=str)
    c1=pd.read_csv(io.BytesIO(gzip.decompress(loads["lincs-phase1-cell.txt.gz"])),sep="\t",dtype=str)
    S=pd.read_csv(io.BytesIO(sbytes),sep="\t",usecols=["sig_id","cell_id","pert_iname","pert_type"])
    assert cbytes==git("data/cmap/GSE70138_Broad_LINCS_cell_info_2017-04-28.txt")
    assert sbytes==git("data/cmap/GSE70138_Broad_LINCS_sig_info_2017-03-06.txt")
    roster=c0[(c0.sample_type=="tumor")&(c0.modification=="-666")&(c0.primary_site=="large intestine")].cell_id.to_list()
    CH=lambda c: c.set_index("cell_id").loc["HELA",["primary_site","provider_catalog_id","original_source_vendor"]].to_dict()
    assert CH(c0)==CH(c1)
    da=csv("data/drug/drug_info.txt",sep="\t").dropna(subset=["ID"])
    da["ID"]=da.ID.astype(int)
    cmap=csv("data/cmap/cmap_pubchempy_map.txt",sep="\t")
    M=da.drop_duplicates("ID",keep=False).merge(cmap.drop_duplicates("ID",keep=False),on="ID",validate="one_to_one")
    Z=csv("result/cmap_score/cmap_zhang_score.csv")
    T=csv(SCORE_PATH+"drug_cancer_tc_score.csv").set_index("Drug")
    ss=S[S.cell_id.isin(roster)].merge(Z,on="sig_id",validate="one_to_one").merge(
        M[["ID","drug_name","Standard Drug Name"]],left_on="pert_iname",right_on="drug_name")
    assert set(ss.pert_type)=={"trt_cp"} and ss["dz:552"].notna().all()
    z=(-ss.groupby(["ID","cell_id"])["dz:552"].min()).unstack()
    assert set(z.columns)=={"HELA","HT29"}
    tc=T.COADREAD.rename("TC").rename_axis("Standard Drug Name").reset_index().merge(
        M[["ID","Standard Drug Name"]],on="Standard Drug Name",validate="one_to_one").set_index("ID").TC
    x=pd.DataFrame({"published_groups_RGE":z.median(axis=1),"HT29_only_RGE":z.HT29,"HELA_only_RGE":z.HELA,"TC":tc}).dropna(subset=["TC","published_groups_RGE"])
    assert x.HT29_only_RGE.notna().all()
    tak=int(da.set_index("Standard Drug Name").loc["TAK-733","ID"])
    within2=x[x.HELA_only_RGE.notna()]
    score_shift=abs(x.HT29_only_RGE-x.published_groups_RGE)
    phase_counts={}
    final_ids=set(x.index)
    for nm in roster:
        oo=ss[ss.cell_id.eq(nm)]
        f=oo[oo.ID.isin(final_ids)]
        phase_counts[nm]={"GEO_all_profiles":int(S.cell_id.eq(nm).sum()), "matched_profiles_before_TC_filter":len(oo),
                          "compounds_before_TC_filter":int(oo.ID.nunique()),"matched_profiles_final":len(f),
                          "compounds_final":int(f.ID.nunique())}
    raw_p=csv(SCORE_PATH+"drug_tc_score_pvalue.csv").set_index("Drug")
    all_q=csv(SCORE_PATH+"drug_tc_score_fdr.csv").set_index("Drug")
    F=csv("result/repurposing/F1_performance.csv").set_index("Type")["co-essentiality"]
    cancer=list(F.index)
    dd=s12.set_index("DrugName")
    eligible=s12[s12.Status.eq("APPROVED") & s12.Pathology.fillna("").map(lambda a:"Oncology" not in a.split(" | "))].set_index("DrugName")
    from_git=da[da.Status.eq("APPROVED") & da.Pathology.fillna("").map(lambda a:"Oncology" not in a.split(" | "))].set_index("Standard Drug Name")
    assert set(from_git.index)==set(eligible.index)
    assert (from_git["Cancer(s)"].reindex(eligible.index)==eligible["Cancer(s)"]).all()
    Q=all_q.reindex(eligible.index)[cancer]
    pred=Q.le(.05)
    gold=eligible["Cancer(s)"].eq("CLINICAL CANCER")
    r0=np.tile(gold.to_numpy()[:,None],(1,len(cancer)))
    x0=pred.to_numpy()
    n_pred=x0.sum(axis=0)
    hits=(x0&r0).sum(axis=0)
    f1=2.*hits/(r0.sum(axis=0)+n_pred)
    assert np.allclose(F.to_numpy(),f1,rtol=0,atol=1e-14)
    published_pairs=set(zip(s6.Drug,s6.Repurpose))
    q_pairs=set(Q.where(pred).stack().index)
    assert published_pairs==q_pairs
    records=s6.assign(CID=dd.PubChemID.reindex(s6.Drug).to_numpy())
    labels=[]
    for cid,zs in records[records.duplicated(["CID","Repurpose"],keep=False)].groupby("CID"):
        labels.append({"CID":int(cid),"names":sorted(zs.Drug.unique().tolist()),"cancers":sorted(zs.Repurpose.unique().tolist())})
    aq=Q.where(pred).stack().to_numpy()
    pp=raw_p[cancer].stack().to_numpy()
    parts=[k for k in ("ATOVAQUONE","EFLORNITHINE","TERIFLUNOMIDE",OBS)]
    cand={k:{"raw_p":float(raw_p.at[k,"LUAD"]),"archived_adjusted_p":float(all_q.at[k,"LUAD"]),
             "archived_TC":float(T.at[k,"LUAD"]),"name_disease_scope":dd.loc[k,"Pathology"]} for k in parts}
    trials={}
    for study in ("NCT05500508","NCT04648033","NCT02628080"):
        tr=json.loads(loads[study+".json"])["protocolSection"]
        trials[study]={"conditions":tr["conditionsModule"]["conditions"],"phase":tr["designModule"]["phases"],
                       "primary_outcomes":[z["measure"] for z in tr["outcomesModule"]["primaryOutcomes"]]}
    a3,b3="SALBUTAMOL","SALBUTAMOL SULPHATE"
    def exact_pair(df): return int(np.sum(df.loc[a3,cancer].to_numpy()==df.loc[b3,cancer].to_numpy()))
    tc_code=text(TC_PATH); f_code=text(F_PATH)
    assert tc_code[26].strip()=="perm_num = 1000" and "stats.norm.sf(zscore)" in tc_code[52]
    old_prism=csv(SCORE_PATH+"drug_tc_score_ic50_spearmanr_pubchem_median.csv").set_index("Type")
    out={
      "archive":{"commit":PIN,"article_doi":"10.1093/gpbjnl/qzaf070","repo_GSE70138_cells_and_signatures_identical_bytes_to_GEO":True},
      "figure4E":{"published_rounded_rho":.303,"published_p":.00198,"listed_lines":len(roster),"GEO_total_L5_profiles":len(S),
                  "unique_matched_drugs_before_TC_filter":len(z),"eligible_unique_PubChem_join_before_site_filter":len(M),
                  "raw_CMap_mapping_rows":len(cmap),"unique_CMap_mapping_ids":int(cmap.ID.nunique()),
                  "official_two_phase_HELA_catalog_entries":[CH(c0),CH(c1)],"Cellosaurus_0030_anatomical_site":"Uterus, cervix",
                  "per_listed_cell_lines":phase_counts,"as_published_replayed":stats(x.published_groups_RGE,x.TC),
                  "corrected_HT29_only_same_drugs":stats(x.HT29_only_RGE,x.TC),
                  "HELA_only_common_75_not_same_full_population":stats(within2.HELA_only_RGE,within2.TC),
                  "same_two_line_coverage_subset_before":stats(within2.published_groups_RGE,within2.TC),
                  "same_two_line_coverage_subset_HT29_only":stats(within2.HT29_only_RGE,within2.TC),
                  "compounds_changed":int((score_shift>0).sum()),"maximum_absolute_rge_change":float(score_shift.max()),
                  "maximum_absolute_rank_change":float(np.max(abs(x.HT29_only_RGE.rank()-x.published_groups_RGE.rank()))),
                  "TAK733_example":{"TC":float(x.at[tak,"TC"]),"original_RGE":float(x.at[tak,"published_groups_RGE"]),
                                    "HT29_RGE":float(x.at[tak,"HT29_only_RGE"]),
                                    "original_rank_percentile":float(x.published_groups_RGE.rank(pct=True).loc[tak]),
                                    "HT29_rank_percentile":float(x.HT29_only_RGE.rank(pct=True).loc[tak])},
                  "separate_PRISM_figure4B_archived_colorectal_rho":float(old_prism.at["COADREAD","spearmanr"])},
      "S25_and_p_value":{"caption_says_100":True,"published_text_TC_LUAD":.00139,"published_figure_annotated_TC":.0000816,
                         "published_figure_histogram":hist,"archived_LUAD_examples":cand,
                         "archived_code_normal_tail_line":53,"archived_code_unused_permutation_declaration_line":27,
                         "archive_family_p_within_17_types":len(pp),"archive_raw_P_off_100_grid_tol_1e_8":counted_k(pp,100),
                         "archive_raw_P_off_101_grid_tol_1e_8":counted_k(pp,101),
                         "archive_raw_P_strictly_between_0_and_01":int(np.sum((pp>0)&(pp<.01))),
                         "candidate_positive_q_below_01":int(np.sum((aq>0)&(aq<.01))),
                         "candidate_positive_q_below_1_over_101":int(np.sum((aq>0)&(aq<1/101))),
                         "proof_precondition_BH_q_ge_p_demo":bh([0.,.01,.02,1.]).tolist()},
      "figure5_F1":{"name_rows_in_approved_selection":len(eligible),"positive_per_cancer":int(gold.sum()),
                    "negative_per_cancer":int((~gold).sum()),"distinct_positive_label_column_vectors":len(set(map(tuple,r0.T))),
                    "F1_replays_with_absolute_tolerance_1e_14":int(sum(np.isclose(f1,F.to_numpy(),rtol=0,atol=1e-14))),
                    "F1_kept_after_cancer_label_columns_rotate":np.array_equal(r0,np.roll(r0,1,axis=1)),
                    "coessentiality_candidate_names_with_any_trial":int((pred.any(axis=1)&gold).sum()),"name_cancer_pairs_called_true_positive":int(np.sum(hits)),
                    "F1_per_cancer":[{"cancer":k,"called":int(n),"generic_trial_positive":int(tp),"F1":r} for k,n,tp,r in zip(cancer,n_pred,hits,f1)],
                    "source_code_F1_gold_label_lines":[j for j,l in enumerate(f_code,1) if 'Y = ' in l and ('Cancer(s)' in l or 'CLINICAL CANCER' in l)],
                    "registry_examples":trials},
      "identifier_units":{"S12_distinct_drug_names":int(s12.DrugName.nunique()),"S12_distinct_PubChem":int(s12.PubChemID.nunique()),
                          "S12_names_in_repeated_PubChem_groups":int(s12.PubChemID.duplicated(keep=False).sum()),
                          "eligible_names":len(eligible),"eligible_PubChem":int(eligible.PubChemID.nunique()),
                          "S6_exact_q_pass_name_cancer_pairs":len(published_pairs),"S6_distinct_names":int(s6.Drug.nunique()),
                          "S6_distinct_PubChem":int(records.CID.nunique()),"S6_distinct_PubChem_cancer_pairs":len(records.drop_duplicates(["CID","Repurpose"])),
                          "S6_repeated_PubChem_cancer_examples":labels,
                          "same_PubChem_2083_Salbutamol_variants_exact_full17":[exact_pair(T),exact_pair(raw_p),exact_pair(all_q)]}
    }
    print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
