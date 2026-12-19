#!/usr/bin/env python3
"""Reproduce the dbDEMC 3.0 audit. Only aggregate values and public catalog keys are emitted."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from PIL import Image
from scipy import ndimage
from scipy.optimize import minimize_scalar
from scipy.stats import hypergeom, t as student_t

FORM = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={}&targ=self&form=text&view=full"
MATRIX = "https://ftp.ncbi.nlm.nih.gov/geo/series/{}/{}/matrix/{}_series_matrix.txt.gz"
TCGA_ORDER = "CESC UCEC KIRP LIHC KIRC KICH PRAD LUSC STAD HNSC BLCA CHOL READ COAD ESCA BRCA THCA LUAD PAAD".split()
NUMERIC = "logFC AveExpr Tvalue Pvalue adjPvalue Bvalue".split()
PROBES = {"hsa-miR-199a-3p": "hsa-miR-199a-3p+hsa-miR-199b-3p",
          "hsa-miR-181b": "hsa-miR-181b+hsa-miR-181d"}
H = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
SOURCES = json.loads(Path(__file__).with_name("sources.json").read_text())["inputs"]


def get(name, directory):
    src = SOURCES[name]
    if directory is not None:
        raw = (directory / name).read_bytes()
    else:
        req = urllib.request.Request(src["url"], headers={"User-Agent": "Public literature audit / dbDEMC"})
        with urllib.request.urlopen(req, timeout=120) as obj:
            raw = obj.read()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != src["sha256"]:
        # Some public GEO matrix gzip wrappers can be regenerated; pin uncompressed bytes too.
        content_hash = src.get("decoded_sha256")
        if not (content_hash and hashlib.sha256(gzip.decompress(raw)).hexdigest() == content_hash):
            raise ValueError(f"{name}: source SHA256 differs ({digest}); use the frozen file")
    return raw


def clean_tsv(raw, strict=True):
    lines = raw.decode("utf-8").splitlines()
    n = lines[0].count("\t")
    assert not strict or all(ln.count("\t") == n for ln in lines)
    return list(csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE))


def geo_matrix(raw, read_matrix=False):
    txt = gzip.decompress(raw).decode("utf-8").replace("\r\n", "\n")
    head, values = txt.split("!series_matrix_table_begin\n", 1)
    meta = {}
    for row in csv.reader(head.splitlines(), delimiter="\t"):
        if len(row) > 1:
            meta.setdefault(row[0], []).append(row[1:])
    if not read_matrix:
        return meta
    lines = csv.reader(values.split("!series_matrix_table_end", 1)[0].splitlines(), delimiter="\t")
    col_names = next(lines)
    values = {r[0]: np.asarray([float(z) if z not in ("", "null", "NA") else np.nan for z in r[1:]])
              for r in lines if r}
    assert all(len(v) == len(col_names) - 1 for v in values.values())
    return meta, values


def docx_rows(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        root = ET.fromstring(z.read("word/document.xml"))
    rows = []
    for row in root.findall(f".//{H}tbl/{H}tr"):
        rows.append(["".join(z.text or "" for z in c.iter(H + "t")) for c in row.findall(H + "tc")])
    return rows


def xlsx_rows(raw):
    wb = load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
    return list(wb.active.values)


def soft_field(raw, title):
    return [v.strip() for v in re.findall(r"^!Series_" + re.escape(title) + " = (.*)$", raw.decode("utf-8"), re.M)]


def r(x, k=9):
    return round(float(x), k)


def png_lods(raw):
    rgb = np.array(Image.open(io.BytesIO(raw)).convert("RGB"), dtype=np.int16)
    assert tuple(rgb.shape[:2]) == (435, 787)
    # Horizontal zero line and 1.2 axis tick, manually located on cited archived figure.
    y_zero, y_top = 246.5, 4.0
    R, G, B = rgb.transpose(2, 0, 1)
    keep = (R < 80) & (G >= 33) & (G - R > 17) & (G - B > 10)
    keep[:, :87] = False
    keep[245:, :] = False
    regions, _ = ndimage.label(keep)
    blobs = []
    for lab, box in enumerate(ndimage.find_objects(regions), 1):
        area = np.flatnonzero(regions[box] == lab)
        if len(area) < 3:
            continue
        y, x = np.nonzero(regions[box] == lab)
        blobs.append((box[1].start + np.mean(x), box[0].start + np.mean(y)))
    assert len(blobs) == 19
    out = {}
    for c, (x, y) in zip(TCGA_ORDER, sorted(blobs), strict=True):
        out[c] = (r(x, 4), r(y, 4), 1.2 * (y_zero - y) / (y_zero - y_top))
    return out


def exact_sign_model(clusters, tc):
    out = []
    for row, (m, obs_t, obs_f, _share, pv) in enumerate(clusters, 4):
        ids = set(m.split("|"))
        mult, ts, fs = [1.0], 0, 0
        for d in tc.values():
            z = Counter(d[a] for a in ids & d.keys())
            k = sum(z.values())
            if k < max(2, (len(ids) + 1) // 2):
                continue
            same = max(z.values()) == k
            ts += int(same)
            fs += int(not same)
            N = len(d)
            up = sum(i == "UP" for i in d.values())
            px = sum(math.comb(n, k) for n in (up, N - up) if n >= k) / math.comb(N, k)
            mult = [a + b for a, b in zip([f*(1-px) for f in mult]+[0.], [0.]+[f*px for f in mult])]
        inc = sum(mult[ts:])
        strict = sum(mult[ts+1:])
        out.append({"sheet_row": row, "published_T_F": [obs_t, obs_f], "rerun_T_F": [ts, fs],
                    "published_p": pv, "fixed_conditional_p_ge": r(inc, 12),
                    "fixed_conditional_p_gt": r(strict, 12)})
    return out


def fingerprints(expr):
    # Compare original+mapped probe IDs and all six serialized stats, plus direction.
    # Partial overlap deliberately demands a substantial informative block.
    complete, mirrored, info = {}, {}, defaultdict(list)
    keys = ["miRNA_ID", "miRBaseID"] + NUMERIC + ["Status"]
    for exp, rows in expr.items():
        vals = [tuple(z[k] for k in keys) for _, z in rows]
        complete[exp] = tuple(sorted(vals))
        def reverse(z):
            def sign(s): return s if s in ("0", "NA", "") else s[1:] if s.startswith("-") else "-" + s
            return (*z[:2], sign(z[2]), z[3], sign(z[4]), *z[5:-1], {"UP":"DOWN","DOWN":"UP"}[z[-1]])
        mirrored[exp] = tuple(sorted(reverse(z) for z in vals))
        for z in set(vals):
            if len(z[2]) > 3 and z[2] not in ("null", "0.0", "0.00"):
                info[z].append(exp)
    pair_hits = Counter(pair for keys in info.values() for pair in itertools.combinations(sorted(keys), 2))
    partial = [(a,b,n) for (a,b),n in sorted(pair_hits.items())
               if n >= 20 and n >= .8 * min(len(complete[a]),len(complete[b]))]
    groups = Counter(complete.values())
    first=complete["EXP00001"]
    injected=groups.copy(); injected[first]+=1
    return {"pair_denominator": math.comb(len(complete), 2),
            "full_duplicate_pairs": sum(math.comb(n,2) for n in groups.values()),
            "full_sign_reversal_pairs": sum(complete[a] == mirrored[b] for a,b in itertools.combinations(complete,2)),
            "partial_exact_at_least_20_features_80_percent": partial,
            "injected_duplicate_additional_pair_count": sum(math.comb(n,2) for n in injected.values()) - sum(math.comb(n,2) for n in groups.values()),
            "different_contrasts_negative": complete["EXP00001"] != complete["EXP00002"]}


def main():
    pa = argparse.ArgumentParser()
    pa.add_argument("--source-dir", type=Path)
    a = pa.parse_args()
    src = lambda n: get(n, a.source_dir)
    datasets = {z["SourceDataID"]: z for z in clean_tsv(src("datasets.tsv"))}
    ex = {z["ExperimentID"]: z for z in clean_tsv(src("experiments.tsv"))}
    val = clean_tsv(src("validations.tsv"), strict=False)
    expr = defaultdict(list)
    for line, z in enumerate(clean_tsv(src("MiRExpAll.tsv")), 2):
        expr[z["ExperimentID"]].append((line,z))
    assert set(expr) == set(ex)
    s2 = {z[0]: [i,*z[1:]] for i,z in enumerate(docx_rows(src("mmc4.docx")),1) if z}
    s4 = xlsx_rows(src("mmc6.xlsx"))[3:]
    s5 = xlsx_rows(src("mmc7.xlsx"))[3:]
    pub = ET.fromstring(src("article.xml"))
    notice = ET.fromstring(src("correction.xml"))
    correction = " ".join(" ".join(n.itertext()) for n in notice.findall("./body/p"))
    text = " ".join(pub.itertext())
    assert "688 clustered miRNAs and 900 non-clustered miRNAs" in text and "(688/2588)" in text
    assert "author affiliation listings" in correction
    clustered = {k for _, s in s4 for k in s.split("|")}
    tc = {}
    tc_ids = {}
    for id_, z in ex.items():
        source = z["SourceDataID"]
        if source.startswith("TCGA_") and z["ExperimentalDesign"] == "cancer vs normal":
            d = defaultdict(set)
            for _, v in expr[id_]:
                d[v["miRBaseID"]].add(v["Status"])
            assert all(len(s) == 1 for s in d.values())
            tc[source[5:]] = {k:next(iter(s)) for k,s in d.items()}
            tc_ids[source[5:]] = id_
    assert set(tc) == set(TCGA_ORDER)
    pix = png_lods(src("gr4.jpg"))
    lod, err = [], [[],[]]
    for c in TCGA_ORDER:
        d = tc[c]
        N = len(d)
        K = len(clustered)
        n = len(clustered & d.keys())
        l1588, l2588 = [math.log2((n/N)/(K/B)) for B in (1588,2588)]
        x,y,v = pix[c]
        lod.append({"cancer":c, "experiment":tc_ids[c], "cluster_member_DEMs":n, "total_DEMs":N,
                    "printed_baseline_1588":r(l1588), "restated_baseline_2588":r(l2588),
                    "figure_xy": [x,y], "figure_lod":r(v),
                    "diagnostic_hypergeom_one_sided_2588":r(hypergeom.sf(n-1,2588,K,N),12)})
        err[0].append(abs(v-l1588)); err[1].append(abs(v-l2588))
    means = [float(np.mean([z[k] for z in lod])) for k in ("printed_baseline_1588","restated_baseline_2588")]
    s5_exact = exact_sign_model(s5,tc)
    s5_max = [(i,m,p) for i,(m,t,f,a,p) in enumerate(s5,4) if f==0]
    s5_dups = Counter(tuple(z) for z in s5)
    uterus = {k:z for k,z in ex.items() if z["CancerType"]=="uterus cancer" and z["ExperimentalDesign"]=="cancer vs normal"}
    udp = {}
    for k,z in uterus.items():
        ids = Counter(v["miRBaseID"] for _,v in expr[k] if v["miRBaseID"] not in ("", "NA"))
        udp[k] = set(ids)
    b = udp["EXP00030"] | udp["EXP00588"]
    other = udp["EXP00023"]
    uterus_meta = {}
    g5244 = geo_matrix(src("GSE5244.matrix.gz"))
    g1599 = geo_matrix(src("GSE159959.matrix.gz"))
    uterus_meta["GSE5244_ch1_matched_myometrium"] = sum("myometrium" in x.lower() for x in g5244["!Sample_source_name_ch1"][0])
    uterus_meta["GSE5244_ch2_leiomyoma"] = sum("leiomyomata" in x.lower() for x in g5244["!Sample_source_name_ch2"][0])
    tissue = [vv for vv in g1599["!Sample_characteristics_ch1"] if vv[0].startswith("tissue:")][0]
    uterus_meta["GSE159959_sample_title_uses_solitary_for_tumor"] = sum("solitary" in x.lower() for x in g1599["!Sample_title"][0])
    uterus_meta["GSE159959_structured_tissues"] = dict(Counter(tissue))
    uterus_meta["GSE159959_combinations_total"] = len(tissue)
    validation_uterus = [z for z in val if z["Cancer_Type"]=="uterus cancer" and z["Design"]=="cancer vs normal"]
    def displayed_mir(id_):
        return [{"experiment":k, "status":v["Status"], "fold":v["logFC"]}
                for k in uterus for _,v in expr[k] if v["miRBaseID"] == id_]
    fdr_gt = defaultdict(list)
    for k, rows in expr.items():
        for no, z in rows:
            if float(z["adjPvalue"]) >= .05:
                fdr_gt[k].append((no,z))
    index = {k:{v["SourceDataID"] for _,v in expr[k]} for k in ex}
    different = [k for k,z in ex.items() if index[k] != {z["SourceDataID"]}]
    apo = [k for k,o in ex.items() if dict(Counter(v["Status"] for _,v in expr[k])) !=
           {s:int(o["number"+s.title()]) for s in ("UP","DOWN") if int(o["number"+s.title()])}]
    badp = [(i,v) for rows in expr.values() for i,v in rows if not 0 <= float(v["Pvalue"]) <= 1]
    clean = [v for _,v in expr["EXP00248"] if v["logFC"]!="NA"]
    ts = np.asarray([abs(float(v["Tvalue"])) for v in clean])
    ps = np.asarray([float(v["Pvalue"]) for v in clean])
    # Use the 9-place decimal entries; short scientific notation is an independent rounding check.
    precision = np.array([v["Pvalue"].count(".") and "E" not in v["Pvalue"].upper() and
                          len(v["Pvalue"].split(".")[1]) >= 9 for v in clean], dtype=bool)
    def loss(df):
        return np.mean((np.log(2*student_t.sf(ts[precision],df))-np.log(ps[precision]))**2)
    df = minimize_scalar(loss,bounds=(16,100),method="bounded",options={"xatol":1e-10}).x
    geo, gp = geo_matrix(src("GSE41369.matrix.gz"), read_matrix=True)
    tiss = next(z for z in geo["!Sample_characteristics_ch1"] if z[0].startswith("tissue:"))
    case = np.array(["adenocarcinoma" in x.lower() for x in tiss])
    def fc(k, switch=False):
        v = np.log2(gp[k]+1)
        result = np.mean(v[case])-np.mean(v[~case])
        return r(-result if switch else result)
    p_rows = []
    for line,v in badp:
        k=v["miRNA_ID"]
        pv=2*student_t.sf(float(v["Pvalue"]),df)
        ranks = [clean_z for clean_z in clean if clean_z["adjPvalue"]==v["Bvalue"]]
        p_rows.append({"line_in_download_1_based":line, "dbDEMC_probe":k, "GEO_combined_probe":PROBES[k],
                       "serialized_fields":{n:v[n] for n in NUMERIC+["Status"]},
                       "two_sided_p_using_serialized_p_as_t":r(pv,12),
                       "GEO_log2p1_tumor_minus_normal":fc(PROBES[k]),
                       "negative_group_flip":fc(PROBES[k],True),
                       "nearby_other_probes_same_adjustment_candidate":len(ranks)})
    variants_distinct={}
    for id_ in ("EXP00433","EXP00787","EXP00788","EXP00704"):
        variants_distinct[id_]={"experiment_source":ex[id_]["SourceDataID"], "expression_source":sorted(index[id_]),
                               "expression_rows":len(expr[id_]),"case_n":int(ex[id_]["NumberOfCase"]),
                               "control_n":int(ex[id_]["NumberOfControl"]), "type":ex[id_]["CancerType"]}
    sra = soft_field(src("GSE125961.soft"),"relation")
    m36 = src("GSE93936.soft")
    m63 = src("GSE93963.soft")
    out = {
      "scope":{"download_datasets":len(datasets),"article_S2_rows":len(s2)-1,"experiments":len(ex),
               "expression_rows":sum(map(len,expr.values())),"sum_catalog_sample_counts":sum(int(a["NumberOfSamples"]) for a in datasets.values()),
               "official_correction_scope":"author affiliations"},
      "figure4":{"S4_cluster_rows":len(s4),"S4_unique_mature_members":len(clustered),
                 "LOD_change":r(math.log2(2588/1588)), "positive_by_published_vs_2588_baseline":[sum(z[k]>0 for z in lod) for k in ("printed_baseline_1588","restated_baseline_2588")],
                 "mean_LOD":list(map(r,means)), "geometric_mean_factor_2588":r(2**means[1]),
                 "max_abs_figure_deviation_published_vs_2588_baseline":[r(max(z)) for z in err],"19_points":lod},
      "S5":{"printed_rows":len(s5),"unique_membership_sets":len({frozenset(row[0].split("|")) for row in s5}),
            "same_complete_row_repeated":[{"members":z[0],"T":z[1],"F":z[2],"fraction":z[3],"p":z[4],"copies":n} for z,n in s5_dups.items() if n>1],
            "all_T_over_T_plus_F_match":all(abs(a-t/(t+f))<1e-10 for m,t,f,a,p in s5),
            "printed_p_under_point05":sum(p<.05 for m,t,f,a,p in s5),"maximal_T_fraction_rows":len(s5_max),
            "maximal_fraction_rows_above_rounded_plus_one_floor":sum(p>.0001 for i,m,p in s5_max),
            "maximum_p_among_fraction_1_rows":max(z[2] for z in s5_max),
            "literal_strict_p_for_all_fraction_1_rows":0,
            "fixed_membership_model_T_F_matches":sum(z["rerun_T_F"]==z["published_T_F"] for z in s5_exact),
            "conditional_model_rows":s5_exact},
      "uterus":{"three_experiments":{k:{"source":z["SourceDataID"],"case_n":int(z["NumberOfCase"]),
                                        "control_n":int(z["NumberOfControl"]),"case_label":z["SampleCase"],
                                        "directions":dict(Counter(v["Status"] for _,v in expr[k])),"mapped_ids":len(udp[k]),
                                        "article_S2":s2[z["SourceDataID"]][0]}
                                     for k,z in uterus.items()},
                "benign_direction_records":len(expr["EXP00030"])+len(expr["EXP00588"]),
                "mapped_total":len(b|other),"exclusive_to_the_two_leiomyoma_experiments":len(b-other),
                "show_two_leiomyoma_votes":displayed_mir("hsa-miR-100-5p"),
                "conflicting_example":displayed_mir("hsa-miR-200a-3p"),
                "low_throughput_validation_by_original_pubmed":dict(Counter(z["PubMed_ID"] for z in validation_uterus)),
                "original_GEO_counts":uterus_meta},
      "pancreas":{"overall_p_out_of_range_rows":len(badp),"experiment_rows":len(expr["EXP00248"]),"case_control": [int(case.sum()),int((~case).sum())],
                  "summary_UP_DOWN":[int(ex["EXP00248"]["numberUp"]),int(ex["EXP00248"]["numberDown"])],
                  "download_UP_DOWN":[sum(v["Status"]==j for _,v in expr["EXP00248"]) for j in ("UP","DOWN")],
                  "df_fitted_from_clean_digits":r(df,7),"n_clean_decay_fit":int(precision.sum()),
                  "clean_row_max_relative_P_deviation_at_fitted_df":r(max(abs(2*student_t.sf(ts,df)/ps-1))),
                  "combined_probes":p_rows},
      "download_gates":{"multiple_testing_limit": {k:{"source":ex[k]["SourceDataID"],"row_count":len(expr[k]),
                                                     "rows_with_q_ge_point05":len(rr),
                                                     "q_range": [min(float(v["adjPvalue"]) for _,v in rr),max(float(v["adjPvalue"]) for _,v in rr)],
                                                     "number_also_above_point05_raw_p":sum(float(v["Pvalue"])>=.05 for _,v in rr)}
                                                   for k,rr in sorted(fdr_gt.items())},
                        "experiment_summary_direction_counts_match":len(ex)-len(apo),
                        "minimum_case":min(int(z["NumberOfCase"]) for z in ex.values()),
                        "below_3_control": [i for i,z in ex.items() if int(z["NumberOfControl"])<3]},
      "lineages":{"exact_experiment_source_mismatches":len(different),"selected":variants_distinct,
                  "same_source_alias_control_GSE125961_has_SRP183064": any("SRP183064" in v for v in sra),
                  "GEO_mouse_source_title":soft_field(m36,"title")[0], "GEO_other_source_title":soft_field(m63,"title")[0],
                  "GEO_mouse_platform":soft_field(m36,"platform_id")[0],"GEO_other_platform":soft_field(m63,"platform_id")[0],
                  "S2_TGCT_samples":int(s2["TCGA_TGCT"][-1]),"S2_BLCA_samples":int(s2["TCGA_BLCA"][-1])},
      "screen":fingerprints(expr),
    }
    print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
