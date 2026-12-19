#!/usr/bin/env python3
"""Recalculate public Zhang et al. aggregate endpoints; emits no patient rows/keys."""
import argparse, hashlib, io, itertools, json, os, re, tarfile
from collections import Counter
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import fitz
import numpy as np
from openpyxl import load_workbook
from scipy.stats import chi2, chi2_contingency, fisher_exact, spearmanr

HERE = Path(__file__).resolve().parent


def get_sources(directory):
    sources = json.loads((HERE / "sources.json").read_text())["inputs"]
    files = {}
    for name, spec in sources.items():
        if directory:
            data = (directory / name).read_bytes()
        else:
            req = Request(spec["url"], headers={"User-Agent": "Publication aggregate audit/1.0"})
            with urlopen(req, timeout=65) as f:
                data = f.read()
        actual = hashlib.sha256(data).hexdigest()
        if actual != spec["sha256"]:
            raise ValueError(f"source byte mismatch {name}: {actual}")
        files[name] = data
    return files


def sheet(book, sheet_name, max_col, max_row=None):
    return list(book[sheet_name].iter_rows(min_row=1, max_row=max_row, max_col=max_col, values_only=True))


def tar_text(data, paths):
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as t:
        return [t.extractfile(path).read().decode() for path in paths]


def fl(x):
    return float(f"{float(x):.12g}")


def lr(times, event, groups):
    ls, g = np.unique(groups, return_inverse=True)
    k = len(ls)
    u, v = np.zeros(k), np.zeros((k, k))
    for t in np.unique(times[event]):
        n = np.bincount(g[times >= t], minlength=k)
        d = np.bincount(g[(times == t) & event], minlength=k)
        nd, dd = n.sum(), d.sum()
        p = n / nd
        u += d-dd*p
        if nd > 1:
            v += (dd*(nd-dd)/(nd-1))*(np.diag(p)-np.outer(p, p))
    Z = u[1:] @ np.linalg.solve(v[1:, 1:], u[1:])
    return {"n": len(g), "events": int(sum(event)), "df": k-1,
            "chi_square": fl(Z), "p": fl(chi2.sf(Z, k-1))}


def curve(times, event, g, group, when):
    t, e = times[g == group], event[g == group]
    return float(np.prod([1-np.count_nonzero((t == z) & e)/np.count_nonzero(t >= z)
                         for z in np.unique(t[e]) if z <= when]))


def pixels(pdf_bytes, tt, event, pathology, pf_times, pf_event):
    # S5a visually anchored axis positions in the PMC rendering at 1.7 points to pixels.
    # Sample only fixed-month horizontal plateaus before censoring/report all output as aggregate.
    with fitz.open(stream=pdf_bytes, filetype="pdf") as doc:
        p = doc[9].get_pixmap(matrix=fitz.Matrix(1.7, 1.7), colorspace=fitz.csRGB)
        a = np.frombuffer(p.samples, dtype=np.uint8).reshape(p.height, p.width, p.n)
    names = ("IntestinalType", "PancreatobiliaryType", "MixedType", "Duodenum")
    palette = {
        "IntestinalType": lambda r,g,b: (r-g>=6)&(g-b>=6)&(r-b>=15),
        "PancreatobiliaryType": lambda r,g,b: (g-r>=8)&(b-g>=5),
        "MixedType": lambda r,g,b: (r-g>=8)&(b-r>=3),
        "Duodenum": lambda r,g,b: (g-r>=9)&(g-b>=9),
    }
    checkpoints = ((60,162,names),(90,193,names),(126,228,names[:2]+names[3:]))
    comparisons, os_errors, pfs_errors = [], [], []
    for month, x, groups in checkpoints:
        r,g,b = np.moveaxis(a[130:205, x-1:x+2, :3].astype(int), -1, 0)
        for group in groups:
            mask = palette[group](r,g,b)
            yy = np.where(mask)[0] + 130
            assert len(yy)
            med = np.median(yy)
            y = (283.8-med)/(283.8-111.8)
            re_os = curve(tt, event, pathology, group, month)
            re_pfs = curve(pf_times, pf_event, pathology, group, month)
            comparisons.append({"month": month, "group": group, "S5a_read": fl(y),
                                "S1a_OS": fl(re_os), "S1a_PFS_control": fl(re_pfs)})
            os_errors.append(abs(y-re_os))
            pfs_errors.append(abs(y-re_pfs))
    return {"render_page_1based": 10, "pixel_anchors_and_public_km": comparisons,
            "mean_abs_OS": fl(np.mean(os_errors)), "max_abs_OS": fl(np.max(os_errors)),
            "mean_abs_PFS_negative_control": fl(np.mean(pfs_errors))}


def historical_scores(t, e):
    # exactRankTests::cscores.Surv uses integer rank defined as number of time <= t.
    n = len(t)
    ix = np.argsort(t, kind="stable")
    rank = np.searchsorted(t[ix], t, side="right")
    return e - np.cumsum((e/(n-rank+1))[ix])[rank-1]


def scan(t, event, x, pathology):
    n = len(x)
    vals = np.unique(x)
    membership = x <= vals[:, None]
    members = membership.sum(axis=1)
    # CRAN maxstat 0.7-25 cmaxstat: inclusive integer floor at each boundary.
    keep = (members >= max(1, int(.1*n)))&(members <= int(.9*n))
    H = membership[keep].astype(float)
    cut, m = vals[keep], members[keep]
    s = historical_scores(t, event)
    weight = m/n * s.sum()
    var = m*(n-m)/(n**2*(n-1))*(n*(s@s)-s.sum()**2)
    z = (H@s - weight)**2/var
    j = int(np.argmax(z))
    checked = lr(t, event, x<=cut[j])
    adj = lr(t, event, x<=np.median(x))
    fixed = H[j]
    reps, seed = 9999, 421013
    rng, rngs = np.random.default_rng(seed), np.random.default_rng(seed)
    groups = [np.flatnonzero(pathology==c) for c in np.unique(pathology)]
    exceed_max, exceed_fixed, exceed_stratified = 0,0,0
    for i in range(0, reps, 20):
        orders, orders_strat = [], []
        for _ in range(min(20, reps-i)):
            orders.append(rng.permutation(n))
            k = np.arange(n)
            for g in groups:
                k[g] = rngs.permutation(g)
            orders_strat.append(k)
        zz = (H[:,orders].transpose(1,0,2)@s-weight)**2/var
        zzs = (H[:,orders_strat].transpose(1,0,2)@s-weight)**2/var
        exceed_max += int(np.sum(zz.max(axis=1)>=z[j]-1e-12))
        exceed_fixed += int(np.sum(zz[:,j]>=z[j]-1e-12))
        exceed_stratified += int(np.sum(zzs.max(axis=1)>=z[j]-1e-12))
    # Independent ordinary log-rank scan; exact risk-set variance, not rank-score variance.
    et = np.unique(t[event])
    at_risk = (t[None,:]>=et[:,None]).astype(float)
    dn = ((t[None,:]==et[:,None]) & event).sum(axis=1)
    nt = at_risk.sum(axis=1)
    risk_fraction = H@(at_risk/nt[:,None]).T
    lrz = (H@event-risk_fraction@dn)**2/((risk_fraction*(1-risk_fraction))@
          np.where(nt>1,dn*(nt-dn)/np.maximum(1,nt-1),0))
    jj=int(np.argmax(lrz))
    return {"n": n, "distinct_values": len(vals), "candidate_splits": len(cut),
            "minimum_observed_group_size_scanned": int(m.min()), "maximum_low_group_size_scanned": int(m.max()),
            "chosen_cutoff": fl(cut[j]), "chosen_low_n": int(m[j]), "chosen_high_n": int(n-m[j]),
            "historical_statistic_M": fl(np.sqrt(z[j])), "historical_statistic_M_squared": fl(z[j]),
            "fixed_selected_threshold_logrank": checked, "fixed_median_logrank": adj,
            "ordinary_logrank_scan_max": {"low_n": int(m[jj]), "chi_square": fl(lrz[jj]),
                                         "p_if_fixed": fl(chi2.sf(lrz[jj],1))},
            "permutation": {"seed": seed, "n": reps, "exceedances_search": exceed_max,
                            "exceedances_threshold_fixed": exceed_fixed, "exceedances_search_stratified": exceed_stratified,
                            "p_search": fl((exceed_max+1)/(reps+1)), "p_threshold_fixed": fl((exceed_fixed+1)/(reps+1)),
                            "p_search_within_published_pathological_categories": fl((exceed_stratified+1)/(reps+1))}}


def run(directory):
    files = get_sources(directory)
    wb = {i:load_workbook(io.BytesIO(files[f"41421_2024_742_MOESM{i}_ESM.xlsx"]),
                         read_only=True,data_only=True) for i in [1,2,4,5]}
    a = sheet(wb[1],"Supplenebtary Table 1a",20)
    cols = a[0]
    keys = [r[0] for r in a[1:]]
    assert len(keys)==len(set(keys))==198
    lookup = {r[0]:r for r in a[1:]}
    def col(n):
        return np.array([r[cols.index(n)] for r in a[1:]])
    g = col("PathologySubtype")
    proteo = col("Proteomic Cluster")
    icode = {"Macrophage infitration":"M1", "CD4 cell infitration":"M2", "DC cell infitration":"M3"}
    im = np.array([icode[z] for z in col("Immune Cluster")])
    t,e,t2,e2 = col("OS TIME"),col("OS STATUS")=="deceased",col("PFS TIME"),col("PFS STATUS")=="deceased"
    assert np.isfinite(t).all() and np.isfinite(t2).all()
    assert set(col("OS STATUS"))==set(col("PFS STATUS"))=={"deceased","living"}
    completed = e|e2
    combined_t = np.minimum(t,t2)
    assert np.array_equal(combined_t,t2)
    same_t = int(np.count_nonzero(t[e&~e2]==t2[e&~e2]))
    assert same_t==int(np.count_nonzero(e&~e2))==11
    masks = {"all_four": np.ones(len(g),dtype=bool), "ampac_only": g!="Duodenum",
             "intestinal_and_pancreatobiliary": np.isin(g,["IntestinalType","PancreatobiliaryType"])}
    survived = {}
    for name,m in masks.items():
        survived[name] = {z:lr(tt[m],ee[m],g[m]) for z,tt,ee in
            [("OS",t,e),("PFS_as_published",t2,e2),("PFS_with_death_added",combined_t,completed)]}
    pair = survived["intestinal_and_pancreatobiliary"]["OS"]["p"]
    for name,classes in [("proteomic",proteo),("immune",im)]:
        survived[name] = {"OS_global":lr(t,e,classes)}
        for a0,b0 in itertools.combinations(np.unique(classes),2):
            h = np.isin(classes,[a0,b0])
            survived[name][f"OS_{a0}_vs_{b0}"] = lr(t[h],e[h],classes[h])
        h = masks["ampac_only"]
        survived[name]["OS_global_ampac_only"] = lr(t[h],e[h],classes[h])
    def labels(w, name, row):
        records = dict(r for r in sheet(w,name,2,200)[row:] if r[0] is not None)
        return records
    l4 = labels(wb[4],"Supplenebtary Table 4a",1)
    l5 = labels(wb[5],"Supplementary Table 5b",2)
    independently_matched = {"S4a_keys":len(l4),"S4a_label_agrees":sum(l4[k] == lookup[k][14] for k in keys),
                            "S5b_keys":len(l5),"S5b_label_agrees":sum(l5[k] == lookup[k][15] for k in keys)}
    A = sheet(wb[5],"Supplementary Table 5a",199)
    B = sheet(wb[5],"Supplementary Table 5c",199)
    assert len(A[2][1:])==len(B[2][1:])==len(keys) and set(A[2][1:])==set(B[2][1:])==set(keys)
    scores = {r[0]:dict(zip(B[2][1:],r[1:])) for r in B[3:]}
    x = np.array([scores["ImmuneScore"][k] for k in keys])
    f = np.array([[scores[name][k] for k in keys] for name in ("StromalScore","ImmuneScore","ESTIMATEScore","TumorPurity")])
    wes,rna,rna_n = [col(label)!="NA" for label in ["Genome","RNA_T","RNA_N"]]
    xc = {r[0]:dict(zip(A[2][1:],r[1:])) for r in A[3:] if r[0]}
    assert len(xc)==64
    spearman = {}
    for field in ("Macrophages","aDC","Macrophages M2","Monocytes"):
        xi = np.array([xc[field][k] for k in keys])
        for label,mask in [("all",np.ones(len(keys),dtype=bool)),("with_tumor_RNA_key",rna)]:
            s,p = spearmanr(x[mask],xi[mask])
            spearman.setdefault(field,{})[label] = {"n":int(sum(mask)),"rho":fl(s),"p_t_approx":fl(p)}
    cox = sheet(wb[2],"Supplenebtary Table 2b",5)
    dl = next(r for r in cox[1:] if r[0]=="Del4q")
    cx = {"rows":len(cox)-1,"Del4q_beta":dl[1],"Del4q_HR_CI":dl[2],
          "Del4q_printed_wald_chisq":dl[3],"Del4q_printed_S2b_p":dl[4],
          "approx_p_from_displayed_rounded_chi_square":fl(chi2.sf(dl[3],1))}
    stat=col("Metastasis")
    hist2=["IntestinalType","PancreatobiliaryType"]
    tab=[[int(np.count_nonzero((g==label)&(stat==y))) for y in ("YES","NO")] for label in hist2]
    fp=fisher_exact(tab).pvalue
    yp=chi2_contingency(tab, correction=True).pvalue
    xml = ET.fromstring(files["article.xml"])
    caption = " ".join("".join(xml.find('.//fig[@id="Fig7"]/caption').itertext()).split())
    assert "p = 0.18" in caption and "p = 0.013" in caption
    assert len(re.findall("comparison of M2 and M3",caption,re.I))==2
    sr, = tar_text(files["survminer_0.2.4.tar.gz"], ["survminer/R/surv_cutpoint.R"])
    ms, = tar_text(files["maxstat_0.7-25.tar.gz"], ["maxstat/R/maxstat.test.R"])
    cs, ir = tar_text(files["exactRankTests_0.8-35.tar.gz"], ["exactRankTests/R/cscores.R","exactRankTests/src/irank.c"])
    assert re.search(r"minprop\s*=\s*0\.1",sr) and 'pmethod="none"' in sr
    assert "floor(N*minprop)" in ms and "floor(N*maxprop)" in ms and "cumsum(y)[m]" in ms
    assert "event/(N - rt + 1)" in cs and "less or equal" in ir
    return {
        "n":len(keys), "recorded_histology_n":dict(Counter(g)),
        "fig_labels_two_independent_tables_agree":independently_matched,
        "published_panels": {
            "S5a_four_group_OS":{"groups":[96,82,8,12],"p":.017},
            "S5b_four_group_PFS":{"groups":[96,82,8,12],"p":.012},
            "Fig4b_two_group_OS":{"groups":[96,82],"p":.035},
            "Fig6b_proteomic_OS":{"global":.012,"C-AD_vs_C-CC":.046,"C-AD_vs_C-FAM":.0077,"C-CC_vs_C-FAM":.32},
            "Fig7c_immune_OS":{"global":.048,"M1_vs_M2":.16,"M1_vs_M3_figure_bracket":.18,"M2_vs_M3":.013,
                               "caption_label_for_p_0p18":"M2 vs M3"},
            "Fig7e_OS_by_immune_score":{"low_n":29,"high_n":169,"p":.04},
            "S5e_metastasis":{"group_n":[96,82],"yes_percent":[30.2,54.3],"p_label":"Fisher","p":.0025},
            "main_text_and_supplement_4q_survival":{"main_p":.019,"S3a_logrank_p":.035}},
        "logrank":survived, "two_group_OS_one_sided_if_prespecified":fl(pair/2),
        "S5a_same_trajectory_aggregate_raster":pixels(files["41421_2024_742_MOESM6_ESM.pdf"],t,e,g,t2,e2),
        "PFS_OS_status_coherence": {
            "status_cross_counts":{"both_events":int(np.count_nonzero(e&e2)),
                                   "PFS_only":int(np.count_nonzero(~e&e2)),
                                   "OS_only":int(np.count_nonzero(e&~e2)),
                                   "both_censored":int(np.count_nonzero(~e&~e2))},
            "OS_only_at_same_time_as_recorded_PFS":same_t,
            "PFS_never_later_than_OS":int(np.count_nonzero(t2<=t)),
            "with_both_events_PFS_earlier":int(np.count_nonzero(e&e2&(t2<t)))},
        "source_layers": {"same_198_keys_in_S5a_and_S5c_as_S1a":True,
            "numeric_immune_scores":int(np.sum(np.isfinite(x))),
            "WES":{label:int(np.count_nonzero((g==label)&wes)) for label in np.unique(g)},
            "tumor_RNA_keys":int(sum(rna)), "adjacent_RNA_keys":int(sum(rna_n)),
            "numeric_immune_scores_without_tumor_RNA_keys":int(np.sum(~rna&np.isfinite(x))),
            "estimate_check_max_abs_stromal_plus_immune_minus_total":fl(np.max(np.abs(f[0]+f[1]-f[2]))),
            "estimate_check_max_abs_cosine_residual":fl(np.max(np.abs(np.cos(.6049872018+.0001467884*f[2])-f[3]))),
            "Fig7f_S5a_vs_S5c_Spearman":spearman},
        "immune_score_scan":scan(t,e,x,g),
        "S5e_metastasis": {"row_by_histology_Yes_No":tab,
            "yes_percent":[fl(100*u/(u+v)) for u,v in tab], "two_sided_fisher":fl(fp),
            "yates_continuity_corrected_chi_square_p":fl(yp),
            "integers_that_round_to_54p3_percent_at_n82":[v for v in range(83) if round(100*v/82,1)==54.3]},
        "S2b_Cox":cx,
    }


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--source-dir",type=Path)
    args=parser.parse_args()
    print(json.dumps(run(args.source_dir),ensure_ascii=False,sort_keys=True,indent=2))
