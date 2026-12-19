#!/usr/bin/env python3
"""UCI Wisconsin FNA records: source lineage, published phi, and endpoint sensitivity.
python -m pip install numpy scipy scikit-learn
No individual identifiers, measurements, folds or predictions are printed."""
import argparse, csv, hashlib, json, math
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from pathlib import Path
from urllib.request import Request, urlopen
import numpy as np
import scipy
from scipy.stats import ks_2samp, mannwhitneyu
import sklearn
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

BASE = "https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/"
STEMS = {"WDBC":"wdbc", "WPBC":"wpbc", "Original":"breast-cancer-wisconsin"}
NAMES = [s+"."+e for s in STEMS.values() for e in ("data","names")]

def fetch(name, folder):
    if folder is not None:
        return Path(folder, name).read_bytes()
    with urlopen(Request(BASE+name, headers={"User-Agent":"Mozilla/5.0 (public research reproducibility)"}), timeout=35) as f:
        return f.read()

def parse(raw):
    return [tuple(x.strip() for x in r) for r in csv.reader(raw.decode("ascii").splitlines()) if r]

def get_feat(rows, start):
    return [tuple(Decimal(x) for x in r[start:start+30]) for r in rows]

def named(labels, mask):
    return dict(sorted(Counter(label for label, keep in zip(labels,mask) if keep).items()))

def qstat(values):
    return {"n":int(len(values)), "mean":float(np.mean(values)), "sd_ddof1":float(np.std(values, ddof=1))}

def ks(a,b):
    r = ks_2samp(a,b,alternative="two-sided",method="exact")
    a2 = ks_2samp(a,b,alternative="two-sided",method="asymp")
    return {"D":float(r.statistic),"p_two_sided_exact":float(r.pvalue),
            "p_two_sided_scipy_asymp":float(a2.pvalue)}

def mw(a,b):
    r = mannwhitneyu(a,b,alternative="two-sided",method="asymptotic")
    return {"U_first_group":float(r.statistic),"p_two_sided_asymptotic":float(r.pvalue),
            "auc_first_group_gt_second":float(r.statistic/len(a)/len(b))}

def phi(features):
    return np.array([float(f[2])**2/(4*math.pi*float(f[3])) for f in features])

def float_matrix(raw):
    return np.array([[float(x) if x!="?" else float("nan") for x in r] for r in raw])

def run_cv(X,y):
    aucs, accs = [], []
    for seed in range(3301,3311):
        p = np.empty(len(y))
        cv = StratifiedKFold(n_splits=5,shuffle=True,random_state=seed)
        for itr,itest in cv.split(X,y):
            model = make_pipeline(SimpleImputer(strategy="median"),StandardScaler(),
                                  LogisticRegression(C=1,solver="liblinear",random_state=34721,max_iter=1000))
            model.fit(X[itr],y[itr])
            p[itest] = model.predict_proba(X[itest])[:,1]
        aucs.append(roc_auc_score(y,p)); accs.append(accuracy_score(y,p>=0.5))
    return {"mean_pooled_OOF_auc":float(np.mean(aucs)), "min_pooled_OOF_auc":float(np.min(aucs)),
            "max_pooled_OOF_auc":float(np.max(aucs)), "mean_pooled_OOF_accuracy_at_half":float(np.mean(accs)),
            "all_10_OOF_auc":aucs}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--source-dir",help="directory with six exact UCI .data and .names files")
    args=ap.parse_args()
    with ThreadPoolExecutor(max_workers=6) as pool:
        raw=dict(zip(NAMES,pool.map(lambda p:fetch(p,args.source_dir),NAMES)))
    w,p,o=[parse(raw[STEMS[k]+".data"]) for k in ("WDBC","WPBC","Original")]
    assert set(map(len,w))=={32} and set(map(len,p))=={35} and set(map(len,o))=={11}
    assert len(w)==len(set(r[0] for r in w)) and len(p)==len(set(r[0] for r in p))
    wi={r[0]:i for i,r in enumerate(w)}; pi={r[0]:i for i,r in enumerate(p)}
    wf,pf=get_feat(w,2),get_feat(p,3)
    assert len(set(wf))==len(wf) and len(set(pf))==len(pf)
    wfi={r:i for i,r in enumerate(wf)}
    shared=np.array([r[0] in wi for r in p])
    exact=np.array([r in wfi for r in pf])
    same=np.array([r[0] in wi and wf[wi[r[0]]]==f for r,f in zip(p,pf)])
    wl=np.array([r[1] for r in w]); pl=np.array([r[1] for r in p])
    unique_w_same_id={wi[p[i][0]] for i in np.flatnonzero(shared)}
    unique_w_exact={wfi[pf[i]] for i in np.flatnonzero(exact)}
    # Raw Decimal triple: mean perimeter, mean area, mean concavity as in AIP.
    w_ap={(f[2],f[3],f[6]) for f in wf}
    share_aip=np.array([(f[2],f[3],f[6]) in w_ap for f in pf])
    wphi,pphi=phi(wf),phi(pf)
    wbc,wmc=wphi[wl=="B"],wphi[wl=="M"]
    masks={"all":np.ones(len(p),bool),"remove_id_and_vector":~same,
           "remove_same_id":~shared,"remove_exact_vector":~exact,"remove_id_or_exact_vector":~(shared|exact)}
    projection={}
    for name,mask in masks.items():
        pn=pphi[mask&(pl=="N")]; pr=pphi[mask&(pl=="R")]
        projection[name]={"WPBC_N_phi":qstat(pn),"WPBC_R_phi":qstat(pr),
                          "WPBC_R_minus_N_mean":float(pr.mean()-pn.mean()),
                          "full_WDBC_M_vs_WPBC_R_ks_descriptive":ks(wmc,pr),
                          "full_WDBC_B_vs_WPBC_N_ks_descriptive":ks(wbc,pn),
                          "WPBC_N_vs_R_mannwhitney":mw(pn,pr)}
    # Equal-DP float for phi is sufficient downstream; Decimal was used for identity.
    tx=np.array([int(r[2]) for r in p]); y=(pl=="R").astype(int)
    baseline=float_matrix([r[3:] for r in p])
    n_miss=np.isnan(baseline).any(axis=1)
    records={}
    for h in (12,24,36,60):
        handles=(tx>=h)|((y==1)&(tx<=h))
        event=(y==1)&(tx<=h)
        records[str(h)]={"R_at_or_below_h":int(event.sum()),"R_at_h":int(((y==1)&(tx==h)).sum()),
                         "N_at_h":int(((y==0)&(tx==h)).sum()),
                         "N_censored_before_h":int((~handles).sum()),"known_beyond_or_event_free_through_h":int((handles&~event).sum())}
    labels24=(y==1)&(tx<=24)
    known24=(tx>=24)|labels24
    xdesign={"FNA_30":baseline[:,:30],"FNA_30_plus_clinical_2":baseline,
             "FNA_30_plus_clinical_2_plus_followup_time":np.column_stack((baseline,tx)),
             "followup_time_only":tx[:,None]}
    modelsets={}
    for key,mask,yy in [("as_recorded_status_198",np.ones(len(p),bool),y),
                        ("as_recorded_status_complete_case_194",~n_miss,y),
                        ("observed_label_at_24_months",known24,labels24.astype(int))]:
        my=yy[mask]; mt=tx[mask]
        modelsets[key]={"n_recurrence_positive":int(my.sum()),"n_negative":int((my==0).sum()),
                        "fixed_negative_followup_time_empirical_auc":float(roc_auc_score(my,-mt)),
                        "majority_accuracy":float(max(my.sum(),(my==0).sum())/len(my)),
                        "designs":{k:run_cv(xx[mask],my) for k,xx in xdesign.items()}}
    ocodes=Counter(r[0] for r in o)
    olabs={}
    for r in o:
        olabs.setdefault(r[0],set()).add(r[-1])
    out={"uci_sources":{k:{"url":BASE+k,"bytes":len(v),"sha256":hashlib.sha256(v).hexdigest()} for k,v in raw.items()},
         "source_dimensions":{"WDBC":{"columns":32,"class":dict(Counter(wl.tolist()))},
                              "WPBC":{"columns":35,"class":dict(Counter(pl.tolist())),
                                      "rows_missing_any_clinical_field":int(n_miss.sum())},
                              "Original":{"columns":11,"class_code":dict(Counter(r[-1] for r in o)),
                                          "distinct_case_codes":len(ocodes),"codes_with_multiple_rows":sum(n>1 for n in ocodes.values()),
                                          "codes_with_mixed_class":sum(len(v)>1 for v in olabs.values()),
                                          "missing_any":sum("?" in r for r in o),
                                          "intersections_by_case_code":{"WDBC":len(ocodes.keys()&wi.keys()),
                                                                        "WPBC":len(ocodes.keys()&pi.keys())}}},
         "linkage_WPBC_counts_by_outcome":{"same_id":named(pl,shared),"exact_vector":named(pl,exact),
                                          "same_id_and_vector":named(pl,same),"exact_vector_different_id":named(pl,exact&~same),
                                          "same_id_different_vector":named(pl,shared&~same),"same_id_or_exact":named(pl,shared|exact),
                                          "outside_id_or_exact":named(pl,~(shared|exact)),
                                          "exact_vector_matches_WDBC_labels":dict(Counter(wl[wfi[pf[i]]] for i in np.flatnonzero(exact))),
                                          "same_id_matches_WDBC_labels":dict(Counter(wl[wi[p[i][0]]] for i in np.flatnonzero(shared))),
                                          "same_id_different_vector_number_of_equal_features_histogram":dict(Counter(
                                              sum(a==b for a,b in zip(pf[i],wf[wi[p[i][0]]])) for i in np.flatnonzero(shared&~same))),
                                          "counterpart_WDBC_union_size":len(unique_w_same_id|unique_w_exact),
                                          "counterpart_WDBC_intersection_size":len(unique_w_same_id&unique_w_exact)},
         "AIP_eq3_reconstruction":{"WDBC_B_phi":qstat(wbc),"WDBC_M_phi":qstat(wmc),
                                     "WPBC_exact_AIP_three_source_features_in_WDBC_by_outcome":named(pl,share_aip),
                                     "filters":projection},
         "endpoint_audit":{"horizon_months":records,
                           "median_followup_by_as_recorded_status_months":{"R":float(np.median(tx[y==1])),"N":float(np.median(tx[y==0]))},
                           "versions":{"numpy":np.__version__,"scipy":scipy.__version__,"sklearn":sklearn.__version__},
                           "pooled_out_of_fold":modelsets}}
    print(json.dumps(out,sort_keys=True,indent=2,allow_nan=False))

if __name__=="__main__":
    main()
