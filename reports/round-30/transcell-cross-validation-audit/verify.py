"""Audit TransCell's published metrics and fold boundaries.

Synthetic labels are independent of the synthetic feature matrix. Nothing in
this program trains a biological or clinical model or executes author scripts.
"""
from argparse import ArgumentParser
import ast, csv, io, json, re, urllib.parse, urllib.request, zipfile
from hashlib import sha256
from pathlib import Path
from statistics import mean

import numpy as np
from openpyxl import load_workbook
from scipy import stats
from sklearn.feature_selection import SelectFromModel
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score, roc_auc_score
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler

SOURCE = json.loads(Path(__file__).with_name("sources.json").read_text())


def load(k, args):
    v = SOURCE["frozen"][k]
    if args.source_dir:
        x = (args.source_dir / v["local_path"]).read_bytes()
    else:
        with urllib.request.urlopen(urllib.request.Request(v["url"],headers={"User-Agent":"scientific-audit/1.0"}),
                                    timeout=75) as f:
            x=f.read()
    if sha256(x).hexdigest()!=v["sha256"]:
        raise ValueError(f"Frozen source changed: {k}")
    return x


def calls(tree, name):
    return sorted([n for n in ast.walk(tree) if isinstance(n,ast.Call)
                   and (getattr(n.func,"attr",None)==name or getattr(n.func,"id",None)==name)],
                  key=lambda n:n.lineno)


def calls_for_methods(src):
    a=ast.parse(src)
    fs={n.name:n for n in a.body if isinstance(n,ast.FunctionDef)}
    # The global outcome is taken in the selector and included in .fit before any fold starts.
    features=fs["LOGISTIC_LASSO_FEATURE"]
    ylook = next(n for n in features.body if isinstance(n,ast.Assign) and
                 ast.unparse(n.value)=="mu_y[mu_name]")
    code_sel = next(n for n in calls(features,"fit") if ast.unparse(n.func)=="sel.fit")
    assert list(map(ast.unparse,code_sel.args)) == ["exp_xx","y"]
    assert calls(features,"SelectFromModel")
    d={}
    for f, needle in [("LOGISTIC_LASSO_FEATURE","lasso_X"),("LOGISTIC_ELASTIC_FEATURE","elastic_X"),
                      ("RF_FEATURE","rf_X")]:
        preparer = next(n for n in calls(a,f))
        fold = next(n for n in calls(a,"split") if list(map(ast.unparse,n.args))==[needle])
        assert preparer.lineno < fold.lineno
        assert preparer.args[0].id=="exp_x"
        d[f]=[preparer.lineno,fold.lineno]
    cv=calls(a,"KFold")[0]
    assert [ast.unparse(k) for k in cv.keywords]==["n_splits=5"]
    assert all(any(k.arg=="average" and ast.literal_eval(k.value)=="weighted" for k in n.keywords)
               for n in calls(a,"f1_score"))
    assert calls(a,"roc_curve")
    return {"global_outcome_line":ylook.lineno,"supervised_selector_fit_line":code_sel.lineno,
            "full_matrix_selector_call_then_fold_split_lines":d,
            "weighted_f1_lines":[n.lineno for n in calls(a,"f1_score")]}


def encoder_contract(src, *, retraining):
    a=ast.parse(src)
    f=next(n for n in a.body if isinstance(n,ast.FunctionDef) and n.name=="transfer_evaluate_model")
    loads=calls(a,"load_weights")
    assert ast.unparse(loads[0].func)=="loaded_model.load_weights" and loads[0].lineno<f.lineno
    assert "a = loaded_model.output" in src and "layer.trainable = True" in src
    assert "new_model = Model(loaded_model.input," in src
    folds=[n for n in calls(a,"transfer_evaluate_model") if n.lineno>f.lineno]
    assert len(folds)==1 and calls(a,"KFold")
    assert all([ast.unparse(k) for k in n.keywords]==["n_splits=5"] for n in calls(a,"KFold"))
    assert not calls(f,"set_weights") and not calls(f,"clone_model")
    ret={"checkpoint_load_lines":[x.lineno for x in loads],
         "fold_transfer_function_call_line":folds[0].lineno,
         "trained_with_same_captured_weights":retraining
         } if retraining else {"checkpoint_load_lines":[x.lineno for x in loads],
         "fold_transfer_function_call_line":folds[0].lineno,
         "trained_with_same_captured_weights":False}
    if retraining:
        fit=next(n for n in calls(f,"fit") if ast.unparse(n.func)=="new_model.fit")
        assert len(loads)==1 and any(k.arg=="validation_split" and ast.literal_eval(k.value)==.1 for k in fit.keywords)
        ret["supervised_fit_line"]=fit.lineno
    else:
        assert len(loads)==2 and ast.unparse(loads[1].func)=="new_model.load_weights"
        assert loads[1] in calls(f,"load_weights")
        assert not any(ast.unparse(n.func)=="new_model.fit" for n in calls(f,"fit"))
    return ret


def fold_fit_exposure(n):
    """KFold(shuffle=False), drop last 10% of training rows for validation as Keras does."""
    prior_fit=set()
    prior_labels=set()
    res=[]
    for tr,te in KFold(5).split(np.arange(n)):
        core=tr[:len(tr)*9//10]  # floor 90%
        res.append({"test_rows":len(te),
                    "test_rows_seen_in_earlier_outer_training_sets":len(set(te)&prior_labels),
                    "test_rows_seen_in_earlier_gradient_fit":len(set(te)&prior_fit)})
        prior_fit.update(core);prior_labels.update(tr)
    return {"example_n":n, "per_fold_in_run_order":res,
            "total_test_rows_seen_in_earlier_gradient_fit":sum(x["test_rows_seen_in_earlier_gradient_fit"] for x in res)}


def sheet(z,n):
    raw=io.BytesIO(z.read(f"Table S{n}.xlsx"))
    w=load_workbook(raw,read_only=True,data_only=True)
    rows=list(w.active.values)
    w.close()
    return rows


def stats_95(values):
    result=stats.t.interval(.95,len(values)-1,loc=mean(values),scale=stats.sem(values))
    return [round(float(x),12) for x in result]


def archives(inputs):
    z=zipfile.ZipFile(io.BytesIO(inputs["supp.zip"]))
    s8=sheet(z,8)
    names=["Logistic_LASSO","Scale up mutation prediction by Logistic_LASSO"]
    matches={}
    for prefix, label in zip(("mu_lasso20.csv","mu_lasso2000.csv"),names):
        recs=list(csv.DictReader(io.StringIO(inputs[prefix].decode())))
        assert len(recs)==len({next(iter(r.values())) for r in recs})
        printed=next(r for r in s8 if r[0] and " ".join(r[0].split())==label)
        reported={key:float(str(val).split()[0]) for key,val in zip(("AUC","F1"),printed[1:3])}
        d={}
        for key,col in [("AUC","AUC_avg"),("F1","F1_avg")]:
            v=[float(r[col]) for r in recs if r[col] and np.isfinite(float(r[col]))]
            p=float(mean(v))
            assert round(p,3)==reported[key]
            lim=stats_95(v)
            d[key]={"finite_gene_rows":len(v),"mean":p,"t_ci_across_gene_rows":lim,"printed":reported[key]}
        matches[prefix]=d
    S=sheet(z,12)
    assert "External validation" in S[0][0]
    recs=[dict(zip(S[1],r)) for r in S[2:]]
    rp=np.array([r["Spearman_r_avg"] for r in recs])
    pp=np.array([r["Spearman_r_P value_avg"] for r in recs])
    r2=np.array([r["r_square_avg"] for r in recs])
    ci=stats.norm.interval(.95,loc=rp.mean(),scale=stats.sem(rp))
    assert len(recs)==36 and round(rp.mean(),3)==.360 and [round(float(x),3) for x in ci]==[.281,.439]
    return {"table_s8_mutation":matches,
            "table_s12_external_positive_control":{
                "proteins":len(recs),"mean_spearman":float(rp.mean()),
                "95pct_normal_CI":[float(x) for x in ci],
                "spearman_uncorrected_p_lt_05":int((pp<.05).sum()),
                "negative_R2":int((r2<0).sum()),
                "uncorrected_p_lt_05_but_negative_R2":int(((pp<.05)&(r2<0)).sum())}}


def synthetic():
    rng=np.random.RandomState(4819)
    n,p=240,4000
    X=rng.standard_normal((n,p))
    y=np.repeat([0,1],[192,48]);rng.shuffle(y)
    folds=list(KFold(5).split(X))
    shared_scale=StandardScaler().fit(X).transform(X)
    def select(z,r):
        return SelectFromModel(LogisticRegression(C=1,penalty="l1",solver="liblinear",max_iter=500,
                                                 random_state=4819)).fit(z,r)
    a=select(shared_scale,y)
    altered=y.copy()
    te=folds[0][1]
    l=te[np.flatnonzero(y[te]==0)[0]];r=te[np.flatnonzero(y[te]==1)[0]]
    altered[l],altered[r]=altered[r],altered[l]
    b=select(shared_scale,altered)
    design={}
    for name in ("global_selection","only_training_labels","fully_nested"):
        out=[]
        for tr,te in folds:
            if name=="global_selection":
                z=a.transform(shared_scale)
            elif name=="only_training_labels":
                z=select(shared_scale[tr],y[tr]).transform(shared_scale)
            else:
                scaled=StandardScaler().fit(X[tr]).transform(X)
                z=select(scaled[tr],y[tr]).transform(scaled)
            f=LogisticRegression().fit(z[tr],y[tr])
            prob=f.predict_proba(z[te])[:,1];lab=f.predict(z[te])
            out.append([float(roc_auc_score(y[te],prob)),
                        float(f1_score(y[te],lab,average="weighted")),
                        float(f1_score(y[te],lab,average="macro")),z.shape[1]])
        design[name]={"by_fold_AUC_weightedF1_macroF1_selected_columns":out,
                      "mean_auc":float(mean(z[0] for z in out)),
                      "mean_weighted_f1":float(mean(z[1] for z in out)),
                      "mean_macro_f1":float(mean(z[2] for z in out))}
    return {"n_rows":n,"n_features":p,"n_positive":48,"seed":4819,
            "global_support_original_flipped_and_symmetric_difference":[int(a.get_support().sum()),
                int(b.get_support().sum()),int(np.count_nonzero(a.get_support()!=b.get_support()))],
            "designs":design}


def main():
    p=ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    args=p.parse_args()
    inputs={k:load(k,args) for k in SOURCE["frozen"]}
    output={"published_aggregate_fingerprints":archives(inputs),
            "mutation_baselines":{k:calls_for_methods(inputs[k].decode()) for k in ("mu20.py","mu2000.py")},
            "released_encoders":{k:encoder_contract(inputs[k].decode(),retraining=k!="external_gscore_direct.py")
                for k in inputs if k.startswith("enc_") or k=="external_gscore_direct.py"},
            "fold_gradient_exposure_example_not_patient_data":fold_fit_exposure(1210),
            "synthetic_independent_features_and_labels":synthetic()}
    print(json.dumps(output,ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
