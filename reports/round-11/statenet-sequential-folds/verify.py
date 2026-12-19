#!/usr/bin/env python3
"""Static verification of StateNet's published fold-state wiring and a synthetic control."""
import argparse
import ast
from hashlib import sha256
import json
from pathlib import Path
from random import Random
from urllib.request import Request,urlopen

COMMIT="9a94474516a37055877e08e9f0d243fc50b2d26b"
ROOT="https://raw.githubusercontent.com/ZebinWen/Pan-cancer-Cell-Line/"+COMMIT+"/StateNet/"
FILES={
    "Train.py":"73d3ec213dec1fc26a9abfddd80ea07baeb0e43f5117dba72c2444e9095dce71",
    "data_loader.py":"540e4ca881be55d06a93bb3babb97024b1938b2d6a548ff098899d5f94d9438d",
    "StateNet.py":"27761fb58584884a8808d081f82e136d645d08184ec5db6e8a10d4cfa7559476",
    "Config.py":"41dc1ace5c75ea5e7df0af9c3865d0e0dd323f19256f6acd4dd59206518fc4be",
}

def source(local):
    f, provenance={}, {}
    for name,expected in FILES.items():
        url=ROOT+name
        if local:raw=(local/"state"/name).read_bytes()
        else:
            with urlopen(Request(url,headers={"User-Agent":"Reproducibility audit/1.0"}),timeout=40) as r:
                raw=r.read(128*1024)
        check=sha256(raw).hexdigest()
        assert check==expected
        f[name]=raw.decode()
        provenance[name]={"url":url,"sha256":check,"bytes":len(raw)}
    return f,provenance

def dotted(e):
    if isinstance(e,ast.Name):return e.id
    if isinstance(e,ast.Attribute):return dotted(e.value)+"."+e.attr
    return ""

def calls(tree, name):
    return [x for x in ast.walk(tree) if isinstance(x,ast.Call) and dotted(x.func)==name]

def assigned(tree,var):
    return [x for x in ast.walk(tree) if isinstance(x,ast.Assign) and any(isinstance(z,ast.Name) and z.id==var for z in x.targets)]

def synthetic_fold_exposure(n,nfold,seed):
    ids=list(range(n))
    Random(seed).shuffle(ids)
    folds=[set(ids[i*n//nfold:(i+1)*n//nfold]) for i in range(nfold)]
    all_rows=set(ids)
    seen=set()
    result=[]
    for idx,val in enumerate(folds,1):
        tr=all_rows-val
        assert not tr&val
        warm_seen=(seen|tr)&val
        result.append({"fold":idx,"validation":len(val),
                       "validation_seen_with_reused_model":len(warm_seen),
                       "validation_seen_under_fresh_model_anti_control":len(tr&val)})
        seen|=tr
    return result

def run(files):
    train=ast.parse(files["Train.py"])
    reader=ast.parse(files["data_loader.py"])
    net=ast.parse(files["StateNet.py"])
    fold=next(f for f in train.body if isinstance(f,ast.For) and calls(f.iter,"kf.split"))
    created=calls(train,"StateNet")
    optim=calls(train,"torch.optim.Adam")
    actual_train=calls(fold,"train")
    assert len(created)==len(optim)==len(actual_train)==1
    assert created[0].lineno<optim[0].lineno<fold.lineno
    assert [dotted(x) for x in actual_train[0].args[:4]]==["capsule_net","optimizer","train_loader","val_loader"]
    assert not assigned(fold,"capsule_net") and not assigned(fold,"optimizer")
    assert not (calls(fold,"capsule_net.load_state_dict") or calls(fold,"torch.optim.Adam"))
    trainfun=next(x for x in train.body if isinstance(x,ast.FunctionDef) and x.name=="train")
    assert calls(trainfun,"optimizer.step") and not calls(trainfun,"StateNet")
    assert calls(fold,"optimizer.zero_grad")
    forward=next(x for x in ast.walk(net) if isinstance(x,ast.FunctionDef) and x.name=="forward")
    assert len(forward.args.args)>len(forward.args.defaults)+1
    call_no_arg=next(s for s in calls(fold,"capsule_net") if not s.args and not s.keywords)
    save=next(s for s in calls(fold,"torch.save") if s.args[0] is call_no_arg)
    n=assigned(reader,"subset_size")[0].value.value
    testing=assigned(reader,"testing")[0].value.value
    assert testing and n==1000
    one=calls(reader,"train_test_split")[0]
    testprop=next(k.value.value for k in one.keywords if k.arg=="test_size")
    nfold=assigned(train,"k_folds")[0].value.value
    assert nfold==5 and testprop==.1
    n_train=int(n*(1-testprop))
    results=[synthetic_fold_exposure(n_train,nfold,z) for z in (0,123,2026)]
    assert results[0]==results[1]==results[2]
    assert [r["validation_seen_with_reused_model"] for r in results[0]]==[0,180,180,180,180]
    return {
        "static_wiring_lines": {
            "model_instantiated": created[0].lineno, "optimizer_instantiated": optim[0].lineno,
            "fold_loop_entry": fold.lineno,"fold_calls_training_with_existing_objects":actual_train[0].lineno,
            "fold_zero_grad": max(calls(fold,"optimizer.zero_grad"),key=lambda x:x.lineno).lineno,
            "model_forward_signature":ast.unparse(forward.args),"model_forward_def":forward.lineno,
            "parameterless_model_call_for_save":save.lineno,
        },
        "submitted_default_testing_mode_subsample":n,"nominal_holdout_count":n-n_train,
        "nominal_fold_pool_count":n_train,"num_folds":nfold,
        "analytical_property":"For any distinct partition, every fold after the first is contained in the first training complement.",
        "validation_history_counterfactual_if_loop_continues":results[0],
        "synthetic_seed_invariance_checked":[0,123,2026],
        "secondary_execution_issue":"The parameterless call used for serialization needs the required forward argument and prevents continuation if execution reaches that line.",
    }

def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("--source-dir",type=Path)
    p=a.parse_args(); f, provenance=source(p.source_dir)
    print(json.dumps({"doi":"10.1093/gpbjnl/qzaf123","source_commit":COMMIT,"source_provenance":provenance,**run(f)},
                     ensure_ascii=False,indent=2))
if __name__=="__main__": main()
