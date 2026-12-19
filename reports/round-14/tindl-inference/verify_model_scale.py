#!/usr/bin/env python3
"""Check TINDL source and reproduce a prediction-preserving change of latent Ward distances."""
import argparse, ast, hashlib, io, json, math
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile
import numpy as np

REV="1f66a502a616aaabeabd3cf6aa0cf325e7fbd995"
SRC="https://codeload.github.com/ddhostallero/tindl/zip/"+REV
SHA="e6a3bd075b891a9ea7efa760e8ed0bb1109809b581448799eeb5c12727a1d063"
ROOT="tindl-"+REV+"/"
def source(loc):
    if loc:b=loc.read_bytes()
    else:
        with urlopen(Request(SRC,headers={"User-Agent":"Academic reproducibility audit/1.0"}),timeout=30) as stream:
            b=stream.read(1_000_000)
    assert hashlib.sha256(b).hexdigest()==SHA
    repo=ZipFile(io.BytesIO(b))
    names=["model/model.py","train/main_train.py","train/trainer.py","utils/data_initializer.py","train/main_cv.py","main.py"]
    hashes={k:hashlib.sha256(repo.read(ROOT+k)).hexdigest() for k in names}
    code={k:repo.read(ROOT+k).decode() for k in names}
    for v in code.values():ast.parse(v)
    return code,hashes
def ln(t,f):
    exactly=[i for i,line in enumerate(t.splitlines(),1) if f in line]
    if len(exactly)!=1:raise ValueError((f,exactly))
    return exactly[0]
def network(code):
    t=code["model/model.py"]
    tr=code["train/trainer.py"]
    x=code["train/main_train.py"]
    init=code["utils/data_initializer.py"]
    cv=code["train/main_cv.py"]
    # Source includes the third ReLU layer, dropout inactive during eval, and a one-output linear layer.
    return {"third_hidden_linear":ln(t,"self.l3 = nn.Linear(256, 128)"),"third_hidden_relu":ln(t,"F.relu(self.l3(x))"),
            "dropout_layer":ln(t,"self.drp = nn.Dropout(0.5)"),"output_linear":ln(t,"self.l4 = nn.Linear(128, 1)"),
            "output_application":ln(t,"return self.l4(x)"),
            "prediction_model_eval":next(i for i,l in enumerate(tr.splitlines(),1) if i<41 and "self.model.eval()" in l),
            "all_rows_final_training":ln(x,"train_gdsc_expr = gdsc[genes]"),
            "dummy_validation_is_subset":ln(x,"val_gdsc = gdsc.loc[idx_val_gdsc]"),
            "dummy_validation_passed_to_trainer":ln(x,"trainer.train(train_loader, val_loader=val_loader"),
            "early_stop_condition_uses_validation_mse":ln(tr,"best_mse_count > 30 and best_mse_ratio"),
            "target_IC50_normalized_before_split":ln(init.split("def initialize_train_and_test",1)[0],"gdsc_dr = (gdsc_dr"),
            "CV_feature_normalization_fitted_using_fold_training_only":ln(cv,"ss.fit_transform(train_gdsc_expr)")}
def math_control():
    # Deterministic synthetic inputs, not original patient data or learned weights.
    def weights(n,m):return np.sin(np.arange(n*m,dtype=np.float64).reshape(n,m)*0.891+0.3)/math.sqrt(n)
    x=(np.cos(np.arange(48*9,dtype=np.float64).reshape(48,9)*.3149) +
       np.linspace(-1,1,48)[:,None]*np.linspace(0.1,1.7,9)[None,:])
    h1=np.maximum(0,x@weights(9,512)+np.linspace(.01,.04,512))
    h2=np.maximum(0,h1@weights(512,256)+np.linspace(.05,.11,256))
    w3=weights(256,128)
    b3=np.linspace(.03,.21,128)
    w4=weights(128,1)
    def ward(x):
        a,b=x[:21],x[21:]
        n,m=len(a),len(b)
        delta=(n*m/(n+m))*np.sum((a.mean(0)-b.mean(0))**2)
        def sse(c):return ((c-c.mean(0))**2).sum()
        assert math.isclose(delta,sse(x)-sse(a)-sse(b),rel_tol=1e-8,abs_tol=1e-15)
        return math.sqrt(2*delta),float(delta)
    y0=np.maximum(0,h2@w3+b3)@w4+0.32
    base=ward(np.maximum(0,h2@w3+b3))
    seq=[]
    for alpha in [1/16,1,16]:
        latent=np.maximum(0,h2@(alpha*w3)+alpha*b3)
        y=latent@(w4/alpha)+.32
        d,s=ward(latent)
        miss=float(np.max(np.abs(y-y0)))
        assert miss<=1e-13 and math.isclose(d/base[0],alpha,rel_tol=1e-8)
        seq.append({"hidden_scale":alpha,"max_absolute_prediction_difference":miss,
                   "Ward_linkage_distance":d,"distance_ratio":d/base[0],
                   "increase_in_sum_of_squared_errors_ratio":s/base[1]})
    return seq
def stopping_control(moving):
    best=math.inf
    count=0
    ratio=0.
    for epoch in range(1,61):
        val=1. if epoch==1 or not moving else 2.
        train=1.
        count+=1
        if best>val:
            best=val;count=0;ratio=val/train
        if count>30 and ratio < val/train:return epoch
    return 60
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--code-zip",type=Path)
    q=p.parse_args()
    code,h=source(q.code_zip)
    facts=network(code)
    print(json.dumps({"doi":"10.1016/j.gpb.2023.01.006","author_source_commit":REV,
        "author_zip":SRC,"author_zip_sha256":SHA,"archived_member_sha256":h,
        "archived_line_numbers":facts,
        "ward_proof":"For alpha>0, rescale W3,b3 by alpha and W4 inversely. ReLU positively homogeneous; dropout disabled at prediction. Ward linkage scales linearly and increase in SSE quadratically.",
        "synthetic_architecture_control":math_control(),
        "dummy_subset_monitor_synthetic_control":{
            "maximum_epoch":60,
            "non_improving_val_mse_with_ratio_increase_stops_at":stopping_control(True),
            "non_improving_val_mse_without_ratio_increase_stops_at":stopping_control(False),
            "control_only_not_published_run":True}},indent=2))
if __name__=="__main__":main()
