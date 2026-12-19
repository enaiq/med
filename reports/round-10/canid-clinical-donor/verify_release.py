#!/usr/bin/env python3
"""Read-only CanID packaged-version and internal preprocessing comparison.

Read two archive headers by HTTP Range and inspect scalers as pickle opcodes
without unpickling or running the authors' code. Never dump matrix values.
"""
import argparse
import ast
from collections import Counter
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import pickletools
from tarfile import TarInfo
from urllib.request import Request, urlopen
import zlib

CURRENT="6a468a5833fa74632e8b30b1ad6340f294255465"
OLD="d33f3e44973d8b857077524d9d200783574ac0a2"
RAW="https://raw.githubusercontent.com/chenlab-sj/CanID/"
PART="intermediate_files/HM_store/HM_train.tar.gz.part-aa"
PHENO="intermediate_files/HM_train_masked_pheno.txt"
SOURCES={
    "current_hm_matrix_header":("hm-current-head.bin", CURRENT,PART,
                                "a9e61583bd8b36a4aaf0204987f1c9e34895041fd5dd2c03e110e7ab3b34460f"),
    "prior_hm_matrix_header":("hm-archived-head.bin", OLD,PART,
                              "e22b0fe026ebd7833792f8979e1f2e3491f01248e1e6fc245da2d92f8a19eed6"),
    "current_hm_phenotype":("can-code/"+PHENO,CURRENT,PHENO,
                            "50ec04138b377a7e86fd698b7eaf4ef9772e4f890c531929f3ac159b6f624980"),
    "prior_hm_phenotype":("hm-archived-pheno.txt",OLD,PHENO,
                          "8a72193f3c65003a4c7d760d1fe44a2af367298a759620b70f782268141c32fa"),
    "current_st_phenotype":("can-code/intermediate_files/ST_train_masked_pheno.txt",
                            CURRENT,"intermediate_files/ST_train_masked_pheno.txt",
                            "3c079422bcd47995abf99b26a310a7d023974552a3eb2ba03314f57611bed56b"),
    "current_hm_scaler":("can-code/models/HM_train_CanID_pca85_scaler.sav",
                         CURRENT,"models/HM_train_CanID_pca85_scaler.sav",
                         "3d945d2966f07e3a137becbe69a515a8cf2c10731a6171b2eb3e2583e5e90f50"),
    "current_st_scaler":("can-code/models/ST_train_CanID_pca80_scaler.sav",
                         CURRENT,"models/ST_train_CanID_pca80_scaler.sav",
                         "2c90bec4f2c239bd5b325b5656c02007b49a09e566d7f06ab069ed99f32bc574"),
    "incoming_model_pipeline":("can-code/nextflow/make_prediction.nf",
                               CURRENT,"nextflow/make_prediction.nf",
                               "ac86dacb7a2996ecce22ae820141784ffc9854d9a20ef0c878671de1cb4f076e"),
    "training_pipeline":("can-code/nextflow/train_model.nf",CURRENT,"nextflow/train_model.nf",
                         "bbb8e331bc65d286840e163e7d0aa97f955fb287effb3126749afdfb195a151e"),
    "phenotype_preparation":("can-code/scripts/step2_batch_correction/prep_fSVA.py",
                             CURRENT,"scripts/step2_batch_correction/prep_fSVA.py",
                             "5ae13f3d749b91ce0c30587027b94df76168779595d2f57263555a396f23d027"),
    "fSVA_training":("can-code/scripts/step2_batch_correction/compute_train_sva.R",
                     CURRENT,"scripts/step2_batch_correction/compute_train_sva.R",
                     "59e15bfdece6a0aa3d417d79e7d04d44f5b54725322e43abd9f622c8da4ec224"),
    "nested_stacking":("can-code/scripts/step4_ensemble_training/train_all_stacking_cv3.py",
                       CURRENT,"scripts/step4_ensemble_training/train_all_stacking_cv3.py",
                       "ca4cc4bca8a4ce5a268e264f83b79755d5f9e840120d5e6fa176b9cf9c1c83ba"),
}

def inputs(local):
    files,prov={},{}
    for k,(rel,commit,name,expected) in SOURCES.items():
        url=RAW+commit+"/"+name
        params={"User-Agent":"Reproducibility audit/1.0"}
        rng="bytes=0-32767" if "_matrix_header" in k else None
        if rng:params["Range"]=rng
        if local:
            raw=(local/rel).read_bytes()
        else:
            with urlopen(Request(url,headers=params),timeout=45) as stream:
                if rng:
                    assert stream.status==206 and stream.headers["Content-Range"].startswith(
                        "bytes 0-32767/"), "Archive range request not honored"
                raw=stream.read(32768 if rng else 256*1024)
        check=sha256(raw).hexdigest()
        assert check==expected,f"{k} source bytes changed: {check}"
        files[k]=raw
        prov[k]={"URL":url,"sha256":check,"received":len(raw),"retrieved_range":rng}
    return files,prov

def header_size(raw):
    ad=zlib.decompressobj(31).decompress(raw,32768)
    member=TarInfo.frombuf(ad[:512],encoding="utf-8",errors="strict")
    assert member.isfile() and member.name=="HM_train_expression.txt"
    line,sep,_=ad[512:].partition(b"\n")
    assert sep and line.startswith(b"\t")
    names=line.split(b"\t")[1:]
    assert len(names)==len(set(names)) and all(x.startswith(b"HM_") for x in names)
    return {"member":member.name,"member_uncompressed_size":member.size,
            "expression_sample_columns":len(names)}

def pheno(raw):
    ws=csv.DictReader(io.StringIO(raw.decode()),delimiter="\t")
    assert ws.fieldnames==["","sample","outcome","batch","cancer"]
    batches=Counter()
    n=0
    for row in ws:
        assert int(row["sample"])>0 and row["outcome"]==row["cancer"]
        batches[row["cancer"]]+=1
        n+=1
    return {"row_count":n,"masked_label_counts":dict(sorted(batches.items()))}

def scaler(raw):
    ops=list(pickletools.genops(raw))
    assert ops[-1][0].name=="STOP"
    assert any(arg=="StandardScaler" for _,arg,_ in ops if isinstance(arg,str))
    i=next(i for i,(op,arg,_) in enumerate(ops) if arg=="n_samples_seen_")
    j=next(j for j in range(i+1,len(ops)) if ops[j][1]=="mean_")
    block=ops[i:j]
    assert "scalar" in [a for _,a,_ in block] and "i8" in [a for _,a,_ in block]
    assert "<" in [a for _,a,_ in block]
    numeric=[(arg,offset) for op,arg,offset in block if op.name=="SHORT_BINBYTES" and len(arg)==8]
    assert len(numeric)==1
    b,offset=numeric[0]
    return {"n_samples_seen_":int.from_bytes(b,"little",signed=True),
            "numpy_scalar_payload_hex":b.hex(),"payload_opcode_offset":offset,
            "deserialized":False}

def check(f):
    hnew=header_size(f["current_hm_matrix_header"]);hold=header_size(f["prior_hm_matrix_header"])
    pnew=pheno(f["current_hm_phenotype"]);pold=pheno(f["prior_hm_phenotype"])
    pst=pheno(f["current_st_phenotype"])
    hm=scaler(f["current_hm_scaler"]);st=scaler(f["current_st_scaler"])
    assert hnew["expression_sample_columns"]==pnew["row_count"]==1310
    assert hold["expression_sample_columns"]==pold["row_count"]==hm["n_samples_seen_"]==1313
    assert pst["row_count"]==st["n_samples_seen_"]==456
    diff={label:c-pnew["masked_label_counts"][label] for label,c in pold["masked_label_counts"].items()
          if c!=pnew["masked_label_counts"][label]}
    assert diff=={"HMGG":1,"HMR":1,"HMU":1}
    src=f["incoming_model_pipeline"].decode()
    for s in ("HM_train_expression.txt","HM_train_masked_pheno.txt","HM_train_CanID_pca85_scaler.sav",
              "step4_applyCanID(prefix_ch, basedir_ch, step3_applyPCA.out, canidmodel_ch, canidscalar_ch"):
        assert s in src
    train=f["training_pipeline"].decode().split("workflow {")[-1]
    steps=["step2a_prepBN(","step2b_trainBN(","step2c_applyBN(","step3a_trainPCA(","step3b_applyPCA(",
           "step4_trainCanID("]
    iii=[train.index(s) for s in steps];assert iii==sorted(iii)
    sv=f["fSVA_training"].decode()
    assert "model.matrix(~cancer" in sv and "sva(trainMatrix,trainMod,trainMod0)" in sv
    assert "pheno_df['cancer'] = pheno_df['outcome']" in f["phenotype_preparation"].decode()
    cls=f["nested_stacking"].decode()
    st_clf=[x for x in ast.walk(ast.parse(cls)) if isinstance(x,ast.Call)
            and isinstance(x.func,ast.Name) and x.func.id=="StackingClassifier"]
    assert len(st_clf)==1 and next(x.value.value for x in st_clf[0].keywords if x.arg=="cv")==3
    assert cls.index("scaler.fit(X_train)")<cls.index("clf.fit(X_train_std, y_train)")
    return {
        "current_hm_expression_tar_header":hnew,"prepublication_hm_expression_tar_header":hold,
        "current_hm_phenotype_rows":pnew["row_count"],"prepublication_hm_phenotype_rows":pold["row_count"],
        "current_hm_scaler_static_field":hm,"current_st_phenotype_rows":pst["row_count"],
        "current_st_scaler_static_field":st,
        "removed_count_by_masked_class_label":diff,
        "official_default_inference_binds_current_hm_expression_phenotype_and_old_fitted_scaler":True,
        "provided_custom_training_structural_checks":{
            "fSVA_training_on_whole_training_input_precedes_PCA_and_stacking_folds":True,
            "fSVA_design_uses_the_curated_label":True,
            "scaler_fit_before_stacking_folds":True,"stacker_integer_cv":3,
        }
    }

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--source-dir",type=Path)
    args=p.parse_args();f,prov=inputs(args.source_dir)
    print(json.dumps({"paper_doi":"10.1093/gpbjnl/qzaf122",
                     "source_provenance":prov,**check(f)},indent=2,ensure_ascii=False))
if __name__=="__main__":
    main()
