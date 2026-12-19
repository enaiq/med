import argparse, ast, hashlib, json, subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen
import numpy as np

PIN="3cd812c9b0092d8cd8ffab225c5742197152439b"
ROOT=f"https://raw.githubusercontent.com/xulouzhe/CAD-MENBI/{PIN}/"
SOURCES={
    "endo-nature.pdf":"https://www.nature.com/articles/s41597-026-07567-8_reference.pdf",
    "endo-fig-api.json":"https://api.figshare.com/v2/articles/32056260",
    "menbi-dataset.py":ROOT+"dataset.py","menbi-train.py":ROOT+"train.py",
    "menbi-test.py":ROOT+"test.py","menbi-test_3classes.py":ROOT+"test_3classes.py",
}
def get(x,p):
    if p:return (p/x).read_bytes()
    return urlopen(Request(SOURCES[x],headers={"User-Agent":"Mozilla/5.0"}),timeout=60).read()

def reorder(patient_sizes):
    n=sum(patient_sizes)
    original=list(range(n))
    reordered=[];off=0
    for s in patient_sizes:
        reordered.extend(reversed(original[off:off+s]));off+=s
    tests=np.array_split(np.random.RandomState(42).permutation(n),5)
    folds=[]
    for ii in tests:
        held={original[i] for i in ii}
        tr=set(original)-held
        folds.append({"test_size":len(ii),"same_order_shared_fit_patient_count":len(held&tr),
                      "reversed_within_class_order_shared_fit_patient_count":len({reordered[i] for i in ii}&tr)})
    return folds

def symbols(source):
    t=ast.parse(source)
    k=[n for n in ast.walk(t) if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=="KFold"]
    nk=[n for n in ast.walk(t) if isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute) and n.func.attr=="split"
        and isinstance(n.func.value,ast.Name) and n.func.value.id=="kf"]
    return {"kfold_lines":[n.lineno for n in k],"split_lines":[n.lineno for n in nk],
            "kfold_arguments":[{q.arg:ast.literal_eval(q.value) for q in n.keywords} for n in k]}

def main(path):
    with ThreadPoolExecutor(max_workers=6) as p:
        b=dict(zip(SOURCES,p.map(lambda n:get(n,path),SOURCES)))
    d={k:v.decode() for k,v in b.items() if k.endswith(".py")}
    tx=subprocess.check_output(["pdftotext","-layout","-","-"],input=b["endo-nature.pdf"]).decode()
    s=" ".join(tx.split())
    assert "nested cross-validation strategy" in s and "a five-fold inner loop was applied" in s
    assert "including our splits into training and test datasets" in s
    assert "for patient in os.listdir(year_path)" in d["menbi-dataset.py"] and "sorted(" not in d["menbi-dataset.py"]
    assert "base_dir = 'data'" in d["menbi-train.py"]
    assert sum(isinstance(n,ast.Name) and n.id=="sampler" for n in ast.walk(ast.parse(d["menbi-train.py"])))==1
    assert sum(isinstance(n,ast.Name) and n.id=="class_weights_tensor" for n in ast.walk(ast.parse(d["menbi-train.py"])))==1
    for k in ("menbi-test.py","menbi-test_3classes.py"):
        assert "base_dir = 'data_selected'" in d[k] and "fold_{fold}.pth" in d[k]
    sources=json.loads(b["endo-fig-api.json"])
    return {"source":{"code_commit":PIN,"objects":{k:{"bytes":len(v),"sha256":hashlib.sha256(v).hexdigest()} for k,v in b.items()}},
            "exact_figshare_release_metadata":{"version":sources["version"],"file_count":len(sources["files"]),
             "file_size":sources["files"][0]["size"]},
            "published_group_sizes":[167,125,146,430],
            "code_static_calls":{k:symbols(v) for k,v in d.items()},
            "synthetic_counterexample_only":reorder([167,125,146,430])}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source-dir",type=Path);a=p.parse_args()
    print(json.dumps(main(a.source_dir),ensure_ascii=False,indent=2,sort_keys=True))
