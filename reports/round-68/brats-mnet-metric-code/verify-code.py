#!/usr/bin/env python3
"""Replay the released evaluation semantics on synthetic arrays, not patient data."""
import argparse
import ast
import hashlib
import json
import math
import re
import subprocess
import sys
import tarfile
import urllib.request
from pathlib import Path

BASE="https://raw.githubusercontent.com/CNU-MedAI-Lab/M-Net/cf77f1f39198c3f32645de4f90a3eb6e46d97044/"
SOURCES={
 "mnet.pdf":"https://openaccess.thecvf.com/content/ICCV2025/papers/Lu_M-Net_MRI_Brain_Tumor_Sequential_Segmentation_Network_via_Mesh-Cast_ICCV_2025_paper.pdf",
 "mnet-test.py":BASE+"M-Net_code/run/test_on_sequence.py",
 "mnet-cut-ordered.py":BASE+"M-Net_code/data_processing/cut_MICCAI_for_ordered.py",
 "mnet-metrics.py":BASE+"M-Net_code/utils/metrics.py",
 "mnet-env.txt":BASE+"environment.txt",
 "mnet-readme.md":BASE+"README.md",
 "hausdorff-0.2.6.tar.gz":"https://files.pythonhosted.org/packages/a8/a5/5c4671a43980809c154790a0ca227622e0f124c02cb1ba8be6633e2b5945/hausdorff-0.2.6.tar.gz",
}

def same_hd(X,Y):
    return max(max(min(math.dist(x,y) for y in B) for x in A) for A,B in ((X,Y),(Y,X)))

def hd95(X,Y):
    return max(sorted(min(math.dist(x,y) for y in B) for x in A)[math.ceil(.95*len(A))-1]
               for A,B in ((X,Y),(Y,X)))

def upstream_kernel_on_arrays(package, left, right):
    # The exact PyPI kernel with only its JIT decorator removed. The small
    # adapter supplies shape and row-indexing, which are its only array API.
    nod=next(x for x in ast.parse(package).body if isinstance(x,ast.FunctionDef) and x.name=="_hausdorff")
    nod.decorator_list=[]
    assert all(ast.unparse(x.func) in {"range","distance_function"}
               for x in ast.walk(nod) if isinstance(x,ast.Call))
    state={"np":type("NpInf",(),{"inf":math.inf})()}
    exec(compile(ast.Module(body=[nod],type_ignores=[]),"pypi_kernel_only.py","exec"),state)
    class Rows:
        def __init__(self, xs):
            self.xs=xs
            self.shape=(len(xs),len(xs[0]))
        def __getitem__(self, ix):
            a,b=ix
            return self.xs[a][b]
    return state["_hausdorff"](Rows(left),Rows(right),math.dist)

def examples(definitions,package):
    assert "distance_function(XA[i,:], XB[j,:])" in package
    assert "distance='euclidean'" in package
    assert "cmax = cmin" in package and "return cmax" in package
    a=[(10,x) for x in range(4,14)]
    b=[(40,x) for x in range(4,14)]
    def make(points):
        s=set(points)
        return [[float((i,j) in s) for j in range(64)] for i in range(64)]
    arows,brows=make(a),make(b)
    assert set(map(tuple,arows))==set(map(tuple,brows))
    real_r=upstream_kernel_on_arrays(package,arows,brows)
    real_p=upstream_kernel_on_arrays(package,a,b)
    assert real_r==same_hd(arows,brows) and real_p==same_hd(a,b)
    assert "smooth = 1e-5" in definitions
    assert "(2. * intersection + smooth)" in definitions
    eps=1e-5
    nonempty_dice=eps/(len(a)+len(b)+eps)
    return {
      "synthetic_single_pixel_high_bar_shift_px":30,
      "row_vectors_exact_Hausdorff":real_r,
      "foreground_coordinates_exact_Hausdorff":real_p,
      "foreground_coordinates_directed_HD95_max":hd95(a,b),
      "unsmoothed_Dice_nonoverlap":0,
      "one_missed_positive_slice_plus_100_empty_empty": {
        "code_smoothed_Dice_on_positive_slice":nonempty_dice,
        "slice_mean_code_Dice":(100+nonempty_dice)/101,
        "pooled_voxel_Dice":0}
    }

def parse_args_check(text):
    tree=ast.parse(text)
    nod=next(i for i in tree.body if isinstance(i,ast.FunctionDef) and i.name=="parse_args")
    # Replay only the published CLI parser, without importing or executing the model.
    assert all(ast.unparse(n.func) in {"argparse.ArgumentParser","parser.add_argument","parser.parse_args"}
              for n in ast.walk(nod) if isinstance(n,ast.Call))
    state={"argparse":argparse}
    code=ast.Module(body=[nod],type_ignores=[])
    exec(compile(code,filename="author_cli_only.py",mode="exec"),state)
    old=sys.argv
    try:
        sys.argv=["author_cli_only.py"]
        args=state["parse_args"]()
    finally:
        sys.argv=old
    assert "val_args = parse_args()" in text
    assert "if val_args.kernel != 0:" in text
    assert not hasattr(args,"kernel")
    try:
        _=args.kernel
    except AttributeError as e:
        error=f"{type(e).__name__}: {e}"
    else:
        raise AssertionError("Expected public parser/branch mismatch")
    calls=[n for n in ast.walk(tree) if isinstance(n,ast.Call)
           and isinstance(n.func,ast.Name) and n.func.id=="hausdorff_distance"]
    assert len(calls)==3 and all(len(x.args)==2 and not x.keywords for x in calls)
    for region in ("wt","tc","et"):
        assert f"{region}maskregion = tar_1[" in text
        assert f"{region}pbregion = out_1[" in text
    assert "cv2.erode(tcmaskregion, kernel, iterations=1)" in text
    assert "np.mean(wt_dices)" in text
    assert re.search(r"for j in range\(output\.shape\[0\]\):",text)
    return {"default_parser_fields":sorted(vars(args)),"first_processed_slice_reads_missing_attribute":error,
            "published_hausdorff_distance_call_arguments":[[ast.unparse(v) for v in q.args] for q in calls],
            "has_conditional_TC_reference_erosion_branch":True}

def counts(source, paper):
    assert paper.count("Hausdorff95")>=3 and "\\max _{S_A" in paper
    assert "ET, label 4" in paper
    assert "npmask == 3" in source and "npmask == 4" not in source
    for t in ("random.shuffle(pathhgg_list)","range(int(155/15))","[15*j:15*j+15"):
        assert t in source
    assert re.sub(r"\s+","",source).count("range(int(155/15))")==3
    x=re.search(r"Sequences Data\s+(11250)\s+(3750)\s+(3763)\s+Slices Data\s+(116250)\s+(38750)\s+(38905)",paper)
    assert x
    sq=list(map(int,x.groups()[:3])); sl=list(map(int,x.groups()[3:]))
    n=[p//155 for p in sl]; assert all(p%155==0 for p in sl) and sum(n)==1251
    return {"table1_2023_sequence_counts":sq,"table1_2023_slice_counts":sl,
            "implied_scan_counts_if_155_slices_each":n,
            "released_ordered_script_nonoverlapping_15_layer_blocks_per_scan":155//15,
            "code_blocks_if_same_input_volumes":[v*(155//15) for v in n],
            "article_ET_label":4,"public_2023_ordered_code_ET_label":3}

def main():
    pp=argparse.ArgumentParser()
    pp.add_argument("--input-dir",type=Path,default=Path("source-cache"))
    pp.add_argument("--download",action="store_true")
    a=pp.parse_args()
    ca=a.input_dir
    if a.download:
        ca.mkdir(parents=True,exist_ok=True)
        for name,url in SOURCES.items():
            q=urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0 (research reproducibility check)"})
            with urllib.request.urlopen(q,timeout=60) as rr:
                (ca/name).write_bytes(rr.read())
    sha={n:hashlib.sha256((ca/n).read_bytes()).hexdigest() for n in SOURCES}
    expected = json.loads(Path(__file__).with_name("audit-results.json").read_text())["source_sha256"]
    if sha != expected:
        raise SystemExit("Source checksums differ from the frozen reference.")
    assert sha["hausdorff-0.2.6.tar.gz"]=="513cfd76f8f1ba90c2be890a753a4fa110c5253deede727d76f5278e2df2db38"
    with tarfile.open(ca/"hausdorff-0.2.6.tar.gz","r:gz") as h:
        package=h.extractfile("hausdorff-0.2.6/hausdorff/hausdorff.py").read().decode()
    assert "hausdorff=0.2.6=pypi_0" in (ca/"mnet-env.txt").read_text()
    assert "computed slice-wise" in (ca/"mnet-readme.md").read_text()
    paper=subprocess.check_output(["pdftotext","-f","6","-l","8","-raw",str(ca/"mnet.pdf"),"-"],text=True)
    tests=parse_args_check((ca/"mnet-test.py").read_text())
    demos=examples((ca/"mnet-metrics.py").read_text(),package)
    quantities=counts((ca/"mnet-cut-ordered.py").read_text(),paper)
    print(json.dumps({"source_sha256":sha,"evaluation":tests,"synthetic_controls":demos,
                      "label_and_sequence_distribution":quantities},
                      indent=2,sort_keys=True))
if __name__=="__main__":
    main()
