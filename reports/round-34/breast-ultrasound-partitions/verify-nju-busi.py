#!/usr/bin/env python3
"""Audit Tang et al., Journal of Nanjing University 60(1) and public BUSI counts."""
import argparse,csv,re,io,zipfile,hashlib,json,math
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from fractions import Fraction as F
from pathlib import Path,PurePosixPath
from urllib.request import Request,urlopen
from lxml import html
from PIL import Image
J="https://jns.nju.edu.cn/CN/abstract/article/0469-5097/1592"
PDF="https://jns.nju.edu.cn/CN/article/downloadArticleFile.do?attachType=PDF&id=1592"
RAW="https://www.mathworks.com/supportfiles/image/data/Dataset_BUSI.zip"
ORIG="https://doi.org/10.1016/j.dib.2019.104863"
def get(u):
    with urlopen(Request(u,headers={"User-Agent":"Mozilla/5.0","Accept":"*/*","Referer":J}),timeout=60) as f:
        return f.read()
def sig(b,u): return {"url":u,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
def text(e):return " ".join(" ".join(e.itertext()).split())
def cells(t):return [[text(c) for c in row.xpath("./th|./td")] for row in t.xpath(".//tr") if row.xpath("./th|./td")]
def compat(n,t):
    f=F(t);lo=f-F(1,2000);hi=f+F(1,2000)
    return [k for k in range(n+1) if lo<=F(k,n)<hi]
def row_metrics(t,N):
    out=[]
    for row in t:
        if len(row)<4 or not all(re.fullmatch(r"0\.\d{3}",x) for x in row[-3:]):continue
        name=row[:-3][-1];auc,sens,spec=row[-3:]
        n_single=N if isinstance(N,int) else N[len(out)//5]
        possible=[p for p in range(1,n_single) if compat(p,sens) and compat(n_single-p,spec)]
        out.append({"model":name,"AUC":auc,"sensitivity":sens,"specificity":spec,"single_test_n":n_single,
                    "single_test_feasible_positive_counts":possible,
                    **({"sensitivity_integer_count_for_225_positives":compat(225,sens),
                        "specificity_integer_count_for_175_negatives":compat(175,spec)} if n_single==80 else {})})
    return out
def exact_group_summary(source):
    eq=defaultdict(list);dims=defaultdict(list);counts=Counter(); mask_counts=Counter()
    with zipfile.ZipFile(io.BytesIO(source)) as z:
        for n in z.namelist():
            p=PurePosixPath(n)
            if p.suffix.lower()!=".png":continue
            g=p.parts[-2]
            if "_mask" in p.stem.lower(): mask_counts[g]+=1;continue
            b=z.read(n); im=Image.open(io.BytesIO(b)).convert("RGB")
            eq[hashlib.sha256(b).hexdigest()].append(g)
            d=F(im.width),F(im.height)
            dims[hashlib.sha256((str(d)+":").encode()+im.tobytes()).hexdigest()].append(g)
            counts[g]+=1
    def groups(x):
        d=list(x.values()); share=[Counter(g) for g in d if len(g)>1]
        cross=[c for c in share if len(c)>1]
        return {"all_groups":len(d),"duplicate_groups":len(share),
                "duplicate_excess_images":sum(sum(r.values())-1 for r in share),
                "cross_label_groups":len(cross),"rows_in_cross_label_groups":sum(sum(v.values()) for v in cross),
                "cross_label_group_composition":sorted((dict(c) for c in cross),key=lambda r:tuple(sorted(r.items())))}
    return {"raw_folder_image_counts":dict(counts),"raw_folder_mask_counts":dict(mask_counts),
            "byte_exact":groups(eq),"decoded_RGB_natural_dimensions_exact":groups(dims)}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--busi-zip",type=Path)
    arg=ap.parse_args()
    with ThreadPoolExecutor(3) as ex:
        art=ex.submit(get,J); pdf=ex.submit(get,PDF)
        z=ex.submit(get,RAW) if arg.busi_zip is None else ex.submit(arg.busi_zip.read_bytes)
        h=art.result();pb=pdf.result();raw=z.result()
    dom=html.fromstring(h)
    tbl=[[text(t), cells(t)] for t in dom.xpath("//table")]
    tab1=next(d for x,d in tbl if "病人数" in x and "微调数据集" in x)
    tab2=next(d for x,d in tbl if "DenseNet121" in x and "DenseNet161" in x and "Sensitivity" in x)
    tab3=next(d for x,d in tbl if "MoCo" in x and "SwAV" in x and "Specificity" in x and "BYOL" in x)
    tab4=next(d for x,d in tbl if "小数据集" in x and "64个训练" in x and "Specificity" in x)
    rows={"table2":row_metrics(tab2,80),"table3":row_metrics(tab3,80),"table4":row_metrics(tab4,[16,24,35,38])}
    assert [len(t) for t in rows.values()]==[16,5,20]
    announced_N=400; sizes=[80,120,175,190]; dup=sum(sizes)-announced_N
    n_people_in_each_role=66;k=5
    options=[]
    for n_case in range(n_people_in_each_role,2*n_people_in_each_role+1):
        # A patient seen in 1 test fold appears in 4 training folds;
        # a patient seen in >=2 test folds appears in all five training folds.
        u=k*n_case-n_people_in_each_role*k
        if 0<=u<=n_case and u+2*(n_case-u)<=k*n_people_in_each_role<=u+k*(n_case-u):
            options.append({"total_patients":n_case,"patients_wholly_in_only_one_test_fold":u,
                            "intersection_in_each_train_test":2*n_people_in_each_role-n_case})
    out={"sources":{"article_html":sig(h,J),"article_pdf":sig(pb,PDF),"dataset_mirror_archive":sig(raw,RAW),
                    "dataset_original_paper":ORIG},
         "article_correct_source_role":"BUSI of Cairo cited in literature review; main Tang et al. SYU test is another dataset",
         "source_Busi_three_classes_as_described_in_NJU":{"benign":210,"malignant":437,"normal":133},
         "BUSI_original_folder_recount":exact_group_summary(raw),
         "table_1_exact_transcription":tab1,
         "cv_patient_count_conditional_on_66_in_each_phase_of_all_five_folds":options,
         "three_different_metrics_displayed":rows,
         "equality_counts":{k:sum(r["sensitivity"]==r["specificity"] for r in x) for k,x in rows.items()},
         "small_sets_cardinality":{"master_images":announced_N,"sizes":sizes,"sum_memberships":sum(sizes),
                                   "minimum_excess_memberships":dup,
                                   "minimum_distinct_repeated_images":math.ceil(dup/(len(sizes)-1)),
                                   "guaranteed_overlap_in_at_least_one_pair":math.ceil(dup/math.comb(len(sizes),2))},
         "dynamic_augmentation_control":{"target_frames":11805,"positive_draw_count":11805*16,"negative_draw_count":11805*111}}
    print(json.dumps(out,indent=2,ensure_ascii=False,sort_keys=True))
if __name__=="__main__": main()
