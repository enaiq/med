#!/usr/bin/env python3
"""Zhan et al., Journal of Computer Applications 2021, Table 3 WPBC: candidate source-order evaluation.
Apply the printed selected rule, not the authors' unknown train/test partition or F1 mapping."""
import argparse
import csv
import hashlib
import io
import json
from fractions import Fraction as F
from pathlib import Path
from urllib.request import Request, urlopen
import numpy as np

UCI="https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/wpbc.data"
ARTICLE="https://www.joca.cn/CN/article/downloadArticleFile.do?attachType=PDF&id=24923"
PDF_SHA="56682c824f1f110e067bc6bf25b68c646707a59a29c33889b854452e102c9f64"

def rule(z):
    """Zhan Table 3, page 2663; threshold 0 from section 3.2."""
    with np.errstate(over="ignore",invalid="raise"):
        return np.exp(z[:,2]*np.tan(np.exp(z[:,7]**2)))-np.tan(np.sin(z[:,14]))+np.exp(z[:,3])*np.tan(z[:,0])

def evaluate(x,y,mode=None):
    z=(x-np.min(x,axis=0))/(np.max(x,axis=0)-np.min(x,axis=0))
    if mode is not None:
        z[:,0]=mode
    s=rule(z)
    p=s>0
    t={"R_positive":int(np.sum(p&(y=="R"))),"R_nonpositive":int(np.sum(~p&(y=="R"))),
       "N_positive":int(np.sum(p&(y=="N"))),"N_nonpositive":int(np.sum(~p&(y=="N"))),
       "accuracy_if_class1_is_N":float(np.mean(p==(y=="N"))),
       "accuracy_if_class1_is_R":float(np.mean(p==(y=="R")))}
    return p,t

def run():
    ap=argparse.ArgumentParser()
    ap.add_argument("--source",type=Path,help="same frozen wpbc.data as the lineage script")
    ap.add_argument("--pdf",type=Path,help="optionally confirm the publisher PDF checksum")
    arg=ap.parse_args()
    if arg.pdf:
        assert hashlib.sha256(arg.pdf.read_bytes()).hexdigest()==PDF_SHA
    if arg.source:
        raw=arg.source.read_bytes()
    else:
        with urlopen(Request(UCI,headers={"User-Agent":"Mozilla/5.0"}),timeout=35) as f:
            raw=f.read()
    r=[a for a in csv.reader(io.StringIO(raw.decode("ascii"))) if a and "?" not in a]
    x=np.array([a[2:] for a in r],float)
    y=np.array([a[1] for a in r])
    pub,stats=evaluate(x,y)
    lo,lo_stats=evaluate(x,y,0)
    hi,hi_stats=evaluate(x,y,1)
    _,last=evaluate(np.column_stack((x[:,1:],x[:,0])),y)
    frac=F(8750,10000)
    h=F(1,20000)
    exact=lambda p:frac-h<=p<frac+h
    gaps={"pooled_count_over_194":[i for i in range(195) if exact(F(i,194))],
          "one_fold_count_n38_or_n39":{n:[i for i in range(n+1) if exact(F(i,n))] for n in (38,39)},
          "fold_macro_count_solutions":[[k,l,float((F(k,38)+F(l,39))/5)]
            for k in range(39) for l in range(157) if exact((F(k,38)+F(l,39))/5)]}
    print(json.dumps({
        "source_pdf":{"url":ARTICLE,"page_1_based":6,"printed_page":2663,"sha256":PDF_SHA},
        "UCI_wpbc":{"url":UCI,"sha256":hashlib.sha256(raw).hexdigest(),"complete_record_count":len(r)},
        "input_positions_used_in_published_function":[1,3,4,8,15],
        "input_field_if_literal_UCI_source_order":{"1":"Time","3":"mean texture","4":"mean perimeter",
                                                 "8":"mean concavity","15":"SE area"},
        "paper":{"testset_best_accuracy_percent":87.50,"testset_best_dimension_reduction_percent":84.85,
                 "experiments_per_scheme":10,"scheme_folds":5,"threshold_strict_greater_than":0},
        "reproduction":{"using_UCI_source_order_on_all_194_descriptive_not_OOF":stats,
                        "counterfactual_source_order_fix_normalized_F1_to_0":lo_stats,
                        "counterfactual_source_order_fix_normalized_F1_to_1":hi_stats,
                        "counterfactual_source_order_observed_vs_zero_sign_changes":int(np.sum(pub!=lo)),
                        "counterfactual_source_order_observed_vs_one_sign_changes":int(np.sum(pub!=hi)),
                        "alternative_column_order_time_last_all_194_descriptive_not_OOF":last},
        "integer_count_control_if_194_balanced_5_fold":gaps
    },indent=2))
if __name__=="__main__": run()
