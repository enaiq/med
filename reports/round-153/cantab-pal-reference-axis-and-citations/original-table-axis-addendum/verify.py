#!/usr/bin/env python3
"""Recompute the published Table 3 counts; no network access."""
from fractions import Fraction as F
from pathlib import Path
import json

d=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
m=d["table3"]
assert [sum(r) for r in m]==[22,17,19]
assert F(sum(m[i][i] for i in range(3)),58)==F(47,58)
for num, positive in enumerate(({2},{1,2})):
    tp=fn=tn=fp=0
    for i,r in enumerate(m):
        for j,n in enumerate(r):
            if i in positive:
                if j in positive: tp+=n
                else: fn+=n
            elif j in positive: fp+=n
            else: tn+=n
    a,b,c,e=d["aslam_tp_fn_tn_fp"][num]
    assert (tp,fn,tn,fp)==(a,e,c,b)
    sens,spec=F(tp,tp+fn),F(tn,tn+fp)
    ppv,npv=F(tp,tp+fp),F(tn,tn+fn)
    acc=F(tp+tn,58)
    assert round(float(acc),3)==d["aslam_auc"][num]
    print((tp,fn,tn,fp), *(str(x) for x in (sens,spec,ppv,npv)),
          f"accuracy={float(acc):.6f}", f"binary_auc={float((sens+spec)/2):.6f}")
healthy,mci,ad=d["table1_ranges"]
assert ad[0]<mci[1] and healthy[1]<ad[0]
upper=1-F(1,17*19)
print(f"aMCI versus AD same-score empirical upper bound={float(upper):.6f}")
