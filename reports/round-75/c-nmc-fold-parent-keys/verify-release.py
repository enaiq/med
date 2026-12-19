#!/usr/bin/env python3
"""Audit public C-NMC filename index. Downloads only ZIP central directory, not images."""
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
from urllib.request import Request,urlopen
import argparse,json,re,struct

URL="https://www.kaggle.com/api/v1/datasets/download/avk256/cnmc-leukemia?datasetVersionNumber=1"
START,END,TOTAL=625961262,627060849,627060850
HASH="f84fbe73a4dca6b49b3a4283765295c6fec7f83b30402fae2de34774c8ea39dc"
NAME=re.compile(r"^(fold_[012])/\1/(all|hem)/UID_([Hh]?\d+)_(\d+)_(\d+)_(all|hem)\.bmp$")

def acquire(local):
    n=END-START+1
    if local:
        b=Path(local).read_bytes()
    else:
        req=Request(URL, headers={"Range":f"bytes={START}-{END}","User-Agent":"Mozilla/5.0"})
        with urlopen(req,timeout=25) as f:
            assert f.status==206 and f.headers.get("Content-Range")==f"bytes {START}-{END}/{TOTAL}"
            b=f.read(n+1)
    assert len(b)==n and sha256(b).hexdigest()==HASH
    return b

def names(b):
    i=0
    while b[i:i+4]==b"PK\x01\x02":
        n,e,c=struct.unpack_from("<3H",b,i+28)
        yield b[i+46:i+46+n].decode("ascii")
        i+=46+n+e+c
    tail=struct.unpack_from("<4s4H2LH",b,i)
    assert tail==(b"PK\x05\x06",0,0,10661,10661,i,START,0)
    assert i+22==len(b)

def absent(pop,g,select):
    return 0 if g>pop-select else prod((pop-select-i)/(pop-i) for i in range(g))

def overlap_expect(group_sizes,n,train,test):
    return sum(1-absent(n,g,train)-absent(n,g,test)+absent(n,g,train+test)
               for g in group_sizes if g>=2)

def partition(weights,target):
    spans={0:(0,0)}
    for w in weights:
        next_spans=dict(spans)
        for s,(mi,ma) in spans.items():
            if s+w>target:continue
            lo,hi=next_spans.get(s+w,(len(weights),0))
            next_spans[s+w]=(min(lo,mi+1),max(hi,ma+1))
        spans=next_spans
    return spans.get(target)

def compute(b):
    cells=set()
    raw_donors=set()
    donors,parents,ct=defaultdict(Counter),defaultdict(Counter),defaultdict(Counter)
    lowercase=0
    for path in names(b):
        m=NAME.fullmatch(path)
        assert m is not None, "Unexpected relative path format"
        f,k,raw,im,c,label=m.groups()
        assert k==label and raw.upper().startswith("H")== (k=="hem")
        raw_donors.add(raw)
        lowercase+=raw.startswith("h")
        d=raw.upper()
        uid=(d,int(im),int(c))
        assert uid not in cells
        cells.add(uid)
        donors[f][d]+=1
        parents[f][uid[:2]]+=1
        ct[f][k]+=1
    dc,pc=Counter(),Counter()
    for f in donors:
        dc.update(donors[f]);pc.update(parents[f])
    assert len(cells)==10661 and len(dc)==73
    pairs={f"{a}:{b}":{"donors":len(donors[a].keys()&donors[b].keys()),
                       "parent_fields":len(parents[a].keys()&parents[b].keys())}
           for a,b in combinations(sorted(donors),2)}
    assert all(not any(x.values()) for x in pairs.values())
    n=len(cells)
    random_test_sizes={"HPAT_candidate_single_phase_I_2132_if_remaining_8529_train":2132,
                       "Symmetry_stated_3397_of_10661":3397}
    all_release_draws={
        k:{"test_images":s,"train_images":n-s,
           "expected_shared_donors_if_cell_uniform":round(overlap_expect(dc.values(),n,n-s,s),8),
           "expected_shared_parent_fields_if_cell_uniform":round(overlap_expect(pc.values(),n,n-s,s),8),
           "feasible_group_preserving_test_donor_min_max":partition(dc.values(),s)}
        for k,s in random_test_sizes.items()}
    aimic={}
    for hem in (False,True):
        classdonor=[v for d,v in dc.items() if d.startswith("H")==hem]
        classparent=[v for (d,_),v in pc.items() if d.startswith("H")==hem]
        pop=sum(classdonor)
        k="HEM" if hem else "ALL"
        aimic[k]={"source_images":pop,"balanced_sampled_keep":3389,
                  "hypothetical_train":2711,"hypothetical_validation":678,
                  "expected_shared_donors_if_class_uniform":round(overlap_expect(classdonor,pop,2711,678),8),
                  "expected_shared_parent_fields_if_class_uniform":round(overlap_expect(classparent,pop,2711,678),8)}
    return {
      "index":{"archive_bytes":TOTAL,"byte_range":[START,END],"bytes":len(b),"sha256":HASH},
      "matched_cells":n,"normalized_donors":len(dc),"parent_fields":len(pc),
      "min_max_donor_cell_count":[min(dc.values()),max(dc.values())],
      "min_max_parent_cell_count":[min(pc.values()),max(pc.values())],
      "raw_case_sensitive_prefix_count":len(raw_donors),"lowercase_h_cells":lowercase,
      "by_fold":{f:{"cells":sum(ct[f].values()),"all_cells":ct[f]["all"],"hem_cells":ct[f]["hem"],
                    "donors_all":sum(not d.startswith("H") for d in donors[f]),
                    "donors_hem":sum(d.startswith("H") for d in donors[f]),
                    "parent_fields":len(parents[f])} for f in sorted(donors)},
      "official_training_folds_pairwise":pairs,
      "hypothetical_cell_uniform_results_not_actual_paper_membership":all_release_draws,
      "AIMIC_hypothetical_balanced_groups_not_actual_paper_membership":aimic,
      "AIMIC_table_4": {"proposed":"92.77", "Prellberg":"89.88",
                        "Prellberg_phase_II_24_run_accuracy_mean":"87.96",
                        "Prellberg_phase_II_24_run_accuracy_max":"89.88",
                        "Prellberg_final_phase_III_weighted_F1":"88.91"}
    }

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--index",help="Use previously fetched byte range, never a full ZIP")
    print(json.dumps(compute(acquire(p.parse_args().index)),indent=2,sort_keys=True))
