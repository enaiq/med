#!/usr/bin/env python3
"""Enumerate public ROC aggregate completions and conditional DeLong/Wald CIs."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
import json
from math import isclose, sqrt
from pathlib import Path
from statistics import NormalDist, mean, variance

COLOURS = ("red", "orange", "yellow", "gray")
PCTS = (29, 28, 14, 71)
CONTROLS = 37
Z = NormalDist().inv_cdf(.975)
PRINTED = dict(zip(COLOURS, ((.41,.77),(.60,.85),(.61,.86),(.60,.81))))


def complete(vis, tol):
    """List all monotone three-group integer paths constrained by the fourth."""
    bounds = []
    for c,m in zip(COLOURS, PCTS):
        options = [None if v is None else
                   [a for a in range(m+1) if abs(a/m-v)<tol] for v in vis[c]]
        assert all(q is None or len(q)==1 for q in options)
        bounds.append([
            range(max([0]+[a[0] for a in options[:j+1] if a is not None]),
                  min([m]+[a[0] for a in options[j:] if a is not None])+1)
            for j in range(CONTROLS)])
    paths = [()]
    for j in range(CONTROLS):
        nxt = []
        for c in product(*(bounds[i][j] for i in range(3))):
            if sum(c) not in bounds[3][j]:
                continue
            for path in paths:
                if not path or all(a<=b for a,b in zip(path[-1],c)):
                    nxt.append(path+(c+(sum(c),),))
        assert nxt,j
        paths = nxt
    return paths


def placement_components(cumulative, p):
    n = len(cumulative)
    neg = [q/p for q in cumulative]
    q = [0, *cumulative, p]
    pos = [(n-j)/n for j in range(n+1) for _ in range(q[j+1]-q[j])]
    assert len(pos)==p and isclose(mean(pos),mean(neg),abs_tol=1e-15)
    return pos,neg


def delong_aggregate(cumulative, p):
    pos,neg = placement_components(cumulative,p)
    a = mean(neg)
    s = sqrt(variance(pos)/p+variance(neg)/len(neg))
    return a,s,(a-Z*s,a+Z*s)


def main():
    parser = ArgumentParser()
    parser.add_argument('base_results',nargs='?',type=Path,
                        default=Path(__file__).with_name('results.json'))
    args = parser.parse_args()
    b = args.base_results.read_bytes()
    assert sha256(b).hexdigest()=='dd7212aea0a7d811a5a4b92f74e92b8270c59dae7d4523eadb05fedc280226db'
    base = json.loads(b)
    assert base['DOI']=='10.1186/s40035-024-00451-8'
    assert base['published_ad_stage_sizes']['Perugia']==[37,14,28,29,108]
    d = base['figure_1d_perugia']
    assert d['tested_FPR_bins']==37 and d['lattice_TPR_tolerance']==.0065
    paths = complete(d['visible_TPR_by_FPR_position'],d['lattice_TPR_tolerance'])
    assert len(paths)==2
    out=[]
    swap_printed={**PRINTED,'red':PRINTED['yellow'],'yellow':PRINTED['red']}
    for path in paths:
        tab={}
        for j,(colour,m) in enumerate(zip(COLOURS,PCTS)):
            q=[row[j] for row in path]
            a,s,ci=delong_aggregate(q,m)
            rounded=tuple(round(x,2) for x in ci)
            assert rounded==swap_printed[colour]
            tab[colour]={
                'positive_n':m,'auc':round(a,9),'SE':round(s,9),
                'Wald95':tuple(round(x,9) for x in ci),
                'Wald95_2dp':rounded,'printed_same_colour':PRINTED[colour],
                'matches_own_legend':rounded==PRINTED[colour],
                'matches_interchanged_red_yellow_legend':rounded==swap_printed[colour],
            }
        out.append({'final_bin_aggregate_counts':path[-1],'curves':tab})
    # Direct win matrix: scores are rank positions, from a synthetic toy.
    q=(0,1,1,3)
    true_crossings=(1,3,3)
    pairs=[[int(j>=k) for j in range(4)] for k in true_crossings]
    rows,cols=map(lambda xs:[mean(x) for x in xs],(pairs,zip(*pairs)))
    assert (rows,cols)==placement_components(q,3)
    assert mean(rows)==5/12
    print(json.dumps({
        'DOI':base['DOI'],
        'panel':'Figure 1d Perugia',
        'required_conditions':[
            'ordinary empirical ROC staircase', 'same 37 controls and order across the four curves',
            'no tied scores between positive and negative observations',
            'candidate stage denominators from Table S2',
        ],
        'admissible_monotone_paths':len(paths),
        'paths':out,
        'synthetic_direct_pairwise_positive_control':{
            'auc':mean(rows),'rows_and_columns_identical_to_aggregated_placements':True,
        },
    },indent=2,sort_keys=True,allow_nan=False))


if __name__=='__main__':
    main()
