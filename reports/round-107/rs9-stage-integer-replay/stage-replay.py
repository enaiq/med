#!/usr/bin/env python3
"""Integer replay of CMDE records, using the published stage rates and totals."""
from collections import deque
from itertools import product
import json

# Hundredth of a percentage point. Order: I, II, III, IV, unknown.
P = (5000, 6232, 6768, 8200, 5588)
N, TEST_POS = 680, 420
# Nie et al., Supplementary Figure S3A and Table S2, excluding dysplasia.
PAPER = ((175,89),(131,81),(254,171),(42,34),(48,29))

def candidates(printed,nmax):
    out=[]
    for n in range(1,nmax+1):
        k=(printed*n+5000)//10000
        if (2*printed-1)*n <= 20000*k < (2*printed+1)*n:
            out.append((n,k))
    return out

def possible_tables(rates,total,positive_total):
    a=[candidates(p,total) for p in rates]
    af=set(a[0])
    solutions=[]
    for tail in product(*a[1:]):
        head=(total-sum(n for n,k in tail),positive_total-sum(k for n,k in tail))
        if head in af:
            solutions.append((head,*tail))
    return a,solutions

def overlap(left,right,missing_flexible):
    """Max-flow with integer capacities, without identities or cohort reconstruction."""
    # Source=0; paper stage=1..5; review stage=6..10; sink=11.
    cap=[[0]*12 for _ in range(12)]
    for i,nn in enumerate(left):
        cap[0][1+i]=nn
    for j,nn in enumerate(right):
        cap[6+j][11]=nn
    for i in range(5):
        for j in range(5):
            if i==j or (missing_flexible and (i==4 or j==4)):
                cap[1+i][6+j]=sum(left)
    flow=0
    while True:
        prev=[-1]*12
        prev[0]=0
        queue=deque([0])
        while queue:
            x=queue.popleft()
            for y,w in enumerate(cap[x]):
                if w and prev[y]<0:
                    prev[y]=x
                    queue.append(y)
        if prev[11]<0:
            return flow
        path=[]
        y=11
        while y!=0:
            x=prev[y]
            path.append((x,y));y=x
        add=min(cap[x][y] for x,y in path)
        for x,y in path:
            cap[x][y]-=add
            cap[y][x]+=add
        flow+=add

def main():
    a,rs=possible_tables(P,N,TEST_POS)
    assert sum(n for n,k in PAPER)==650 and sum(k for n,k in PAPER)==404
    # Positive inverse control: generated rates from 1/2 and 2/3 with exact totals.
    assert ((2,1),(3,2)) in possible_tables((5000,6667),5,3)[1]
    # Negative inverse control: those rates cannot yield 4 positives at total 5.
    assert possible_tables((5000,6667),5,4)[1]==[]
    assert overlap([0,0,1,0,0],[0,0,0,0,1],False)==0
    assert overlap([0,0,1,0,0],[0,0,0,0,1],True)==1
    c=[]
    for r in rs:
        n1=[n for n,k in PAPER]
        n2=[n for n,k in r]
        sta=overlap(n1,n2,False)
        assert sta==sum(min(i,j) for i,j in zip(n1,n2))
        d={}
        for flexible in [False,True]:
            same_test=sum(overlap([(k,n-k)[i] for n,k in PAPER],[(k,n-k)[i] for n,k in r],flexible) for i in [0,1])
            same_stage=overlap(n1,n2,flexible)
            assert same_test<=same_stage
            d["unknown_can_be_recoded" if flexible else "fixed_every_stage_label"]={
                "stage_compatible_upper_bound":same_stage,
                "stage_and_binary_result_compatible_upper_bound":same_test}
        c.append(dict(regulatory_tables_n_pos=r,overlap_upper_bounds=d))
    assert len(c)==6
    b=sorted({r[2][0] for r in rs})
    assert b==[99,164,198]
    maxima={k:max(e["overlap_upper_bounds"][k]["stage_compatible_upper_bound"] for e in c) for k in c[0]["overlap_upper_bounds"]}
    assert maxima=={"fixed_every_stage_label":546,"unknown_can_be_recoded":650}
    print(json.dumps(dict(order=["I","II","III","IV","unknown"],regulatory_totals=[N,TEST_POS],
        printed_percent_as_hundredths=P,not_yet_joint_candidate_counts=list(map(len,a)),
        solutions=c,stage_III_possible_denominators=b,paper_stage_n_pos=PAPER,
        min_main_paper_stage_III_without_same_stage_in_any_candidate=PAPER[2][0]-max(b),
        maximum_across_solutions_for_all_case_overlap_given_condition=maxima,
        main_sources="../rs9-magis-regulatory-provenance/sources.json"),indent=2,sort_keys=True))

if __name__=="__main__":main()
