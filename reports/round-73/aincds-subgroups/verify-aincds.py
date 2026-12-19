#!/usr/bin/env python3
"""Check subgroup test denominators from published AINCDS Tables 1, 2, 4, 5."""
import json
from math import exp, fsum, lgamma, log, log1p

SOURCES={
 'publisher':'https://doi.org/10.1016/j.isci.2025.114309',
 'official_fulltext':'https://pmc.ncbi.nlm.nih.gov/articles/PMC12874131/',
}
# Order: accuracy, sensitivity, specificity, PPV, NPV, F1 (each rounded to .001).
TASKS={
 'detection_SPH':((22,0),(1000,1000,1000,1000,1000,1000)),
 'detection_YYH':((26,6),(939,1000,714,929,1000,963)),
 'detection_TCCH':((115,141),(941,939,943,931,950,935)),
 'detection_TFAHSFMU':((200,152),(918,920,915,934,897,927)),
 'detection_pooled_external':((363,299),(931,937,923,937,923,937)),
 'grade_SPH':((4,15),(550,1000,438,308,1000,471)),
 'grade_YYH':((9,17),(714,700,722,583,812,636)),
 'grade_TCCH':((78,37),(689,805,432,759,500,781)),
 'grade_TFAHSFMU':((116,84),(802,967,467,787,875,868)),
}


def fractions(m):
    t,f,u,v=m
    return [(t+u,t+f+u+v),(t,t+f),(u,u+v),(t,t+v),(u,u+f),(2*t,2*t+f+v)]


def match(x,y,r):
    return y>0 and (2*r-1)*y<=2000*x<=(2*r+1)*y


def counts(den,num):
    if den==0:return ()
    return range(max(0,((2*num-1)*den+1999)//2000),min(den,((2*num+1)*den)//2000)+1)


def fit(p,n,r):
    for tp in counts(p,r[1]):
        for tn in counts(n,r[2]):
            a=(tp,p-tp,tn,n-tn)
            if all(match(x,y,z) for (x,y),z in zip(fractions(a),r)):
                yield a


def cp(k,n):
    def root(ids, increased):
        terms=[(j,lgamma(n+1)-lgamma(j+1)-lgamma(n-j+1)) for j in ids]
        l,h=0.0,1.0
        for _ in range(60):
            p=(l+h)/2
            if p in (0.0,1.0): break
            a,b=log(p),log1p(-p)
            f=fsum(exp(c+j*a+(n-j)*b) for j,c in terms)
            if (f<.025)==increased:l=p
            else:h=p
        return (l+h)/2
    return [root(range(k,n+1),True) if k else 0.0,
            root(range(k+1),False) if k<n else 1.0]


def main():
    out={}
    for name,((p,n),r) in TASKS.items():
        candidates=[]
        for delta in range(41):
            for P in range(max(1,p-delta),p+delta+1):
                dn=delta-abs(P-p)
                for N in {n+dn,n-dn}:
                    if N<=0:continue
                    candidates.extend((P,N,a) for a in fit(P,N,r))
            if candidates:break
        out[name]={'paper_table_2_positives_negatives':[p,n],'paper_performance_values_milli':r,
                   'same_denominator_solution':list(fit(p,n,r)), 'minimum_count_difference_L1':delta,
                   'nearest':[
                       {'denominators':[P,N], 'matrix_TP_FN_TN_FP':m,
                        'intervals_CP_for_first_five_metrics':[cp(x,y) for x,y in fractions(m)[:5]]}
                       for P,N,m in sorted(candidates)]}
    out['SPH_exact_CP_lower_by_number_of_all_successes']={n:.025**(1/n) for n in (1,22,23)}
    print(json.dumps({'sources':SOURCES,'checks':out},indent=2,sort_keys=True))
if __name__=='__main__': main()
