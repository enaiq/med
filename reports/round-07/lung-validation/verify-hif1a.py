#!/usr/bin/env python3
"""Reproduce Fig. 4E/F's HIF1A cutpoint analyses from the two public human cohorts."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr


def read_data(spec, probe, time_field, event_field, event_value):
    u, size, digest=spec
    with urllib.request.urlopen(u,timeout=45) as h:
        b=h.read()
    assert len(b)==size and hashlib.sha256(b).hexdigest()==digest, u
    raw=gzip.decompress(b).decode()
    header, table=raw.split('!series_matrix_table_begin\n',1)
    md=[row[1:] for row in csv.reader(io.StringIO(header),delimiter='\t')
        if row and row[0]=='!Sample_characteristics_ch1']
    def values(field):
        row, = [r for r in md if all(t.startswith(field+': ') for t in r)]
        return [t.split(': ',1)[1] for t in row]
    line, = [l for l in table.splitlines() if l.startswith(f'"{probe}"\t')]
    x=np.array(next(csv.reader([line],delimiter='\t'))[1:],float)
    t=np.array(values(time_field),float)
    ev=np.array([o==event_value for o in values(event_field)],int)
    assert len(t)==len(ev)==len(x) and np.isfinite(t).all() and np.isfinite(x).all()
    return x,t,ev


def run(data, iters):
    x,t,e=data
    n=len(x)
    order=x.argsort(kind='stable')
    distinct=np.unique(t[e==1])
    risk=t[:,None]>=distinct[None,:]
    fail=(t[:,None]==distinct[None,:])&(e[:,None]==1)
    R=risk.sum(axis=0)
    D=fail.sum(axis=0)
    # The pooled log-rank score is the event indicator less the Nelson–Aalen
    # cumulative hazard at the observed/censoring time.
    S=e-risk @ (D/R)
    S=S-S.mean()
    ks=np.array([k for k in range(1,n) if .4 <= k/n <= .6 and x[order[k-1]]!=x[order[k]]])
    sd=np.sqrt(np.sum(S*S)*ks*(n-ks)/(n*(n-1)))
    L=np.cumsum(S[order])[ks-1]/sd
    i=int(np.argmax(np.abs(L)))

    def estimate(cut):
        group=(x<=cut).astype(int)
        a=group @ risk
        d=group @ fail
        use=R>1
        v=np.sum(D[use]*a[use]*(R[use]-a[use])*(R[use]-D[use])/(R[use]**2*(R[use]-1)))
        lr=(d.sum()-np.sum(D*a/R))/np.sqrt(v)
        def cox(eta):
            w=np.exp(eta)
            q=a*w+(R-a)
            qp=a*w
            rm=d*w+(D-d)
            rmp=d*w
            score=float(d.sum())
            info=0.
            for j,s in enumerate(D):
                for z in range(s):
                    frac=(qp[j]-z*rmp[j]/s)/(q[j]-z*rm[j]/s)
                    score-=frac
                    info+=frac*(1-frac)
            return score,info
        coef=brentq(lambda k:cox(k)[0],-8,8)
        se=1/np.sqrt(cox(coef)[1])
        return {'threshold':float(cut),
                'low_n': int(group.sum()),'high_n': int(n-group.sum()),
                'low_events':int(e[group==1].sum()), 'high_events':int(e[group==0].sum()),
                'low_relative_to_high_HR':float(np.exp(coef)),
                'cox_efron_95ci':np.exp(np.array([coef-1.959964*se,coef+1.959964*se])).tolist(),
                'cox_wald_p':float(2*ndtr(-abs(coef/se))), 'logrank_p':float(2*ndtr(-abs(lr)))}
    ma=float(x[order[ks[i]-1]])
    rng=np.random.default_rng(20261219)
    extreme=0
    for start in range(0,iters,1000):
        z=min(1000,iters-start)
        null=np.stack([rng.permutation(S) for _ in range(z)])
        stats=np.max(np.abs(null.cumsum(axis=1)[:,ks-1]/sd),axis=1)
        extreme+=int(np.count_nonzero(stats>=abs(L[i])))
    return {'n':len(e),'events':int(e.sum()),'max_followup_original_time_units':float(max(t)),
            'distinct_allowed_cutpoints':len(ks),'maxstat_z':float(L[i]),
            'optimal_cutpoint': estimate(ma),'fixed_median':estimate(np.median(x)),
            'reselection_permutation': {'seed':20261219,'replicates':iters,'extreme':extreme,
                                      'p':(extreme+1)/(iters+1)}}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--sources', type=Path,default=Path(__file__).resolve().parent/'sources.json')
    ap.add_argument('--permutations', default=20000,type=int)
    args=ap.parse_args()
    assert args.permutations>0
    src=json.loads(args.sources.read_text(encoding='utf-8'))['geo_items']
    with ThreadPoolExecutor(2) as ex:
        b=ex.submit(read_data,src['gse74777_matrix'],'TC14002197.hg.1','days before death/censor','death','dead')
        c=ex.submit(read_data,src['gse157009_matrix'],'200989_at','os_mo','os_event','1')
        j,k=b.result(),c.result()
    ans={'GSE74777':run(j,args.permutations),'GSE157009':run(k,args.permutations)}
    assert ans['GSE74777']['n']==107 and ans['GSE157009']['n']==249
    print(json.dumps(ans,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
