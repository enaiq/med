#!/usr/bin/env python3
"""Re-run public July 2020 cBioPortal archive; results are aggregate only."""
from pathlib import Path
from urllib.request import urlopen
from tempfile import TemporaryDirectory
from contextlib import ExitStack
import argparse,csv,hashlib,json,math,shutil
from decimal import Decimal
import numpy as np
from scipy.stats import chi2

HERE=Path(__file__).resolve().parent
S=json.loads((HERE/'survival-sources.json').read_text())
PROFILE={'diploid':'diploid','all_samples_logRNA':'all_samples_logRNA'}
ENDS=('OS','PFS','DFS')
PRINT=('7.295e-5','0.033','0.044')

def sources(d,stack):
    p=Path(d) if d else Path(stack.enter_context(TemporaryDirectory()))
    out={}
    for k,v in S['inputs'].items():
        f=p/v['local_name']
        if not d:
            with urlopen(v['url'],timeout=80) as r,f.open('wb') as w: shutil.copyfileobj(r,w)
        with f.open('rb') as stream:
            sha=hashlib.file_digest(stream,'sha256').hexdigest()
        if sha!=v['sha256']: raise ValueError(f'Unexpected {k} SHA256: {sha}')
        out[k]=f
    return out

def clinical(p,key):
    with p.open() as f:
        for _ in range(4): next(f)
        rows=list(csv.DictReader(f,delimiter='\t'))
    result={x[key]:x for x in rows}
    assert len(rows)==len(result)
    return result

def expr(p):
    with p.open() as f:
        z=csv.reader(f,delimiter='\t'); h=next(z)[2:]
        x=next(r[2:] for r in z if r[0]=='FOXC1' and r[1]=='2296')
    assert len(h)==len(x)==len(set(h))
    return {k:float(v) for k,v in zip(h,x) if v.lower() not in ('','na','nan','null')}

def case(p):
    with p.open() as f:
        for line in f:
            if line.startswith('case_list_ids:'): return set(line.split(':',1)[1].strip().split('\t'))
    raise ValueError('Missing case list')

def sig(p):
    q=Decimal(p); step=Decimal('0.5')*Decimal(10)**q.as_tuple().exponent
    return float(q-step),float(q+step)

def records(people,join,casekeys,end):
    triples=[]
    for k in sorted(casekeys):
        c=people[join[k]['PATIENT_ID']]
        try: time=float(c[end+'_MONTHS'])
        except ValueError: continue
        status=c[end+'_STATUS'].partition(':')[0]
        if math.isfinite(time) and status in ('0','1'):
            triples.append((time,status=='1',k))
    triples.sort()
    return np.array([t for t,e,k in triples]),np.array([e for t,e,k in triples]),[k for t,e,k in triples]

def logrank(time,ev,g):
    n=len(time); at=np.searchsorted(time,np.unique(time[ev]),side='left')
    et,di=np.unique(time[ev],return_counts=True)
    nt=n-at; r=np.cumsum(g[:,::-1],axis=1)[:,::-1][:,at]
    u=g[:,ev].sum(axis=1)-(r*di/nt).sum(axis=1)
    factor=np.divide(di*(nt-di),nt*nt*(nt-1),out=np.zeros(len(nt),dtype=float),where=nt>1)
    v=(r*(nt-r)*factor).sum(axis=1)
    p=chi2.sf(np.divide(u*u,v,out=np.zeros(len(u)),where=v>0),1)
    p[(g.sum(axis=1)==0)|(g.sum(axis=1)==n)|(v==0)]=np.nan
    return p

def start():
    a=argparse.ArgumentParser();a.add_argument('--source-dir'); args=a.parse_args()
    controls=logrank(np.array([1.,2.]),np.array([1,1],bool),np.array([[1,0],[0,1]],bool))
    assert np.allclose(controls,[.31731050786291115]*2)
    with ExitStack() as stack:
        f=sources(args.source_dir,stack)
        people=clinical(f['patient'],'PATIENT_ID'); specimens=clinical(f['sample'],'SAMPLE_ID')
        assert len(people)==len(specimens)==len({x['PATIENT_ID'] for x in specimens.values()})==594
        coad=case(f['coad']); read=case(f['read']); assert coad|read==set(specimens) and not coad&read
        for cancer,kset in [('COAD',coad),('READ',read)]:
            assert all(people[specimens[k]['PATIENT_ID']]['CANCER_TYPE_ACRONYM']==cancer for k in kset)
        base={sc:{e:records(people,specimens,k,e) for e in ENDS} for sc,k in [('COAD+READ',coad|read),('COAD',coad)]}
        output={'published_display_p':dict(zip(ENDS,map(float,PRINT))),
           'synthetic_two_events_in_distinct_risk_sets_p':controls.tolist(),
           'all_eligible_by_endpoint':{sc:{e:{'patients':len(recs[0]),'events':int(recs[1].sum())} for e,recs in d.items()} for sc,d in base.items()},
           'archived_case_lists':{'COAD':len(coad),'READ':len(read),'overlap':len(coad&read),'union':len(coad|read)},'branches':{}}
        for name,key in PROFILE.items():
            z=expr(f[key]); assert len(z)==592 and set(z)<=set(specimens)
            for sc,keys in [('COAD+READ',coad|read),('COAD',coad)]:
                # All unique group assignments for the one-parameter family |z| > c, c >= 0.
                levels=sorted({0.,2.,*(abs(z[k]) for k in keys&z.keys())})
                levels=np.asarray(levels)
                for keep_missing in [False,True]:
                    cand=[]; by_e={}
                    data=base[sc]
                    for e,sig_print in zip(ENDS,PRINT):
                        time,ev,ids=data[e]; zz=np.array([abs(z.get(i,np.nan)) for i in ids])
                        keep=np.ones(len(zz),dtype=bool) if keep_missing else np.isfinite(zz)
                        m=zz[keep][None,:]>levels[:,None]; v=ev[keep]
                        pv=logrank(time[keep],v,m); lo,hi=sig(sig_print); hit=(pv>=lo)&(pv<=hi); cand.append(hit)
                        k2=int(np.where(levels==2.)[0][0]); p2=float(pv[k2]) if math.isfinite(float(pv[k2])) else None
                        by_e[e]={'n':int(keep.sum()),'events':int(v.sum()),'default_altered':int(m[k2].sum()),
                          'default_altered_events':int((v&m[k2]).sum()),'default_p':p2,
                          'display_matches':int(hit.sum()),'minimum_p_over_finite_thresholds':float(np.nanmin(pv)),
                          'finite_tests':int(np.isfinite(pv).sum())}
                    output['branches'][name+' | '+sc+' | '+('treat_missing_as_unaltered' if keep_missing else 'complete_expression')]={
                      'n_absolute_thresholds_with_fixed_2_inserted':len(levels),
                      'n_same_threshold_matching_all_three_printed':int(np.logical_and.reduce(cand).sum()),
                      'endpoints':by_e}
        print(json.dumps(output,ensure_ascii=False,indent=2,sort_keys=True))
if __name__=='__main__':start()
