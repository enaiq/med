#!/usr/bin/env python3
"""Compare public source to derivative purely in aggregate, and validate censoring grids."""
import argparse,csv,hashlib,io,json
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from itertools import combinations
from pathlib import Path,PurePosixPath
from urllib.request import urlopen
P=Path(__file__).resolve().parent
S=json.loads((P/'surgen-sources.json').read_text())
def load(name,loc):
    e=S['inputs'][name]
    raw=(Path(loc)/e['file']).read_bytes() if loc else urlopen(e['url'],timeout=45).read()
    if hashlib.sha256(raw).hexdigest()!=e['sha256']:raise ValueError('Unexpected '+name)
    return list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))))
def comparable(rows):
    answer=[]
    n=len(rows)
    for i,j in combinations(range(n),2):
        ti,ei,si=rows[i]
        tj,ej,sj=rows[j]
        if ei and (ti<tj or ti==tj and not ej):answer.append((si,sj))
        if ej and (tj<ti or tj==ti and not ei):answer.append((sj,si))
    return answer
def scenario(rows,C,horiz=None):
    if horiz is not None:
        comp=[(min(t,horiz),int(e and t<=horiz),s) for t,e,s in rows]
    else:comp=rows
    pairs=comparable(comp); n=len(pairs)
    score=sum(2 if a>b else 1 if a==b else 0 for a,b in pairs)
    t=C*2*n; tol=Decimal('0.5')*Decimal(10)**C.as_tuple().exponent*2*n
    return dict(horizon_days=horiz,events=sum(e for t,e,s in comp),comparable_pairs=n,
       published_C_on_grid=abs(t-round(t))<=tol,twice_implied=float(t),
       stage_C=score/(2*n),stage_C_fraction=str(Fraction(score,2*n)))
def km(rows,limit):
    out=1.
    for ti in sorted({t for t,e,s in rows if e and t<=limit}):
        risk=sum(t>=ti for t,e,s in rows); d=sum(t==ti and e for t,e,s in rows)
        out*=1-d/risk
    return out
def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--source-dir'); a=ap.parse_args()
    rr=load('surgen',a.source_dir); aa=load('progpath',a.source_dir)
    r={int(x['case_id']):x for x in rr}; q={int(x['patient_id']):x for x in aa}
    assert len(r)==len(rr)==427 and len(q)==len(aa)==423 and set(q)<=set(r)
    agree=Counter(); matches=[]; past=Counter()
    H=1825
    labels=Counter()
    for k,z in q.items():
        x=r[k]; zt=float(z['time'])*30; td=round(zt)
        assert abs(zt-td)<1e-8
        s=int(z['stage']); e=int(z['status'])
        agree['filename_stem']+=PurePosixPath(z['filename']).stem==PurePosixPath(x['source_image']).stem
        agree['age']+=float(z['age'])==float(x['age_at_diagnosis'])
        agree['stage_integer_after_substage_collapse']+=str(s)==x['stage'][0]
        agree['sex_after_encoding']+=int(x['sex']=='M')==int(z['sex'])
        agree['cause_specific_event_from_source']+=e==int(x['crc_primary_cause_of_death']=='1')
        labels[f"status{e}|source_died5_{x['died_within_5_years']}"]+=1
        if x['days_till_death']=='Alive':
            agree['Alive_records']+=1
            agree['Alive_encoded_as_censored_day_1825']+=td==H and e==0
        else:
            agree['numeric_death_days_records']+=1
            agree['numeric_death_days_agree']+=td==int(x['days_till_death'])
            if td>H:past['death_days_gt_1825']+=1
            if td>1827:past['death_days_gt_1827']+=1
            if td>H and e:past['CRC_events_gt_1825']+=1
            if td>1827 and e:past['CRC_events_gt_1827']+=1
        matches.append((td,e,s))
    assert all(agree[v]==423 for v in ('filename_stem','age','stage_integer_after_substage_collapse','sex_after_encoding','cause_specific_event_from_source'))
    assert agree['Alive_records']==agree['Alive_encoded_as_censored_day_1825']==264
    assert agree['numeric_death_days_records']==agree['numeric_death_days_agree']==159
    orig=Decimal(S['reported_full_precision_C'])
    scenario_stats=[scenario(matches,orig,h) for h in (None,1825,1826,1827)]
    # Synthetic control: endpoints give two comparable death-censor ties at the cutoff.
    control=[(1,1,4),(2,1,3),(3,0,1),(4,0,2)]
    a=scenario(control,Decimal('.95')); b=scenario(control,Decimal('.95'),2)
    assert a['comparable_pairs']==5 and b['comparable_pairs']==5
    output=dict(EBI_n=len(r),ProgPath_public_n=len(q),shared_case_key=len(set(q)&set(r)),
      unmatched_in_source_only=len(set(r)-set(q)),matching=agree,event_cross_tab=labels,
      longer_five_year_boundary_counts=past,
      five_year_source_vs_eval={'at_risk_immediately_after_1825_days':sum(t>H for t,e,s in matches),
                                 'event_free_survival_at_1825':km(matches,H),
                                 'event_free_survival_at_last_record':km(matches,max(t for t,e,s in matches))},
      sensitivity=scenario_stats,synthetic_tie_control=dict(original_pairs=a['comparable_pairs'],capped_pairs=b['comparable_pairs']))
    print(json.dumps(output,indent=2,sort_keys=True))
if __name__=='__main__':main()
