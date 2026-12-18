#!/usr/bin/env python3
"""Reproduce cutoff counts and Cox/log-rank results from the authors' public workbook.
Requires openpyxl, NumPy and SciPy. Writes aggregate JSON only.
"""
import argparse, hashlib, io, json, statistics
from collections import Counter
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from openpyxl import load_workbook
from scipy.stats import chi2, norm

BASE='https://pmc-oa-opendata.s3.amazonaws.com/PMC11496634.1/'
XLS='41392_2024_1988_MOESM2_ESM.xlsx'
SHA='fc2e7301435b1c3527d3bcb97141a182f11ff07f231ae47924394fdf411902be'

def survival(rows, tx, term, ties):
    t=np.array([r[3] for r in rows],float); s=np.array([r[2] for r in rows],int)
    arm=np.array([r[0]==tx for r in rows],int); hi=np.array([r[1]=='high' for r in rows],int)
    X=np.column_stack((arm,hi,arm*hi)) if term else arm[:,None]
    times=np.unique(t[s==1]); patterns=[]; num=den=0.
    for ti in times:
        R=t>=ti; D=(t==ti)&(s==1); n=R.sum(); m=D.sum(); nt=(R&(arm==1)).sum(); mt=(D&(arm==1)).sum()
        num+=mt-m*nt/n
        if n>1: den+=m*(nt/n)*(1.-nt/n)*(n-m)/(n-1)
        patterns.append((R,D,m))
    def grad_hess(beta):
        wt=np.exp(X@beta); g=np.zeros(len(beta)); H=np.zeros((len(beta),len(beta)))
        for R,D,m in patterns:
            g-=X[D].sum(axis=0)
            for j in range(m):
                Q=wt*(R-(j/m if ties=='Efron' else 0)*D)
                A=Q.sum(); B=Q@X/A
                g+=B; H+=(X.T*Q)@X/A-np.outer(B,B)
        return g,H
    beta=np.zeros(X.shape[1])
    for _ in range(40):
        g,H=grad_hess(beta); step=np.linalg.solve(H,g); beta-=step
        if np.abs(step).max()<1e-10: break
    else: raise RuntimeError('Newton iteration did not converge')
    g,H=grad_hess(beta); assert np.abs(g).max()<1e-8
    se=np.sqrt(np.diag(np.linalg.inv(H))); i=-1 if term else 0; z=norm.ppf(.975)
    out={'n_by_arm':dict(Counter(r[0] for r in rows)),'events_by_arm':dict(Counter(r[0] for r in rows if r[2]==1)), 'ties_with_multiple_events':int(sum(m>1 for _,_,m in patterns)), 'hr':float(np.exp(beta[i])),'wald95':[float(x) for x in np.exp(beta[i]+np.array([-1,1])*z*se[i])],'wald_p':float(2*norm.sf(abs(beta[i]/se[i])))}
    if not term:out['logrank_p']=float(chi2.sf(num*num/den,1))
    return out

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--xlsx',type=Path);ap.add_argument('--output',type=Path,default=Path('results.json'));a=ap.parse_args()
    raw=a.xlsx.read_bytes() if a.xlsx else urlopen(BASE+XLS,timeout=120).read(); assert hashlib.sha256(raw).hexdigest()==SHA, 'Source changed; re-audit before reusing numbers.'
    w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    def rows(sheet,m,n):return [r for r in w[sheet].iter_rows(min_row=3,min_col=m,max_col=n,values_only=True) if r[0] is not None]
    C=rows('Fig. 6',6,9);D=rows('Fig. 6',12,15);CP=[r[0] for r in rows('Fig. 5',1,1)];DP=rows('Fig. S11',1,3)
    assert (len(C),len(D),len(CP),len(DP))==(249,262,249,262)
    def cc(value):return {'low':sum(x<=value for x in CP),'above':sum(x>value for x in CP)}
    def dd(value):return {g:{'low':sum(arm==g and v<=value for arm,_,v in DP), 'above':sum(arm==g and v>value for arm,_,v in DP)} for g in ('aPD1','Observation')}
    bounds={}; actual_d={}
    for g in ('aPD1','Observation'):
        vals=sorted(v for arm,_,v in DP if arm==g);m=sum(r[0]==g and r[1]=='low' for r in D)
        actual_d[g]={'low':m,'above':len(vals)-m};bounds[g]=[vals[m-1],vals[m]]
    actual_c=sum(r[1]=='low' for r in C)
    assert actual_d==dd(.577) and cc(.00577)['low']==actual_c
    ctrl={}
    for name,X,num in [('CRT',C,1),('aPD1-CRT',C,6),('Observation',D,11),('aPD1',D,16)]:
        u=Counter(r[1:] for r in X if r[0]==name);v=Counter(rows('Fig. S12',num,num+2));ctrl[name]={'figure_6':u.total(),'figure_S12':v.total(),'identical_with_multiplicity':(u&v).total()}
    calc={}
    for cohort,records,treat in [('CONTINUUM',C,'aPD1-CRT'),('DIPPER',D,'aPD1')]:
        calc[cohort]={ties:{k:survival(records if k=='interaction' else [r for r in records if r[1]==k],treat,k=='interaction',ties) for k in ['low','high','interaction']} for ties in ['Efron','Breslow']}
    published={'main_figure_6':{'CONTINUUM':{'low':[.22,.06,.79,.011],'high':[.99,.48,2.02,.97],'interaction_p':.048},'DIPPER':{'low':[.31,.12,.79,.009],'high':[1.24,.59,2.61,.57],'interaction_p':.020}},'supplementary_table_10_DIPPER':{'low':[.35,.15,.86,.016],'high':[1.19,.56,2.52,.657]},'reported_cutoff_number':.0577,'reported_DIPPER_percentile':49,'low_high_value_order':['hr','ci_low','ci_high','logrank_p']}
    result={'doi':'10.1038/s41392-024-01988-w','sources':{'author_workbook':{'url':BASE+XLS,'bytes':len(raw),'sha256':SHA},'published_figure_6':{'url':BASE+'41392_2024_1988_Fig6_HTML.jpg','bytes':135642,'sha256':'7c4c11418daf85898c8f8aa15d7fd11fa01eea132c20f4a83ba4f8452bca449d'},'supplement_pdf':{'url':BASE+'41392_2024_1988_MOESM1_ESM.pdf','page':11,'bytes':6689344,'sha256':'a32a0d61a6037c6a6fe1a39e818be9a992c14523db0c971d72a0c5acb3e3518e'}},'source_workbook_cells':{'CONTINUUM_marker':'Fig. 5!A3:A251','CONTINUUM_survival':'Fig. 6!F3:I251','DIPPER_marker':'Fig. S11!A3:C264','DIPPER_survival':'Fig. 6!L3:O264'},'published':published,'CONTINUUM':{'workbook_median':statistics.median(CP),'workbook_range':[min(CP),max(CP)], 'low_count_fig6c':actual_c,'thresholds_on_raw_column':{str(x):cc(x) for x in [.00577,.0577]},'compatible_cutoff_left_closed_right_open':[sorted(CP)[actual_c-1],sorted(CP)[actual_c]]},'DIPPER':{'actual_group_counts_from_fig6d':actual_d,'workbook_median':statistics.median(r[2] for r in DP),'thresholds_on_raw_column':{str(x):dd(x) for x in [.00577,.0577,.577,5.77]},'compatible_cutoff_interval_by_arm_left_closed_right_open':bounds,'compatible_cutoff_intersection':[max(b[0] for b in bounds.values()),min(b[1] for b in bounds.values())]}, 'same_data_positive_control_Fig6_vs_arm_separated_FigS12':ctrl, 'reconstructed_survival':calc}
    a.output.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':main()
