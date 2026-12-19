#!/usr/bin/env python3
"""Check printed diagnostic rates against manually transcribed journal aggregates."""
import hashlib, json, math
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from urllib.request import Request, urlopen

BASE='https://www.med-sci.cn/cgzcx/article/cjmri-202605/images/1674-8034-17-05-007-'
INPUTS={
 'T002.png':'9a02ed6530f050da037334fec81a7ce5623e08dd75c60508db556fa48a4c6164',
 'T003.png':'6251a72c544864282c6849f5533732bdc965f6f9e0df2b77851b20396484a15e',
 'F003.png':'11ce7ecf35aedd97726a35e48f0119d2388c15ccbd5e965de671c0579a6fadc9',
}
# Fig. 3: rows CN/AD, columns CN/AD => TN,FP,FN,TP
M={'3A_training':(242,37,19,198),'3B_validation':(57,10,5,53),
   '3C_test_model':(23,7,3,57),'3D_test_senior':(22,8,3,57),'3E_test_junior':(25,5,22,38)}
# Table 2: AUC, % accuracy, % sensitivity, % specificity, % F1.
T2={'DenseNet-121':('0.832','78.5','79.2','77.8','78.4'),
    'spatial':('0.854','80.6','81.5','79.6','80.8'),
    'channel':('0.861','81.2','82.4','80.0','81.5'),
    'directional':('0.905','85.8','87.6','83.9','86.0'),
    'DenseNet121-DirAtt3D':('0.924','88.0','91.4','85.1','87.6')}

def images(fname):
    for u in [BASE+fname,(BASE+fname).replace('https://www.','http://'),(BASE+fname).replace('https:','http:')]:
        try:
            with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=12) as f: raw=f.read()
            sha=hashlib.sha256(raw).hexdigest()
            if sha==INPUTS[fname]:return fname,dict(bytes=len(raw),sha256=sha,url=BASE+fname)
        except (OSError,TimeoutError):pass
    raise RuntimeError(f'Unverified figure version: {fname}')

def rates(m):
    tn,fp,fn,tp=m
    n=sum(m);p=tp+fn;c=tn+fp
    return tuple(Fraction(a,b) for a,b in [(tp+tn,n),(tp,p),(tn,c),(2*tp,2*tp+fp+fn)])

def compat(x,s,digits=1):
    # evaluate a nearest-decimal closed interval, inclusive at both ties.
    return abs(100*x-Fraction(s)) <= Fraction(1,2*10**digits)

def main():
    with ThreadPoolExecutor() as e:
        art=dict(e.map(images,INPUTS))
    t,n,f,p=M['3B_validation']; nneg=t+n;npos=f+p; nt=nneg+npos
    out={}
    for model,(auc,acc,sen,spe,f1) in T2.items():
        R=(acc,sen,spe,f1)
        candidates=[]
        mm=[]
        for tp in range(npos+1):
            for tn in range(nneg+1):
                m=(tn,nneg-tn,npos-tp,tp)
                r=rates(m)
                ck=[compat(z,s) for z,s in zip(r,R)]
                if all(ck[:3]):candidates.append(m)
                if sum(ck[:3])>=2:mm.append((m,ck))
        out[model]=dict(published_auc=auc,published_rates=list(R),
                       correct_counts_compatible_with_accuracy=[i for i in range(nt+1) if compat(Fraction(i,nt),acc)],
                       TP_compatible_with_sensitivity=[i for i in range(npos+1) if compat(Fraction(i,npos),sen)],
                       TN_compatible_with_specificity=[i for i in range(nneg+1) if compat(Fraction(i,nneg),spe)],
                       confusion_matrices_satisfying_first_three=candidates,
                       matrices_matching_at_least_two_of_accuracy_sensitivity_specificity=mm)
    op={k:dict(confusion_TN_FP_FN_TP=m,n=sum(m),percent_rates=[float(z*100) for z in rates(m)]) for k,m in M.items()}
    # published McNemar Model / Junior: rounded statistic 7.314.
    d=M['3C_test_model'][0]+M['3C_test_model'][3]-M['3E_test_junior'][0]-M['3E_test_junior'][3]
    zz=[]
    for c in range(91-d):
        b=c+d
        if b+c>0:
            stat=(abs(b-c)-1)**2/(b+c)
            if abs(stat-7.314)<.0005:
                q=math.erfc(math.sqrt(stat/2))
                zz.append(dict(model_only_correct=b,junior_only_correct=c,continuity_corrected_chi_square=stat,
                               chi_square_p=q,holm_if_smallest_of_two=min(1,2*q)))
    print(json.dumps(dict(source_assets=art,table2_fixed_validation=dict(nAD=npos,nCN=nneg,n=nt,models=out),
            figure3=op,external_McNemar_compatible_pairs=zz),indent=2,ensure_ascii=False,sort_keys=True))

if __name__=='__main__':main()
