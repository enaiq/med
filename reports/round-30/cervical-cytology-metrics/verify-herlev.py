#!/usr/bin/env python3
"""Recover the metric accounting from the printed Table 5 and original Fig. 7."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from lxml import etree
from urllib.request import Request,urlopen
import json,hashlib,re,math
BASE='https://link.springer.com/article/10.1007/s12539-023-00589-5'
MEDIA='https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs12539-023-00589-5/MediaObjects/12539_2023_589_Fig{}_HTML.png'
U={'paper':BASE,'table5':BASE+'/tables/5','fig7':MEDIA.format('7'),'algorithm1':MEDIA.format('b')}
SHA={'fig7':'8d32ddb366999e4d873a436532feadc57d0e662b0b498f5c7924de58b7c5fa0c',
     'algorithm1':'268a3043869b9feeb4f763596f6f070f83d5e557f48e0e61c530587625b91f94'}
MODELS=['Baseline CNN','VGG-16','VGG-19','DenseNet-121','DenseNet-169','DenseNet-201',
        'ResNet-50','ResNet-101','ResNet-152','Inception','Xception','MobileNet','MobileNet-v2']
# Transcription of the values printed inside the 91 bars, 7 classes x 13 models in the figure order.
FIG7=[[0.8,0.87,0.8,0.79,0.82,0.84,0.84,0.84,0.84,0.83,0.83,0.82,0.79],[0.95,0.99,0.95,0.99,1,1,0.91,0.9,0.9,1,0.99,0.99,0.98],[0.8,0.66,0.8,0.85,0.88,0.88,0.87,0.87,0.87,0.85,0.91,0.84,0.8],[0.8,0.83,0.8,0.84,0.85,0.88,0.23,0.78,0.78,0.84,0.84,0.84,0.83],[0.98,0.98,0.98,0.99,1,1,0.95,0.95,0.96,1,0.99,0.99,0.99],[0.91,0.84,0.91,0.83,0.87,0.89,0.88,0.15,0.18,0.87,0.88,0.9,0.85],[0.79,0.77,0.79,0.8,0.76,0.78,0.78,0.78,0.78,0.76,0.8,0.82,0.78]]
DATASET_SUPPORTS=[74,70,98,182,146,197,150]
WIDTH4=Q(1,20000)
WIDTH2=Q(1,200)
def read(item):
    k,u=item
    with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=28) as r:return k,r.read()
def normalize(node):
    return ' '.join(' '.join(node.itertext()).split())
def fraction(x):
    return Q(str(x))
def near(a,b,e):
    return abs(a-b)<e
def allowed_num(n,x,e):
    x=fraction(x); val=round(n*x)
    return [val] if 0<=val<=n and near(Q(val,n),x,e) else []
def denominators(values,m,e=WIDTH4):
    return [n for n in range(1,m+1) if all(allowed_num(n,v,e) for v in values)]
def solve(rows,out):
    R=[[Q(x) for x in v]+[Q(y)] for v,y in zip(rows,out)]
    rank=0
    for j in range(len(rows[0])):
        i=next(k for k in range(rank,len(R)) if R[k][j])
        R[rank],R[i]=R[i],R[rank]
        R[rank]=[x/R[rank][j] for x in R[rank]]
        for k,row in enumerate(R):
            if k!=rank:
                R[k]=[b-a*row[j] for a,b in zip(R[rank],row)]
        rank+=1
    assert all(not any(row) for row in R[rank:])
    return [x[-1] for x in R[:rank]]
def known_diag_fit(m,n,sup,per_bin,t):
    # Enumerate class-diagonal marginals only (not full image-level predictions).
    # Each s_i is the actual-class candidate support and e_i=FP_i+FN_i is fixed by Fig. 7.
    E=[n-k for k in per_bin]
    work=[]
    for e,a in zip(E,sup):
        tab=[]
        for fn in range(min(e,a)+1):
            tp=a-fn
            fp=e-fn
            tn=n-a-fp
            if tn<0:continue
            den=tp+fp
            tab.append((fn,a*tp/den/n if den else 0.,a*tn/(n-a)/n,
                       a*2*tp/(2*tp+e)/n if 2*tp+e else 0.))
        work.append(tab)
    suffix=[0]*(len(sup)+1)
    for i in range(len(sup)-1,-1,-1):suffix[i]=suffix[i+1]+work[i][-1][0]
    hits=[]
    P,S,F=(float(t[x]) for x in ['Precision','Specificity','F1-score'])
    def visit(i,remain,pr,sp,fs,d):
        if i==len(E):
            if not remain and all(abs(a-b)<.00005 for a,b in ((pr,P),(sp,S),(fs,F))):
                # Necessary and sufficient transport condition for a diagonal-disallowed off-diagonal graph.
                if all(e<=sum(E)//2 for e in E):
                    hits.append({'TP':[a-fn for a,fn in zip(sup,d)],'FN':d[:],
                                 'FP':[e-fn for e,fn in zip(E,d)],'unrounded_weighted_precision':round(pr,9),
                                 'unrounded_weighted_specificity':round(sp,9),'unrounded_weighted_F1':round(fs,9)})
            return
        for fn,pp,ss,ff in work[i]:
            if 0<=remain-fn<=suffix[i+1]:visit(i+1,remain-fn,pr+pp,sp+ss,fs+ff,d+[fn])
    visit(0,sum(E)//2,0,0,0,[])
    return hits

def main():
    with ThreadPoolExecutor() as ex: B=dict(ex.map(read,U.items()))
    signatures={k:{'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()} for k,b in B.items()}
    assert all(signatures[k]['sha256']==v for k,v in SHA.items())
    paper=normalize(etree.HTML(B['paper']))
    assert all(w in paper for w in ['917 pap smear images','training set (80%)','validation set (20%)','testing set (10%)'])
    doc=etree.HTML(B['table5'])
    rs=[[normalize(t) for t in x.xpath('./th|./td')] for x in doc.xpath('//table//tr')]
    assert len(rs)==14
    T={row[0]:dict(zip(rs[0][1:],row[1:])) for row in rs[1:]}
    order=[T[m] for m in MODELS]
    n_opts=denominators([r['Recall'] for r in order],917)
    n=min(n_opts)
    assert n==82
    acc_opts=denominators([r['Accuracy'] for r in order],917)
    table=[[] for _ in MODELS]
    for a in FIG7:
        for k,value in enumerate(a):
            ints=allowed_num(n,value,WIDTH2)
            assert len(ints)==1
            table[k].append(ints[0])
    target=[allowed_num(n*n,r['Accuracy'],WIDTH4)[0] for r in order]
    support=solve(table+[[1]*7],target+[n])
    assert all(x.denominator==1 and x>0 for x in support)
    support=list(map(int,support))
    result={}
    for m,k,numerator,row in zip(MODELS,table,target,order):
        merged=sum(k)
        err=7*n-merged
        assert err%2==0
        top=n-err//2
        assert near(Q(top,n),fraction(row['Recall']),WIDTH4) and row['Recall']==row['Sensitivity']
        bound0=(sum(max(Q(0),fraction(a[MODELS.index(m)])-WIDTH2) for a in FIG7)-5)/2
        bound1=(sum(min(Q(1),fraction(a[MODELS.index(m)])+WIDTH2) for a in FIG7)-5)/2
        result[m]={'fig7_class_binary_correct_counts':k,'argmax_correct':top,'n':n,
          'top1':round(float(Q(top,n)),8),'top1_n_free_rounding_interval_from_fig7':[float(bound0),float(bound1)],
          'macro_ovr_accuracy':round(float(Q(merged,7*n)),8),'weighted_ovr_numerator':sum(a*b for a,b in zip(k,support)),
          'weighted_ovr_accuracy':round(float(Q(numerator,n*n)),8),'published':row}
        assert result[m]['weighted_ovr_numerator']==numerator
        if m in ('Baseline CNN','VGG-19','DenseNet-201','ResNet-101','ResNet-152','ResNet-50'):
            result[m]['conditional_weighted_precision_specificity_F1_diagonal_solutions']=known_diag_fit(m,n,support,k,row)
    print(json.dumps({'source_signatures':signatures,'herlev_whole_source_frequencies_in_fig2':DATASET_SUPPORTS,
      'published_train_validation_test_pct':[80,20,10],'shared_recall_denominator_candidates_upto_917':n_opts,
      'shared_plain_accuracy_denominator_candidates_upto_917':acc_opts,
      'all_fig7_implied_numerator_rows_match_published_weighted_at_scale_82_squared':True,
      'unique_integer_class_weight_frequency_candidate':support,'models':result},indent=2,sort_keys=False))

if __name__=='__main__':main()
