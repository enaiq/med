#!/usr/bin/env python3
"""Recompute the published NACC MCI aggregate counts, rates, and likelihood diagnostics."""
import argparse
import concurrent.futures
from fractions import Fraction as F
import hashlib
from html import unescape
import itertools
import json
import math
from pathlib import Path
import re
import subprocess
import unicodedata
from urllib.request import Request, urlopen

SOURCE = Path(__file__).resolve().with_name('sources.json')
NAMES = ['逆转和稳定','稳定和进展','逆转和进展','逆转→稳定→进展','稳定→逆转→进展','进展→逆转→稳定']
COHORT = {'逆转':124,'稳定':177,'进展':96}
Y = [
    ('逆转',('稳定',)),('稳定',('进展',)),('逆转',('进展',)),
    ('逆转',('稳定','进展')),('稳定',('逆转','进展')),('进展',('逆转','稳定')),
]
T1 = {
 'ACC':['91.36','68.86','90.45','72.29','84.38','73.80'],
 'B-ACC':['90.84','61.69','90.36','87.58','72.63','54.23'],
 'SEN':['87.90','85.88','91.13','80.65','75.71','18.75'],
 'SPE':['93.79','37.50','89.58','94.51','69.55','89.70'],
 'PPV':['90.83','71.70','91.87','86.96','66.67','36.74'],
 'NPV':['91.71','59.02','88.66','91.49','78.06','77.59'],
 'F1':['.913','.647','.902','.892','.719','.499'],
 'AUC':['.908','.617','.904','.876','.726','.542'],
}
# Table 2 source order: reversion, stable, progression.
HEAR = [[120,0],[150,27],[88,8]]
T2 = {
  '年龄':([[35,49,40],[26,71,80],[25,42,29]],'12.626','.013'),
  '性别':([[72,52],[83,94],[39,57]],'7.084','.029'),
  '受教育年限':([[22,51,51],[47,68,62],[37,39,20]],'15.802','.003'),
  '婚姻状况':([[60,64],[60,117],[36,60]],'6.588','.037'),
  '听力未矫正':([[89,35],[113,64],[69,27]],'2.881','.237'),
  '佩戴助听器':([[22,102],[41,136],[19,77]],'1.366','.505'),
  '矫正听力':(HEAR,'21.143','<.001'),
  '卒中':([[9,115],[20,157],[25,71]],'17.686','<.001'),
  '他人报告认知障碍':([[43,81],[160,17],[78,18]],'116.166','<.001'),
}
# Table 4: each endpoint's coefficient, SE, printed OR and CI.
T4 = [
 ('70~79',['-0.737','0.382','0.478','0.226','1.012'],['-0.991','0.569','0.371','0.122','1.132']),
 ('≥80',['-1.348','0.405','0.260','0.117','0.574'],['-1.243','0.588','0.289','0.091','0.914']),
 ('肥胖',['-0.097','0.361','0.908','0.447','1.841'],['-1.442','0.582','0.236','0.075','0.740']),
 ('超重',['0.391','0.333','1.479','0.769','2.843'],['-0.428','0.452','0.652','0.269','1.579']),
 ('矫正听力：正常',['0.390','0.470','0.677','0.270','1.699'],['-21.148','0.001','6.543E-10','6.542E-10','6.544E-10']),
 ('卒中：有',['1.063','0.382','2.896','1.370','6.122'],['-0.152','0.617','0.859','0.256','2.879']),
 ('大便失禁：有',['1.880','0.663','6.556','1.787','24.047'],['1.241','1.073','3.458','0.423','28.293']),
 ('自报认知障碍：有',['-1.222','0.382','0.295','0.139','0.623'],['-1.241','0.491','0.289','0.111','0.757']),
 ('CDR得分',['-1.514','0.444','0.220','0.092','0.525'],['-4.203','0.912','0.015','0.003','0.089']),
 ('FAQ得分',['0.047','0.022','1.048','1.003','1.095'],['-0.082','0.051','0.921','0.834','1.017']),
 ('MMSE得分',['-0.043','0.041','0.958','0.885','1.038'],['0.535','0.091','1.708','1.428','2.043']),
 ('动物命名正确数',['-0.055','0.032','0.946','0.888','1.008'],['0.130','0.043','1.139','1.046','1.240']),
]
DEV, AIC, BIC = 478.587,530.587,634.170
D0 = sum(COHORT.values())
def rnd(v):
    return round(float(v), 10)
def printable(x,p,s=1):
    # Accept both boundary ties conservatively; no boundary affects the matches reported.
    target=F(p)
    decimals=len(p.partition('.')[2])
    return abs(x*s-target)<=F(1,2*10**decimals)
def print_box(p):
    p=str(p)
    if 'E' in p:
        a,b=p.split('E')
        d=len(a.partition('.')[2])-int(b)
    else:d=len(p.partition('.')[2])
    delta=.5/(10**d)
    c=float(p)
    return c-delta,c+delta
def intersects(*boxes):
    return max(v[0] for v in boxes)<=min(v[1] for v in boxes)
def harm(x,y):
    return 2*x*y/(x+y)
def metrics(tp,fn,tn,fp):
    n=tp+fn+tn+fp
    se,sp=F(tp,tp+fn),F(tn,tn+fp)
    ppv,npv=F(tp,tp+fp),F(tn,tn+fn)
    f1pos,f1neg=harm(ppv,se),harm(npv,sp)
    cor=F(tp+tn,n)
    return {'ACC':cor,'B-ACC':(se+sp)/2,'SEN':se,'SPE':sp,'PPV':ppv,'NPV':npv,'F1-standard-positive':f1pos,
            'F1-harmonic-predictive-values':harm(ppv,npv),'F1-macro':(f1pos+f1neg)/2,'F1-micro':cor,
            'F1-weighted':((tp+fn)*f1pos+(tn+fp)*f1neg)/n,'AUC-hard-call':(se+sp)/2,
            'AUC-score-rank-min-for-same-threshold':se*sp,
            'AUC-score-rank-max-for-same-threshold':1-(1-se)*(1-sp)}
def possible_correct(total,shown):
    return [i for i in range(total+1) if printable(F(i,total),shown,100)]
def cv_tv(total,k):
    m,r=divmod(total,k)
    return (k-r)*abs(F(1,k)-F(m,total))  # total variation, folds differing by at most one
def macro_ref_examples(total,k,displayed):
    m,r=divmod(total,k)
    out=[]
    for c0,c1 in itertools.product(range(m*(k-r)+1),range((m+1)*r+1)):
        score=(F(c0,m)+F(c1,m+1))/k
        if printable(score,displayed,100):out.append([c0,c1,c0+c1,rnd(score*100)])
    return out
def performance():
    details=[]
    for i,(a,bs) in enumerate(Y):
        p,n=COHORT[a],sum(COHORT[b] for b in bs)
        options=[]
        for t in range(p+1):
            if not printable(F(t,p),T1['SEN'][i],100):continue
            for v in range(n+1):
                if not printable(F(v,n),T1['SPE'][i],100):continue
                options.append((t,p-t,v,n-v))
        assert len(options)==1
        tp,fn,tn,fp=options[0]
        z=metrics(tp,fn,tn,fp)
        expected_matches={k:printable(z[k],T1[k][i],100) for k in ('SEN','SPE','PPV','NPV','B-ACC')}
        assert [k for k,ok in expected_matches.items() if not ok]==(['PPV'] if i==5 else []),(i,expected_matches)
        shown={k:v[i] for k,v in T1.items()}
        can=possible_correct(p+n,shown['ACC'])
        if i<3:
            assert can==[tp+tn]
        else:
            assert len(can)==1
        # Support-stratified macro sensitivity is a separate alternative, not an assumed fold design.
        m10=len(macro_ref_examples(p,10,shown['SEN']))
        hm_round_print=harm(F(shown['PPV'])/100,F(shown['NPV'])/100)
        ff={k:rnd(v) for k,v in z.items()}
        details.append(dict(label=NAMES[i], published=shown,
                            denominator=[p,n],party_positive=a,
                            first_stage_TP_FN_TN_FP=[tp,fn,tn,fp],first_stage_n_correct=tp+tn,
                            metrics=ff,standard_working_point_matches=expected_matches,support_balanced_10fold_macro_SEN_size_aggregate_solutions=m10,
                            final_printed_ACC_count_candidates=can,
                            final_above_first_ceiling_by_cases=can[0]-(tp+tn),
                            max_final_equal_weight_10fold_score_pooled_first_stage_and_balanced_case_fold_sizes=rnd(z['ACC']+cv_tv(p+n,10)),
                            harmonic_from_printed_PPV_NPV=rnd(hm_round_print),
                            summary_matches={k:printable(z[k],shown['F1']) for k in z if k.startswith('F1-')}|
                            dict(BA_as_hard_call_AUC=printable(z['AUC-hard-call'],shown['AUC']),
                                 harmonic_on_published_percentages=printable(hm_round_print,shown['F1']))))
    cs=[x['final_printed_ACC_count_candidates'][0] for x in details[3:]]
    first=[x['first_stage_n_correct'] for x in details[3:]]
    pure=[perm for perm in itertools.permutations(cs) if all(x<=y for x,y in zip(perm,first))]
    # Unit control: with first-stage predictions held fixed, among correct first-stage cases
    # one can always make some forwarded cases wrong, but wrong first-stage cannot become correct.
    legal_synthetic_routes=dict(first_stage_correct=83,final_correct=[62,83])
    return dict(by_column=details,exact_formula_counts={
        k:sum(row['summary_matches'][k] for row in details) for k in details[0]['summary_matches']},
        tier_label_permutation_count=6, compatible_same_cohort_hard_path_permutations=pure,
        fold_mean_score_minus_pooled_max_balanced_39_40=rnd(cv_tv(D0,10)),
        printed_67_58_simple_pool_correct_counts=possible_correct(D0,'67.58'),
        printed_67_58_unweighted_10fold_macro_examples=macro_ref_examples(D0,10,'67.58'),
        english_stable_printed_count=77,cohort_stable_count=COHORT['稳定'],
        english_printed_77_pct_if_n397=rnd(100*77/D0),legal_synthetic_route=legal_synthetic_routes)
def chi2(data):
    rs=list(map(sum,data)); cs=list(map(sum,zip(*data))); n=sum(rs)
    return sum((o-e)**2/e for i,row in enumerate(data) for j,o in enumerate(row) if (e:=rs[i]*cs[j]/n)>0)
def tail_even(x,df):
    return math.exp(-x/2)*sum((x/2)**i/math.factorial(i) for i in range(df//2))
def quasicomplete(source):
    vals=[]
    # Demonstration on the printed marginal 3x2 table only, without recreating any patients.
    # Eta_R is held fixed for hearing-normal; the partial log likelihood rises when eta_R
    # in the abnormal group is decreased. Baseline class (stable) stays at eta=0.
    for t in (0,2,5,10,20,30):
        ln=0.; abnormal_p=None
        for j in (0,1):
            nr,ns,np=[r[j] for r in source]
            eta_p=math.log(np/ns)
            eta_r=math.log(source[0][0]/source[1][0])-(t if j else 0)
            lz=math.log1p(math.exp(eta_p)+math.exp(eta_r))
            ln+=nr*eta_r+np*eta_p-(nr+ns+np)*lz
            if j:abnormal_p=math.exp(eta_r-lz)
        vals.append(dict(increase_normal_contrast_by=t,loglik=rnd(ln),p_reversion_in_abnormal=float(format(abnormal_p,'.9g'))))
    assert all(x['loglik'] < y['loglik'] for x,y in zip(vals,vals[1:]))
    return vals
def verify_T4_logit():
    entries=[]
    for var,r0,r1 in T4:
        for endpoint,r in zip(('进展','逆转'),(r0,r1)):
            b,se,o,l,u=map(float,r)
            bb,sb,ob,lb,ub=map(print_box,r)
            lower=[math.exp(x-1.959963984540054*s) for x,s in itertools.product(bb,sb)]
            upper=[math.exp(x+1.959963984540054*s) for x,s in itertools.product(bb,sb)]
            entries.append(dict(term=var,endpoint=endpoint,published=r,
                 exp_beta=float(format(math.exp(b),'.12g')), exp_negative_beta=float(format(math.exp(-b),'.12g')),
                 exp_beta_matches_printed=intersects(ob,tuple(map(math.exp,bb))),
                 exp_negative_beta_matches_printed=intersects(ob,tuple(math.exp(-x) for x in bb[::-1])),
                 ordinary_lower_marginally_matches=intersects(lb,(min(lower),max(lower))),
                 ordinary_upper_marginally_matches=intersects(ub,(min(upper),max(upper)))))
    return dict(rows=entries,exp_beta_compatible_count=sum(x['exp_beta_matches_printed'] for x in entries),
                printed_CDR_one_point_decrease_progression_OR=rnd(1/.220),
                printed_CDR_one_point_decrease_progression_CI=[rnd(1/.525),rnd(1/.092)],
                hearing_progression_negative_beta_WaldCI=[rnd(math.exp(-.390+z*.470)) for z in (-1.959963984540054,1.959963984540054)],
                hearing_reversion_SE_implied_by_printed_CI_span=float(format(math.log(6.544/6.542)/(2*1.959963984540054),'.12g')))
def likelihood():
    dl,du=print_box(str(DEV)); al,au=print_box(str(AIC));bl,bu=print_box(f'{BIC:.3f}')
    admiss=[]
    for k in range(1,101):
        if not intersects((dl,du),(al-2*k,au-2*k)):continue
        for n in range(1,2001):
            if intersects((dl,du),(al-2*k,au-2*k),(bl-k*math.log(n),bu-k*math.log(n))):
                admiss.append([k,n])
    def null(a):
        n=sum(a); d=-2*sum(c*math.log(c/n) for c in a)
        r=1-math.exp((DEV-d)/n)
        return dict(n=n,counts=a,null_deviance=rnd(d),parameters26_BIC_at_printed_deviance=rnd(DEV+26*math.log(n)),
                    CoxSnell=rnd(r),Nagelkerke=rnd(r/(1-math.exp(-d/n))),McFadden=rnd(1-DEV/d))
    return dict(published={'D':DEV,'AIC':AIC,'BIC':BIC,'CoxSnell':.605,'Nagelkerke':.686,'McFadden':.435},
                feasible_k_n_with_three_decimal_rounding=admiss,full_candidate=null(list(COHORT.values())),
                corrected_hearing_only_candidate=null(list(map(sum,HEAR))),search_n_inclusive=[1,2000],search_k_inclusive=[1,100])
def hearing():
    rs=list(map(sum,HEAR))
    c0,c1=map(sum,zip(*HEAR))
    def z(a,b):return 2*math.sqrt(1/a+1/b)
    variants=[]
    for m in range(5):
        h=[[120+m,4-m],*HEAR[1:]]
        variants.append(dict(four_other_reversions_to_normal=m,chi2_if_all_four_assigned=rnd(chi2(h)),
                             zero_cell_persists=(m==4),information_SE_floor=rnd(z(c0+m,c1+4-m))))
    return dict(table2=HEAR,recorded_n=sum(rs),outside_printed_two_hearing_cells=[a-b for a,b in zip(COHORT.values(),rs)],
                number_wearing_hearing_aids=sum(r[0] for r in T2['佩戴助听器'][0]),
                SE_published=.001, SE_largest_rounding_compatible=.0015,
                ordinary_SE_floor_if_at_most_397_with_intercept=rnd(4/math.sqrt(397)),
                ordinary_SE_floor_using_table2_topline=rnd(z(c0,c1)),
                plausible_recodings_of_four_missing_aggregate_cells=variants,
                matching_full_chi2_recodings=[v for v in variants if round(v['chi2_if_all_four_assigned'],3)==21.143],
                likelihood_paths=dict(printed_hearing_cells=quasicomplete(HEAR),
                                      refilled_124_normal=quasicomplete([[124,0],*HEAR[1:]])))
def controls():
    out={}
    for name,(a,x,p) in T2.items():
        q=chi2(a);df=2*(len(a[0])-1);pv=tail_even(q,df)
        out[name]=dict(published_chi2_P=[x,p],n=sum(map(sum,a)),df=df,counts=a,computed_chi2=rnd(q),
                         computed_P=float(format(pv,'.9g')),chi2_matches_three_places=round(q,3)==float(x),
                         p_matches=(pv<.001 if p.startswith('<') else round(pv,3)==float(p)))
    return out

def normalize(text):
    n=unicodedata.normalize("NFKC",text).translate(str.maketrans({'−':'-','–':'-','—':'-','\xad':''}))
    return re.sub(r'\s+','',n)
def parse_tables(data):
    for tt in re.findall(r'<table(?=\s|>)[^>]*>.*?</table>',data.decode('utf8'),re.S|re.I):
        yield [[' '.join(unescape(re.sub(r'<[^>]+>','',cell)).split())
                for cell in re.findall(r'<t[dh](?:\s[^>]*)?>(.*?)</t[dh]>',r,re.S|re.I)]
               for r in re.findall(r'<tr[^>]*>(.*?)</tr>',tt,re.S|re.I)]
def check_primary(raw):
    ebook=normalize(unescape(re.sub(r'<[^>]+>','',raw['ebook-52.html'].decode('utf-8-sig'))))
    for anchor in ('120（100.00）0','150（84.75）27（15.25）','88（91.67）8（8.33）','21.143'):
        assert normalize(anchor) in ebook, anchor
    h=raw['article.html']
    th=list(parse_tables(h))
    t1=next(t for t in th if t[0] and '多个二分类' in t[0])
    assert t1[1]==NAMES
    for i,(m,row) in enumerate(T1.items(),2):
        found=t1[i][1:]
        assert [F(x) for x in found]==[F(x) for x in row],m
    t3=next(t for t in th if ['变量','赋值','变量','赋值'] in t)
    assert ['矫正听力','0=正常，1=异常','CDR得分','实测值'] in t3
    t4=next(t for t in th if t and t[0][:4]==['转归','因素','β','SE'])
    match=[]
    for r in t4:
        if len(r)<16:continue
        l=([r[3],r[4],r[7],r[8]],[r[12],r[13],r[16],r[17]]) if len(r)==18 else (
            [r[2],r[3],r[6],r[7]],[r[10],r[11],r[14],r[15]])
        if all(re.fullmatch(r'-?\d+(?:\.\d+)?',rr[0]) and '，' in rr[-1] for rr in l):
            match.append(tuple(x[:-1]+x[-1].strip('（）').split('，') for x in l))
    assert match==[(a,b) for _,a,b in T4],len(match)
    word=normalize(unescape(re.sub(r'<[^>]+>','',h.decode('utf8'))))
    for term in ('至少随访2次','十折交叉验证','67.58%','478.587','530.587','634.170','CDR得分降低','1.063','-21.148'):
        assert normalize(term) in word,term
    pdf=raw['published-layout.pdf']
    out=subprocess.run(['pdftotext','-layout','-','-'],input=pdf,capture_output=True,check=True).stdout.decode('utf8').split('\f')
    assert len([a for a in out if a.strip()])==7
    p=[normalize(s) for s in out]
    for k,terms in {
        0:['10.12114/j.issn.1007-9572.2021.02.103','397例MCI患者','124例','177例','96例','24%','eachyear'],
        1:['77（44.58%）','2005-2019'],
        2:['84.38','十折交叉验证','0.9130.6470.9020.8920.7190.499'],
        3:['120（100.00）0','150（84.75）27（15.25）','88（91.67）8（8.33）','21.143'],
        4:['478.587','530.587','634.170','CDR得分降低'],
        5:['0.3900.4700.6910.4060.677','-21.1480.001','-1.5140.44411.6400.0010.220']
    }.items():
        for e in terms:assert normalize(e) in p[k],(k+1,e)
def authenticate(args):
    manifest=json.loads(SOURCE.read_text())
    def read(key):
        m=manifest['frozen_files'][key]
        if args.raw_dir:
            d=(args.raw_dir/key).read_bytes()
        else:
            for attempt in range(2):
                try:
                    with urlopen(Request(m['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=17) as r:d=r.read()
                    break
                except OSError:
                    if attempt:raise
        if not key.endswith('.html'):assert hashlib.sha256(d).hexdigest()==m['sha256'],key
        return key,d
    with concurrent.futures.ThreadPoolExecutor() as t:
        raw=dict(t.map(read,['article.html','published-layout.pdf','figure1.png','ebook-52.html']))
    assert raw['figure1.png'][:8]==b'\x89PNG\r\n\x1a\n'
    check_primary(raw)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group()
    g.add_argument('--online',action='store_true')
    g.add_argument('--raw-dir',type=Path)
    a=p.parse_args()
    if a.online or a.raw_dir:authenticate(a)
    result=dict(Table1_working_points=performance(),likelihood_n=likelihood(),
                corrected_hearing=hearing(),Table4_checks=verify_T4_logit(),Table2_positive_controls=controls())
    print(json.dumps(result,ensure_ascii=False,indent=2))
if __name__=='__main__':
    main()
