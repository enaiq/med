#!/usr/bin/env python3
"""Exact integer confusion-matrix and Clopper–Pearson calculation for two CAIDS publications."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import exp, fsum, lgamma, log, log1p, ceil
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

PAPER_JNCI = 'https://academic.oup.com/jnci/article/114/2/220/6362894'
PAPER_CN = 'https://cs.medjournals.cn/article/doi/full/10.3760/cma.j.cn112137-20231211-01344'
PAPER_CN_JATS = 'https://rs.yiigle.com/cmaid/1505806'
METRICS = ('ACC', 'SENS', 'SPEC', 'PPV', 'NPV', 'F1')
SITE = {
    # Positive/negative images: JNCI Results, preceding Table 1.
    # Accuracy/sensitivity/specificity/PPV/NPV and their 95% intervals: JNCI Table 2.
    'SZSH': (48, 639, [990, 875, 998, 977, 991], [[979, 996], [748, 953], [991,1000], [877,999], [980,997]]),
    'STCH': (175, 1364, [982, 977, 982, 877, 997], [[974,988], [943,994], [974,989], [822,920], [992,999]]),
    'AMUFH': (96, 349, [978, 958, 983, 939, 989], [[959,989], [897,989], [963,994], [871,977], [971,997]]),
    'NJFH': (328, 2753, [991, 951, 996, 963, 999], [[987,994], [922,972], [992,998], [936,981], [996,1000]]),
    # Independent consecutive add-on cohort, JNCI Results following Table 2.
    'SYSMH_2021_addon': (468, 222, [None, 996, 770, 901, 988],
                        [None, [958,1000], [709,824], [872,926], [959,999]]),
}
CN_N = 1091
CN_PRINTED = [None, 978, 542, 817, 923]


def mparts(tp, fn, tn, fp):
    return dict(zip(METRICS, (
        (tp+tn, tp+fn+tn+fp), (tp, tp+fn), (tn, tn+fp), (tp, tp+fp), (tn, tn+fn),
        (2*tp, 2*tp+fp+fn))))


def interval_rounds(numer, denom, milli):
    return milli is None or (denom > 0 and (milli*2-1)*denom <= numer*2000 < (milli*2+1)*denom)


def counts(n, target):
    if target is None: return range(n+1)
    return range(max(0, ((2*target-1)*n+1999)//2000), min(n, ((2*target+1)*n-1)//2000)+1)


def reconstruct(npos, nneg, values, ignore=()):
    for tp in counts(npos, None if 'SENS' in ignore else values[1]):
        for tn in counts(nneg, None if 'SPEC' in ignore else values[2]):
            a=(tp,npos-tp,tn,nneg-tn)
            pp=mparts(*a)
            if all(k in ignore or interval_rounds(*pp[k], target)
                   for k,target in zip(METRICS, values)):
                yield a


def pmf_log_constants(n, indexes):
    return [(j, lgamma(n+1)-lgamma(j+1)-lgamma(n-j+1)) for j in indexes]


def cp(k,n):
    def root(vals, increasing):
        a,b=0.0,1.0
        for _ in range(60):
            p=(a+b)/2
            if p in (0.0,1.0):break
            lp,lq=log(p),log1p(-p)
            f=fsum(exp(c+j*lp+(n-j)*lq) for j,c in vals)
            if (f < .025) == increasing: a=p
            else: b=p
        return (a+b)/2
    return [0.0 if k==0 else root(pmf_log_constants(n,range(k,n+1)),True),
            1.0 if k==n else root(pmf_log_constants(n,range(0,k+1)),False)]


def fit(name, pos, neg, numbered, cis):
    all_5=list(reconstruct(pos,neg,numbered))
    base=list(reconstruct(pos,neg,numbered,ignore=('NPV',)))
    assert len(base)==1
    prop=mparts(*base[0])
    d={}
    for k,(num,den) in prop.items():
        clo=cp(num,den) if k!='F1' else None
        i=METRICS.index(k)
        p=numbered[i] if i<len(numbered) else None
        ci=cis[i] if i<len(cis) else None
        hits=None if ci is None else [
            x+.0005 >= y >= x-.0005 for x,y in zip([a/1000 for a in ci],clo)]
        d[k]={'fraction_counts':[num,den], 'point':num/den,
              '95_CP':clo, 'printed': None if p is None else p/1000,
              'printed_95_CI':None if ci is None else [x/1000 for x in ci],
              'CP_limits_round_to_printed':hits}
    return {'P_N':[pos,neg],'matrices_all_printed_points':all_5,
            'matrices_except_NPV':base,'stats_from_base':d}


def chinese_jats(cache):
    local=cache/'cn-rs-article.html' if cache else None
    if local and local.is_file():
        h=local.read_text()
    else:
        with urlopen(Request(PAPER_CN_JATS,headers={'User-Agent':'Mozilla/5.0 open evidence verification'}),
                     timeout=60) as r:
            h=r.read(2_000_000).decode()
        if local:local.write_text(h)
    nuxt=h.split('window.__NUXT__=',1)[1].split('</script>',1)[0]
    for tok in re.findall(r'"(?:[^"\\]|\\.)*"',nuxt):
        try: s=json.loads(tok)
        except ValueError:continue
        if not s.startswith('<?xml'):continue
        x=ET.fromstring(s)
        t=x.find(".//table-wrap[@id='T1']")
        if t is None:continue
        rr=[[''.join(cell.itertext()).strip() for cell in r] for r in t.findall('.//tr')]
        assert rr[:2]==[['金标准','CAIDS'],['阳性','阴性']]
        assert rr[2][0]=='阳性' and rr[3][0]=='阴性'
        tp,fn=map(int,rr[2][1:])
        fp,tn=map(int,rr[3][1:])
        body=' '.join(''.join(x.find('body').itertext()).split())
        patients=re.search(r'术后病理提示(\d+)例为膀胱癌.*?有(\d+)例为内翻性乳头状瘤，(\d+)例为慢性炎症，(\d+)例为尿路上皮增生',body)
        n=re.search(r'获得了([\d ]+)个图片病例',body)
        assert patients and n
        assert '将视频转化为每帧图像进行验证' in body and '特异性可高达99%' in body
        assert '对纳入的照片进行准确率、灵敏度、特异度、阳性预测值、阴性预测值计算' in body
        return (tp,fn,tn,fp),int(n[1].replace(' ','')),list(map(int,patients.groups()))
    raise ValueError('publisher table unavailable')


def main():
    ap=ArgumentParser()
    ap.add_argument('--cache',type=Path)
    arguments=ap.parse_args()
    if arguments.cache:arguments.cache.mkdir(parents=True,exist_ok=True)
    src_matrix,src_n,src_pat=chinese_jats(arguments.cache)
    assert sum(src_pat)==101 and src_n==CN_N
    cn = [m for P in range(1,CN_N) for m in reconstruct(P,CN_N-P,CN_PRINTED)]
    pn = [m for P in range(1,101) for m in reconstruct(P,101-P,CN_PRINTED)]
    assert cn==[src_matrix] and not pn
    pp=mparts(*cn[0])
    tp,fn,tn,fp=cn[0]
    target=Q(99,100)
    needed=max(0,ceil(target*fp/(1-target))-tn)
    print(json.dumps({
        'sources':{'JNCI_Figures_and_Results':PAPER_JNCI,'Chinese_article_full':PAPER_CN,
                   'Chinese_article_index':'https://pubmed.ncbi.nlm.nih.gov/38901984/', 'Chinese_article_full_embedded_JATS':PAPER_CN_JATS},
        'Chinese_video_paper':{
            'patient_pathology_categories':dict(zip(('bladder_cancer','inverted_papilloma','chronic_inflammation','urothelial_hyperplasia'),src_pat)),
            'publisher_table_1_TP_FN_TN_FP':src_matrix,
            'number_of_patients':101,'number_of_selected_video_stills':CN_N,
            'printed_rates_in_screenshot_panel':{k:None if val is None else val/1000
                                                 for k,val in zip(METRICS,CN_PRINTED)},
            'compatible_single_frame_matrices_TP_FN_TN_FP':cn,
            'compatible_at_101_independent_units':pn,
            'rates_from_unique_still_matrix':{k:a/b for k,(a,b) in pp.items()},
            'extra_all_TN_needed_for_exact_99_percent_when_FP_fixed':needed,
        },
        'JNCI_cohorts':{n:fit(n,*args) for n,args in SITE.items()},
    },indent=2,sort_keys=True))
if __name__=='__main__':main()
