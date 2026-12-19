#!/usr/bin/env python3
"""Audit the numeric tables of three Chinese versions of record."""
from fractions import Fraction as F
from concurrent.futures import ThreadPoolExecutor
import hashlib
import itertools
import json
import re
import subprocess
import unicodedata
from urllib.request import Request, urlopen

URL = {
    'Zeng':'https://xhyxzz.pumch.cn/cn/article/pdf/preview/10.12290/xhyxzz.2022-0096.pdf',
    'Ding': ('https://www.cjig.cn/rc-pub/front/front-article/download/55162779/lowqualitypdf/'
             'Classification%20of%20breast%20pathological%20images%20based%20on%20multiscale%20information%20interaction%20and%20fusion.pdf'),
    'Zhao': ('https://www.cjig.cn/rc-pub/front/front-article/download/36216206/lowqualitypdf/'
             '%E8%9E%8D%E5%90%88%E7%A9%BA%E9%97%B4%E7%9B%B8%E5%85%B3%E6%80%A7%E7%89%B9%E5%BE%81%E7%9A%84%E4%B9%B3%E8%85%BA%E7%BB%84%E7%BB%87%E7%97%85%E7%90%86%E5%85%A8%E5%88%87%E7%89%87%E5%88%86%E7%B1%BB.pdf'),
}
SHA = {
    'Zeng':'92dc8e07c993dac2fc8b45a76ccedddaeecc9e0178e18737dc9c03380b756688',
    'Ding':'11aa38a51144faadb3bc30e7fa54805d3782c419ea088a16fe76b994cc1d3a96',
    'Zhao':'8cc15e1634b4f1cea22b1c46042d1c2e9645e16b3110c10d192fa00fe1116423',
}

# Figure/source values are manually transcribed from the above hash-locked PDFs.
ZENG = {
  "1": [
    [
      "1",
      0.8431,
      0.7288
    ],
    [
      "2",
      0.8437,
      0.7296
    ],
    [
      "3",
      0.8479,
      0.736
    ],
    [
      "4",
      0.845,
      0.7316
    ],
    [
      "5",
      0.8423,
      0.7276
    ],
    [
      "6",
      0.8419,
      0.7269
    ]
  ],
  "2": [
    [
      ".1",
      0.8445,
      0.7309
    ],
    [
      ".2",
      0.8473,
      0.7351
    ],
    [
      ".5",
      0.8469,
      0.7344
    ],
    [
      ".8",
      0.8471,
      0.7347
    ],
    [
      "1",
      0.8479,
      0.736
    ]
  ],
  "3": [
    [
      "CE+CE",
      0.8411,
      0.7258
    ],
    [
      "CE+FW",
      0.8415,
      0.7263
    ],
    [
      "FW+FW",
      0.8425,
      0.7279
    ],
    [
      "FW+DWF",
      0.8438,
      0.7298
    ],
    [
      "DWF+DWF",
      0.8479,
      0.736
    ]
  ],
  "4/5": {
    "S": [
      [
        0.596,
        0.641,
        0.648,
        0.728,
        0.803,
        0.836,
        0.841,
        0.849,
        0.853,
        0.859,
        0.868
      ],
      [
        0.425,
        0.472,
        0.48,
        0.573,
        0.671,
        0.719,
        0.727,
        0.739,
        0.745,
        0.753,
        0.767
      ]
    ],
    "SC": [
      [
        0.685,
        0.722,
        0.731,
        0.831,
        0.835,
        0.839,
        0.844,
        0.854,
        0.855,
        0.86,
        0.871
      ],
      [
        0.522,
        0.566,
        0.578,
        0.692,
        0.718,
        0.724,
        0.731,
        0.746,
        0.748,
        0.755,
        0.773
      ]
    ]
  },
  "6/7": {
    "transfer": [
      [
        0.619,
        0.626,
        0.674,
        0.724,
        0.803,
        0.839,
        0.866
      ],
      [
        0.449,
        0.456,
        0.509,
        0.568,
        0.671,
        0.723,
        0.764
      ]
    ],
    "multi_task": [
      [
        0.626,
        0.634,
        0.654,
        0.751,
        0.812,
        0.829,
        0.853
      ],
      [
        0.456,
        0.464,
        0.487,
        0.601,
        0.683,
        0.708,
        0.743
      ]
    ],
    "multiple_instance": [
      [
        0.583,
        0.611,
        0.636,
        0.712,
        0.8,
        0.834,
        0.857
      ],
      [
        0.412,
        0.44,
        0.467,
        0.553,
        0.667,
        0.716,
        0.751
      ]
    ],
    "proposed": [
      [
        0.685,
        0.722,
        0.731,
        0.831,
        0.835,
        0.855,
        0.871
      ],
      [
        0.522,
        0.566,
        0.578,
        0.692,
        0.718,
        0.748,
        0.773
      ]
    ]
  }
}
DING = [[31108,31296,62404,7818,7824,15642],
        [31188,31303,62491,7738,7817,15555],
        [31054,31293,62347,7872,7827,15699],
        [31054,31285,62339,7872,7835,15707],
        [31300,30303,62603,7626,7817,15443]]
ZHAO = {
'Table3 Max LSTM':['.900','.892','.961','.925'],
'Table3 Avg LSTM':['.931','.942','.951','.946'],
'Table3 Weight LSTM':['.944','.960','.951','.956'],
'Table3 Norm3 LSTM':['.963','.971','.971','.971'],
'Table3 WeightNorm3 LSTM':['.925','.933','.951','.942'],
'Table4 CNN-probmap-RF':['.875','.861','.961','.908'],
'Table4 CNN-Weight-Norm3-RF':['.950','.980','.942','.960'],
'Table4 CNN-RNN':['.944','.961','.951','.956'],
'Table4 proposed':['.963','.971','.971','.971'],
}


def get_native(x):
    label,url=x
    hdr={'User-Agent':'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/131.0.0.0 Safari/537.36'}
    with urlopen(Request(url,headers=hdr),timeout=25) as r:
        raw = r.read()
    assert raw.startswith(b'%PDF') and hashlib.sha256(raw).hexdigest()==SHA[label]
    p = subprocess.run(['pdftotext','-layout','-','-'],input=raw,check=True,
                       stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    return label,({'bytes':len(raw),'sha256':SHA[label]},
                  unicodedata.normalize('NFKC',p.stdout.decode()).replace('\U001000b0','.'))


def gen_zeng():
    for label,t in ZENG.items():
        if isinstance(t,list):
            for row,d,j in t:
                yield label,row,F(str(d)),F(str(j)),F('.00005')
        else:
            levels={'4/5':[0,1,5,10,20,25,30,40,50,75,100],
                    '6/7':[0,1,5,10,20,50,100]}[label]
            for row,(ds,js) in t.items():
                for pct,d,j in zip(levels,ds,js):
                    yield label,f'{row}_{pct}pct',F(str(d)),F(str(j)),F('.0005')


def tcr(a):
    return 2*a/(1+a)


def dice():
    cs = []
    for pair,ll,d,j,eps in gen_zeng():
        dlow,dhigh=d-eps,d+eps
        jlow,jhigh=j-eps,j+eps
        sufficient=dlow<=tcr(jhigh)
        pooling=sufficient and dhigh>=tcr(jlow)
        cs.append({'tables':pair,'row':ll,'Dice':float(d),'IoU':float(j),
                   'macro_common_weights_compatible_upper_bound':sufficient,
                   'pooled_rounding_intervals_overlap':pooling,
                   'Dice_lower_exceeds_Jensen_upper_by':float(dlow-tcr(jhigh))})
    eps=F('.0005')
    dj_upper = tcr(F('.692')+eps)
    dj_lower = F('.831')-eps
    return {'rows':cs,'counts':{'pairs':len(cs),'over_macro_upper':
            sum(not x['macro_common_weights_compatible_upper_bound'] for x in cs),
            'pooled_compatible':sum(x['pooled_rounding_intervals_overlap'] for x in cs)},
            'p420_421_study_cohort_printed':{'CAMELYON_version':17,'center_count':2,
                                             'n_negative':100,'n_positive':110,
                                             'positive_train_WSI':90,'positive_test_WSI':20},
            '10pct':{'largest_concordant_Dice_given_IoU':float(dj_upper),
                     'minimum_required_average_IoU_given_Dice':float(dj_lower/(2-dj_lower)),
                     'reported_Dice_gain_over_segmentation':float(F('.831')/F('.728')-1),
                     'max_Dice_relative_gain_over_segmentation_same_weights':
                         float(dj_upper/(F('.728')-eps)-1),
                     'reported_IoU_gain_over_segmentation':float(F('.692')/F('.573')-1),
                     'reported_Dice_gain_over_multitask_baseline':float(F('.831')/F('.751')-1),
                     'max_Dice_relative_gain_over_multitask_same_weights':
                         float(dj_upper/(F('.751')-eps)-1),
                     'reported_IoU_gain_over_multitask_baseline':float(F('.692')/F('.601')-1)}}


def ding(text):
    for i,r in enumerate(DING,1):
        # Confirm the printed table row from its native PDF line, keeping thousands spaces.
        line=next(s for s in text.splitlines() if f'Fold-{i}' in s)
        ps=line.partition(f'Fold-{i}')[2]
        pairs=re.findall(r'(\d{1,2})\s+(\d{3})',ps)
        assert [int(a+b) for a,b in pairs]==r
    pool_neg=DING[0][0]+DING[0][3]
    pool_pos=DING[0][1]+DING[0][4]
    corrected=[r[:] for r in DING]
    corrected[4][1]=corrected[4][2]-corrected[4][0]
    all_eq=lambda rows: all(tn+yn==pool_neg and tp+yp==pool_pos and tn+tp==nt and yn+yp==nv
                            for tn,tp,nt,yn,yp,nv in rows)
    raw_row_issues=[i for i,(n,p,t,*_) in enumerate(DING,1) if n+p!=t]
    assert raw_row_issues==[5] and all_eq(corrected)
    assert sum(r[3] for r in corrected)==pool_neg and sum(r[4] for r in corrected)==pool_pos
    return {'table_rows_train_N_P_total_test_N_P_total':DING,'incompatible_train_sum_row':raw_row_issues,
            'fixed_pool_N_P':[pool_neg,pool_pos],'fold5_train_positive_from_total':corrected[4][1],
            'fold5_train_positive_from_pool':pool_pos-DING[4][4],
            'all_train_test_role_constraints_after_candidate_single_cell_edit':all_eq(corrected),
            'official_test_positive_WSI_in_paper_recropped_pool':48,
            'conditional_minimum_official_test_slide_by_train_fold_instances':48*4,
            'conditional_minimum_official_test_slides_in_at_least_one_train_fold':(48*4+4)//5}


def plausible(v, printed):
    return abs(v-F(printed))<=F('.0005')


def zhao(text):
    metrics = {}
    for key, v in ZHAO.items():
        matches=[]
        for tp,tn in itertools.product(range(104),range(58)):
            fp=57-tn
            fn=103-tp
            if (tp+fp)==0:
                continue
            acc,ppv,sens,f1=F(tp+tn,160),F(tp,tp+fp),F(tp,103),F(2*tp,2*tp+fp+fn)
            if plausible(acc,v[0]) and plausible(sens,v[2]):
                matches.append({'TP_FN_TN_FP':[tp,fn,tn,fp],
                                'exact':list(map(str,(acc,ppv,sens,f1))),
                                'nearest_closed_interval_match':[plausible(x,y) for x,y in zip((acc,ppv,sens,f1),v)],
                                'truncated_at_3_decimals_match':[F(y)<=x<F(y)+F('.001') for x,y in zip((acc,ppv,sens,f1),v)]})
        assert len(matches)==1
        metrics[key]=matches[0]
    assert re.search(r'包含\s*410\s*幅',text) and re.search(r'350\s*幅图像作为训练数据集,另外\s*160\s*幅作为',text)
    return {'stated_WSI_cohort':410,'train_total':350,'test_total':160,
            'test_true_positive_N':103,'test_true_negative_N':57,
            'N_implied_by_disjoint_temporal_split':510,'table3_4':metrics}


def main():
    with ThreadPoolExecutor(max_workers=len(URL)) as pool:
        d=dict(pool.map(get_native,URL.items()))
    print(json.dumps({'inputs':{k:e[0] for k,e in d.items()},
                      'Zeng':dice(),'Ding':ding(d['Ding'][1]),
                      'Zhao':zhao(d['Zhao'][1])},indent=2,ensure_ascii=False,sort_keys=True))


if __name__=='__main__':
    main()
