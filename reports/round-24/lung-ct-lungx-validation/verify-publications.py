#!/usr/bin/env python3
"""Check the two Chinese articles; requires pdftoppm (Poppler) and Python 3.9+."""
import collections
import hashlib
import json
import math
from fractions import Fraction as F
from html.parser import HTMLParser
import re
import statistics
import subprocess
import time
import urllib.error
import urllib.request

LI_PDF = 'https://fsxsj.tjh.com.cn/ch/reader/create_pdf.aspx?file_no=20210409&flag=1&journal_id=fsxsjzz&year_id=2021'
LI_SHA = 'feec7c6377b05506e181077cd1bff7049ae42e36360fd7b8b246ec333894b828'
JI_HTML = 'https://cjournal.hep.com.cn/2096-3807/CN/10.20267/j.issn.2096-3807.2026.16.011'
UA = ('Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 '
      'Chrome/131.0.0.0 Safari/537.36')


def get(url):
    request = urllib.request.Request(url, headers={'User-Agent':UA})
    with urllib.request.urlopen(request, timeout=25) as result:
        return result.read()


class Abstract(HTMLParser):
    value = ''
    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == 'meta' and attrs.get('name') == 'citation_abstract':
            self.value = attrs.get('content','')


def fig2_counts(pdf):
    args = ['pdftoppm','-f','4','-l','4','-r','300','-x','1120','-y','200',
            '-W','575','-H','150','-singlefile','-']
    data = subprocess.run(args,input=pdf,check=True,stdout=subprocess.PIPE).stdout
    typ, (width,height), maxv, pixels = data.split(b'\n',3)[0], \
        tuple(map(int,data.split(b'\n',3)[1].split())), \
        data.split(b'\n',3)[2],data.split(b'\n',3)[3]
    assert typ == b'P6' and maxv == b'255' and len(pixels) == 3*width*height
    def rgb(x,y):
        p = 3*(y*width+x)
        return tuple(pixels[p:p+3])
    signal = [statistics.mean(sum(rgb(x,y)) for y in range(65,145)) for x in range(width)]
    ridge = [0.0]*width
    for x in range(3,width-3):
        ridge[x] = statistics.mean(signal[x+dx] for dx in (-3,-2,2,3))-signal[x]
    groups = []
    for x_start,x_end in [(40,329),(331,538)]:
        trial = []
        # Reward dark vertical boundaries, penalize dark half-step positions.
        # The midpoint penalty rejects a subharmonic that only finds alternate lines.
        for columns in range(15,51):
            for x1 in range(x_start-1,x_start+3):
                for x2 in range(x_end-2,x_end+2):
                    d = (x2-x1)/columns
                    boundaries = [max(ridge[round(x1+i*d)+z] for z in (-1,0,1))
                                  for i in range(1,columns)]
                    midpoints = [max(ridge[round(x1+(i+.5)*d)+z] for z in (-1,0,1))
                                 for i in range(columns)]
                    trial.append((statistics.mean(boundaries)-statistics.mean(midpoints),
                                  columns,x1,x2))
        trial.sort(reverse=True)
        _, columns, _, _ = best = trial[0]
        competitor = next(q for q in trial if q[1]!=columns)
        # Class colors are independently read from the caption and the Figure 2 legend.
        centers = [int(x_start+(i+.5)*(x_end-x_start)/columns) for i in range(columns)]
        votes = []
        for yy in range(49,58):
            labels = []
            for x in centers:
                red,_,blue = rgb(x,yy)
                if red-blue > 15:
                    labels.append('malignant')
                elif blue-red > 15:
                    labels.append('benign')
                else:
                    labels.append('unclear')
            votes.append(collections.Counter(labels))
        assert all(c == votes[0] for c in votes) and not votes[0].get('unclear')
        groups.append({'columns':columns, 'counts':dict(votes[0]), 'row_replicates':len(votes),
                       'best_grid_margin':round(best[0]-competitor[0],3)})
    return groups


def scores(cm):
    tp, fn, tn, fp = cm
    nums = (tp+tn, tp, tn, tp, tn)
    denoms = (sum(cm),tp+fn,tn+fp,tp+fp,tn+fn)
    return [F(n,d) if d>0 else None for n,d in zip(nums,denoms)]


def matches(vals, labels, how='nearest'):
    width = [F(1,10**len(label.split('.')[-1])) for label in labels]
    if how=='nearest':
        return [v is not None and abs(v-F(label)) <= err/2
                for v,label,err in zip(vals,labels,width)]
    return [v is not None and F(label) <= v < F(label)+err
            for v,label,err in zip(vals,labels,width)]


def matrices():
    for p in range(1,26):
        for n in range(1,32):
            for tp in range(p+1):
                for tn in range(n+1):
                    yield (tp,p-tp,tn,n-tn)


def test_model(label, candidate, which):
    values = scores(candidate)
    result = {'fields':['accuracy','sensitivity','specificity','PPV','NPV'],
              'printed':label, 'matrix_order':['TP','FN','TN','FP'], 'candidate':candidate,
              'candidate_exact':[str(v) for v in values], 'new_values':[float(v) for v in values],
              'candidate_printed_nearest_match':matches(values,label),
              'candidate_printed_truncation_match':matches(values,label,how='truncate'),
              'exact_nearest_candidates_at_claimed_n56':[],
              'exact_nearest_candidates_at_n_up_to56':[],
              'nearest_at_least_four_of_five_n_up_to56':[]}
    for cm in which:
        got = matches(scores(cm),label)
        if all(got):
            result['exact_nearest_candidates_at_n_up_to56'].append(cm)
            if sum(cm)==56:
                result['exact_nearest_candidates_at_claimed_n56'].append(cm)
        if sum(got)>=4:
            result['nearest_at_least_four_of_five_n_up_to56'].append({'cm':cm, 'matched':got})
    return result


def auc_added_benign():
    old_p,old_n = 25,30
    old_half = [k for k in range(2*old_p*old_n+1)
                if abs(F(k,2*old_p*old_n)-F('.765')) <= F('0.0005')]
    new_p,new_n = old_p,old_n+1
    return {'old_positive_negative_pair_count':old_p*old_n,
            'old_possible_twice_pair_credit':old_half,
            'with_one_more_benign_fixed_scores':[
                float(F(min(old_half),2*new_p*new_n)),
                float(F(max(old_half)+2*old_p,2*new_p*new_n))]}


def check_ji():
    h = None
    for view in (JI_HTML, JI_HTML+'?viewType=abstract', JI_HTML+'?locale=zh_CN', JI_HTML):
        try:
            h = get(view)
            if b'citation_abstract' in h:
                break
        except (urllib.error.URLError,TimeoutError):
            time.sleep(0.35)
    if h is None:
        raise RuntimeError('Publisher abstract unavailable; retry or use a verified publisher snapshot')
    parser = Abstract()
    parser.feed(h.decode('utf-8',errors='strict'))
    abstract = parser.value
    cohort = re.search(r'LUNGx中\s*(\d+)\s*个肺结节为独立验证集\(\s*良性\s*(\d+)\s*个[，,]\s*恶性\s*(\d+)\s*个\s*\)', abstract)
    means = re.search(r'\(([\d.]+)±([\d.]+)\)个.*?\(([\d.]+)±([\d.]+)\)个.*?\(t\s*=\s*([\d.]+)',abstract)
    assert cohort and means
    n,b,m = map(int,cohort.groups())
    assert n == b+m
    a,d,c,e,t = (F(s) for s in means.groups())
    epsilon = F('.005')
    delta = a-c-2*epsilon
    largest_pair_se = d+e+2*epsilon
    largest_independent_se = math.hypot(float(d+epsilon),float(e+epsilon))
    return {'abstract_sha256':hashlib.sha256(abstract.encode()).hexdigest(),
            'external':{'n':n,'benign':b,'malignant':m},
            'mean_a':float(a),'mean_b':float(c),'plusminus_a':float(d),'plusminus_b':float(e),
            'printed_t':float(t),'min_difference_with_rounding':float(delta),
            'max_paired_SE_if_plusminus_are_SE':float(largest_pair_se),
            'minimum_abs_t_for_ordinary_common_scale_comparison':float(delta/largest_pair_se),
            'minimum_abs_t_for_paired_SD_n_at_least_2':float(delta/largest_pair_se)*math.sqrt(2),
            'minimum_abs_t_for_independent_SE':float(delta)/largest_independent_se,
            'minimum_abs_t_for_independent_SD_n_each_at_least_2':
                float(delta)/largest_independent_se*math.sqrt(2)}


def main():
    pdf = get(LI_PDF)
    assert hashlib.sha256(pdf).hexdigest()==LI_SHA
    fig2 = fig2_counts(pdf)
    left,right = [g['counts'] for g in fig2]
    # Majority-by-cluster orientation, independent of outcome rates in the prose.
    f2 = (right['malignant'],left['malignant'],left['benign'],right['benign'])
    # Native PDF p467 Figure 3b, row actual malignant then benign, columns
    # predicted benign then malignant: [[5,20],[21,9]].
    f3 = (20,5,21,9)
    assert (f2[0]+f2[1],f2[2]+f2[3]) == (f3[0]+f3[1],f3[2]+f3[3])
    possible = list(matrices())
    li = {
        'PDF_sha256':LI_SHA,'PDF_bytes':len(pdf),'stated_external_B_M':[31,25],
        'Figure_2_auto_grid':fig2, 'Figure_3b_manual_rows':[[5,20],[21,9]],
        'supervised_LASSO': test_model(['.745','.800','.700','.689','.808'],f3,possible),
        'supervised_Fisher_POE_ACC_MI': test_model(
            ['.636','.84','.467','.568','.778'],(21,4,14,16),possible),
        'Figure_2_unsupervised_majority_label': test_model(
            ['.686','.640','.679','.696','.679'],f2,possible),
        'conditional_AUC_bounds':auc_added_benign(),
    }
    print(json.dumps({'Li_2021':li,'Ji_2026':check_ji()},
                     indent=2,sort_keys=True,ensure_ascii=False))


if __name__ == '__main__':
    main()
