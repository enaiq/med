#!/usr/bin/env python3
"""Audit public, aggregate chart/table values in CMJ doi:10.1097/CM9.0000000000003575."""
import argparse
import hashlib
import io
import itertools
import json
import math
import re
from pathlib import Path
from urllib.request import urlopen

import fitz
import numpy as np
from lxml import etree
from PIL import Image
from scipy.optimize import brentq
from scipy.stats import beta, norm

SCHEMA = Path(__file__).with_name('sources.json')
PANEL = {
    'retro': {'xref': 22, 'n': 104, 'dca': (1446.5, 2318., 455.5, 883.),
              'roc': (93.5, 677.5, 652.5, 68.5), 'brier': (.1484, .1140, .1605),
              'ci': ((.833, .747, .899), (.884, .807, .939), (.835, .750, .901))},
    'pros': {'xref': 27, 'n': 179, 'dca': (1508.5, 2289., 372.5, 793.),
             'roc': (102.5, 618.5, 557.5, 41.5), 'brier': (.2098, .1919),
             'ci': ((.755, .685, .816), (.832, .769, .884))},
}
MODEL = ('ResNet18', 'VGG11', 'ConvNeXt v2', 'Swin Transformer v2')
AUCR = re.compile(r'(\d\.\d{3}) \((\d\.\d{3})[—–-](\d\.\d{3})\)')
Q = .0005


def obtain(spec, path):
    if path:
        raw = Path(path).read_bytes()
    else:
        with urlopen(spec['url'], timeout=45) as f:
            raw = f.read()
    assert hashlib.sha256(raw).hexdigest() == spec['sha256'], spec['url']
    return raw


def clean(cell):
    return ' '.join(''.join(cell.itertext()).split())


def rows(root, table):
    return [[clean(z) for z in tr.xpath('./td')]
            for tr in root.xpath(f"//table-wrap[@id='{table}']//tr[td]")]


def beta_endpoint(a, n, endpoint):
    x = n * a
    return float(beta.ppf(.025 if endpoint == 0 else .975, x + endpoint, n - x + 1 - endpoint))


def compatible_interval(triple, n):
    a, clo, chi = triple
    l, h = a - Q, a + Q
    low, high = [l], [h]
    for j, endpoint in enumerate((clo, chi)):
        ql, qh = (beta_endpoint(a_, n, j) for a_ in (l, h))
        if endpoint - Q > qh or endpoint + Q < ql:
            return None
        if endpoint - Q > ql:
            low.append(brentq(lambda a_: beta_endpoint(a_, n, j) - endpoint + Q, l, h))
        if endpoint + Q < qh:
            high.append(brentq(lambda a_: beta_endpoint(a_, n, j) - endpoint - Q, l, h))
    return (max(low), min(high)) if max(low) <= min(high) else None


def ci_scan(values, n0):
    matched = {n: sum(compatible_interval(t, n) is not None for t in values)
               for n in range(30, 251)}
    intervals = [compatible_interval(t, n0) for t in values]
    assert all(intervals)
    ranks = {}
    for factor, caption in ((1, 'no_ties'), (2, 'half_ties_allowed')):
        score = {}
        for k in range(1, n0):
            d = factor * k * (n0 - k)
            score[k] = sum(math.ceil(l*d-1e-10) <= h*d+1e-10 for l, h in intervals)
        ranks[caption] = {
            'full_match_class_sizes': [k for k,c in score.items() if c == len(values)],
            'max_matches': max(score.values()),
            'sizes_at_max': [k for k,c in score.items() if c == max(score.values())],
        }
    return {
        'n_search_inclusive': [30, 250], 'printed_triples': len(values),
        'all_compatible_n': [n for n,total in matched.items() if total == len(values)],
        'counts_near_reported': {str(n): matched[n] for n in range(n0-2,n0+3)},
        'rank_lattice_at_reported_n': ranks,
    }


def check_p(root):
    out = {}
    for t in ('T2', 'T3'):
        misses = []
        count = 0
        controlled = {}
        for rr in rows(root, t):
            if len(rr) != 9:
                continue
            controlled[rr[0]] = 0
            for k, (z_s, p_s) in enumerate(zip(rr[1::2], rr[2::2])):
                count += 1
                z = float(z_s)
                p_left = float(2 * norm.sf(z + .00005))
                p_right = float(2 * norm.sf(z - .00005))
                if p_s.startswith('<'):
                    p = float(p_s[1:])
                    ok = p_left < p
                else:
                    p = float(p_s)
                    ok = p_left <= p + .00005 and p_right >= p - .00005
                if p < .05:
                    controlled[rr[0]] += 1
                if not ok:
                    misses.append({'row':rr[0], 'model': MODEL[k], 'printed_z':z_s, 'printed_p':p_s,
                                   'possible_normal_p': [round(p_left, 8), round(p_right, 8)]})
        out[t] = {'pairs': count, 'normal_compatible_pairs': count-len(misses),
                  'nonmatching': misses, 'p_below_05_by_row': controlled}
    return out


def run_groups(a):
    j = np.flatnonzero(np.diff(a) > 1)+1
    return [u for u in np.split(a,j) if len(u)]


def dca_trace(im, x0, x1, y0, y_per_unit, darkness):
    start, stop = [round(x0+p*(x1-x0)) for p in (.045,.235)]
    strip = im[:,start:stop]
    mask = (strip.max(2)<darkness) & (np.ptp(strip,axis=2)<28)
    xys = []
    for x in range(start,stop):
        ys = np.flatnonzero(mask[:,x-start])
        ys=ys[(ys>y0-y_per_unit*.34) & (ys<y0-10)]
        if 1 <= len(ys) <= 7:
            xys.append((x, np.median(ys)))
    return np.asarray(xys).T


def dca_fit(x, y, n, x0, x1, y0, s):
    p = (x-x0)/(x1-x0)
    scores = sorted((float(np.median(np.abs(y-(y0-s*(k/n-p)/(1-p))))), k) for k in range(1,n))
    return scores


def dca(im, setup):
    x0,x1,y0,s = setup['dca']
    n=setup['n']
    x,y=dca_trace(im,x0,x1,y0,s,110)
    scores=dca_fit(x,y,n,x0,x1,y0,s)
    checked = []
    # Jet-black line width and placement sensitivity; vary all four axis readings.
    for dark in (90,130):
        for dx0,dx1,dy0,ds in itertools.product((-1.,1.),repeat=4):
            xnew=(x0+dx0,x1+dx1,y0+dy0,s+4*ds)
            cx,cy=dca_trace(im,*xnew,dark)
            checked.append(dca_fit(cx,cy,n,*xnew)[:2])
    m=scores[0][1]
    b=m/n*(1-m/n)
    p=(x-x0)/(x1-x0)
    return {
        'x0_x1_y0_px_per_unit': list(setup['dca']),
        'fitted_threshold_window':[.045,.235], 'model_line_x_pixels':len(x),
        'event_count':m, 'non_event_count':n-m, 'prevalence':round(m/n,9),
        'median_continuous_prevalence_fit':round(float(np.median((1-p)*(y0-y)/s+p)),9),
        'top3_median_pixel_residual_and_counts':[[round(e,5),k] for e,k in scores[:3]],
        'geometry_and_dark_threshold_checks':len(checked),
        'event_count_choices_after_perturbation': sorted(set(z[0][1] for z in checked)),
        'min_runner_up_margin_px':round(min(z[1][0]-z[0][0] for z in checked),5),
        'constant_brier_at_observed_prevalence':round(b,9),
        'comparison':[{'printed_brier':x_, 'absolute_gain_vs_constant':round(b-x_,9),
                       'relative_gain_vs_constant':round(1-x_/b,9)} for x_ in setup['brier']],
    }


def roc_runs(im, limits, chroma, axis):
    x0,x1,y0,y1=limits
    r,g,b=im.transpose(2,0,1)
    mask=(b-r>chroma)&(g-r>chroma*.5)&(b-g>6)
    xstart=round(x0)+3
    ystart=round(y1)+4
    block=mask[ystart:round(y0)-round((y0-y1)*.15),xstart:round(x1)-1]
    scores=[max((len(z) for z in run_groups(np.flatnonzero(line))),default=0)
            for line in (block if axis=='y' else block.T)]
    scores=np.asarray(scores)
    out=[np.average(q,weights=scores[q])+(ystart if axis=='y' else xstart)
         for q in run_groups(np.flatnonzero(scores>=5))]
    return np.asarray(out)


def roc(im, setup, m):
    x0,x1,y0,y1=setup['roc']
    sizes=[m, setup['n']-m]
    summary={}
    for axis in ('y','x'):
        blocks=[]
        for cut in (27,36,45):
            px=roc_runs(im,setup['roc'],cut,axis)
            length=(y0-y1) if axis=='y' else (x1-x0)
            rates=(y0-px)/length if axis=='y' else (px-x0)/length
            errors=[np.abs(rates*k-np.round(rates*k))*length/k for k in sizes]
            blocks.append({'blue_chroma_min':cut, 'segments':len(px),
                           'median_abs_residual_px':{str(k):round(float(np.median(e)),5) for k,e in zip(sizes,errors)},
                           'p90_abs_residual_px':{str(k):round(float(np.quantile(e,.9)),5) for k,e in zip(sizes,errors)}})
        summary[axis]=blocks
    return {'x0_x1_y0_y1':list(setup['roc']), 'majority':sizes[1], 'minority':sizes[0], 'grid_fits':summary}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--xml')
    p.add_argument('--pdf')
    opt=p.parse_args()
    spec=json.loads(SCHEMA.read_text())['audit_input']
    root=etree.fromstring(obtain(spec['xml'],opt.xml))
    doc=fitz.open(stream=obtain(spec['pdf'],opt.pdf),filetype='pdf')
    table1=[]
    for row in rows(root,'T1'):
        for field in row:
            if m:=AUCR.fullmatch(field):
                table1.append(tuple(map(float,m.groups())))
    assert len(table1)==56
    out={'paper_doi':'10.1097/CM9.0000000000003575',
         'T1_auc_ci':ci_scan(table1,104), 'delong_normal_z_check':check_p(root)}
    for name,setup in PANEL.items():
        envelope=doc.extract_image(setup['xref'])['image']
        array=np.asarray(Image.open(io.BytesIO(envelope)).convert('RGB')).astype(np.int16)
        assert array.shape[1]==2343
        da=dca(array,setup)
        out[name]={'published_group_total':setup['n'],
                   'pdf_figure_sha256':hashlib.sha256(envelope).hexdigest(),
                   'decision_curve': da, 'roc_staircase':roc(array,setup,da['event_count']),
                   'auc_ci':ci_scan(setup['ci'],setup['n'])}
        out[name]['roc_grid_fit_for_other_dca_perturbation_counts']={
            str(k):roc(array,setup,k) for k in da['event_count_choices_after_perturbation']
            if k!=da['event_count']}
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()

