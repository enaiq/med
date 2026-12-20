#!/usr/bin/env python3
"""Reproduce publication-level CINSARCULATOR comparisons (aggregate inputs only)."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from itertools import combinations, permutations
import json
from math import erfc, exp, log, sqrt
from pathlib import Path
import re
import statistics
import subprocess
from urllib.request import Request, urlopen
from xml.etree.ElementTree import fromstring
from zipfile import ZipFile

Z = 1.959963984540054
NS = {'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
SOURCE = Path(__file__).resolve().with_name('sources.json')
C = ['dark', 'cyan', 'orange', 'red']


def q(x):
    return round(x, 9)


def bounds(published):
    nd = len(published.partition('.')[2])
    eps = .5 * 10**(-nd)
    v = float(published)
    return v-eps, v+eps


def wald_p(beta, se):
    return erfc(abs(beta)/(sqrt(2)*se))


def p_cells(hr, lo, hi):
    """Range of model-based two-sided Wald P with independently rounded HR/endpoints."""
    eq = [(a, b, tuple(map(log, bounds(s)))) for (a,b),s in zip(
        [(1,0), (1,-Z), (1,Z)], [hr,lo,hi])]
    lines = [(a,b,u) for a,b,es in eq for u in es]
    rat = []
    for (a,b,e),(c,d,f) in combinations(lines,2):
        det = a*d-b*c
        if not det:
            continue
        beta,se = (e*d-b*f)/det, (a*f-e*c)/det
        if se>0 and all(l-1e-12<=u*beta+v*se<=h+1e-12 for u,v,(l,h) in eq):
            rat.append(wald_p(beta,se))
    return [min(rat),max(rat)] if rat else None


def p_contains(r,p):
    if r is None or not p:
        return False
    m = re.fullmatch(r'\s*(<)?\s*(\d*\.\d+)\*{0,3}\s*',p)
    if not m:
        return False
    if m[1]:
        return r[0] < float(m[2])
    a,b = bounds(m[2])
    return a<=r[1] and b>=r[0]


def cox_checks(manifest):
    rows = {}
    for t,row,end,block,ref,lbl,d0,d1,h,lo,hi,p in manifest['cox_inputs']:
        se=(log(float(hi))-log(float(lo)))/(2*Z)
        lim=(log(bounds(hi)[1])-log(bounds(lo)[0]))/(2*Z)
        floor=sqrt(1/d0+1/d1)
        cumulative=sqrt(4/(d0+d1))
        mag=max(map(lambda x:abs(log(x)),bounds(h)))
        nominal_p_min=wald_p(mag,floor)
        p_range=p_cells(h,lo,hi)
        rows[(t,row)]=dict(table=t,source_row=row,endpoint=end,block=block,
            comparison=[ref,lbl],events=[d0,d1],published_hr_ci_p=[h,lo,hi,p],
            central_se=q(se),max_se_after_rounding=q(lim),
            total_events_only_floor=q(cumulative),event_allocation_se_floor=q(floor),
            upper_se_to_allocation_floor=q(lim/floor),
            min_nominal_information_multiple=q((floor/lim)**2),
            below_allocation_floor=lim<floor,below_total_events_only_floor=lim<cumulative,
            strong_se_deficit_at_least_25pct=lim<.75*floor,
            minimum_ordinary_wald_p_if_same_events=q(nominal_p_min),
            p_support_from_reported_hr_ci=[q(u) for u in p_range] if p_range else None,
            reported_p_matches_own_hr_ci=p_contains(p_range,p))
    def swappos(key0,key1):
        a,b = rows[key0],rows[key1]
        return [a['max_se_after_rounding']>=b['event_allocation_se_floor'],
            b['max_se_after_rounding']>=a['event_allocation_se_floor']]
    def swapp(key0,key1):
        a,b = rows[key0],rows[key1]
        return [p_contains(a['p_support_from_reported_hr_ci'],b['published_hr_ci_p'][3]),
                p_contains(b['p_support_from_reported_hr_ci'],a['published_hr_ci_p'][3])]
    severe = [x for x in rows.values() if x['strong_se_deficit_at_least_25pct']]
    assert len(rows)==38 and len(severe)==8
    assert [k for k,v in rows.items() if v['below_allocation_floor'] and not v['strong_se_deficit_at_least_25pct']]==[(2,3),(2,22),(3,12)]
    assert swapp((3,35),(3,36))==[True,True]
    assert not rows[3,35]['reported_p_matches_own_hr_ci'] and not rows[3,36]['reported_p_matches_own_hr_ci']
    assert swappos((3,12),(3,13))==[True,True]
    assert not rows[3,12]['below_total_events_only_floor']
    return dict(rows=list(rows.values()), checked_rows=len(rows), event_floor_flags=sum(x['below_allocation_floor'] for x in rows.values()),
                strong_flags=len(severe),
                strong_ids=[[v['table'],v['source_row']] for v in severe],
                severe_max_se_over_floor_range=[min(x['upper_se_to_allocation_floor'] for x in severe),max(x['upper_se_to_allocation_floor'] for x in severe)],
                MFS_S3_depth_swapping_whole_HR_CI_P_blocks_makes_SE_bounds_compatible=swappos((3,12),(3,13)),
                OS_S3_depth_swapping_P_values_makes_Wald_intervals_compatible=swapp((3,35),(3,36)))


def color(rgb):
    r,g,b=rgb
    if r<75 and 45<g<145 and 60<b<170 and b>g:
        return 'dark'
    if r<90 and g>142 and b>178 and b>g:
        return 'cyan'
    if r>190 and 92<g<190 and b<90:
        return 'orange'
    if r>145 and g<100 and b<105:
        return 'red'
    return None


def figure_from_pixels(data,panel_records,expected_y,use_ocr):
    from PIL import Image,ImageOps
    fig=Image.open(BytesIO(data)).convert('RGB')
    assert fig.size==(2048,2398)
    for panel,v in panel_records.items():
        y1,y0=v['y']
        scan=range(int(y1)-12,int(y0)+8)
        coordinates={c:[] for c in C}
        for x in v['x']:
            for y in scan:
                k=color(fig.getpixel((x,y)))
                if k:
                    coordinates[k].append(y)
        med=[statistics.median(coordinates[k]) if coordinates[k] else None for k in C]
        if panel=='B':
            # At month 60 the dark curve is covered by cyan at their shared 0.875 plateau.
            assert med[0] is None and med[1] is not None
            med[0]=med[1]
        assert med==expected_y[panel], (panel,med)
        if use_ocr:
            digits=fig.crop(v['crop']).convert('L')
            if panel=='B':
                digits=digits.point(lambda x: 0 if x<140 else 255).resize((4*digits.width,4*digits.height))
            else:
                digits=digits.resize((212,756))
            digits=ImageOps.expand(digits,border=24,fill=255)
            b=BytesIO()
            digits.save(b,'PNG')
            a=subprocess.run(['tesseract','stdin','stdout','--psm','6','-c',
                'tessedit_char_whitelist=0123456789'], input=b.getvalue(), capture_output=True,check=True).stdout
            numbers=list(map(int,re.findall(rb'\d+',a)))
            assert numbers==v['visual_risk_at0'], (panel,numbers)


def figures(manifest):
    panel=manifest['figure_panel_coordinates']
    results={}
    orders={}
    y=manifest['five_year_y_display_support']
    for lab,N,idx in [('A',0,1),('B',0,2),('C',1,1),('D',1,2)]:
        table=manifest['figure_groups'][N]['table5']
        y1,y0=panel[lab]['y']
        obs=[(y0-h)/(y0-y1) for h in y[lab]]
        risk=panel[lab]['visual_risk_at0']
        fit=[]
        for perm in permutations(range(4)):
            if all(risk[i]==table[r][0] and abs(obs[i]-table[r][idx])<=.008
                   for i,r in enumerate(perm)):
                fit.append([r+1 for r in perm])
        results[lab]=dict(histo=manifest['figure_groups'][N]['label'], endpoint=('MFS' if idx==1 else 'OS'),
            legend_order=manifest['figure_groups_order'], legend_risk=[v[0] for v in table],
            source_image_risk_at0=risk, pixel_exact_x_at_60_candidates=panel[lab]['x'],
            pixel_median_y_at_60=y[lab], image_5year_curve_probabilities=[q(f) for f in obs],
            published_table5_prob_in_legend_order=[v[idx] for v in table],
            permutations_match_both_at0_and_5year=fit,
            four_group_logrank_P={'A':.201, 'B':.002, 'C':.035, 'D':.173}[lab])
        orders[lab]=set(tuple(f) for f in fit)
    assert (orders['A'] & orders['B'])=={(1,2,3,4)}
    assert orders['C']==orders['D']=={(1,3,4,2)}
    return dict(S2_panels=results, UPS_common_permutation=list(orders['A']&orders['B']),
             leiomyosarcoma_common_permutation=list(orders['C']&orders['D']),
             tolerance_absolute_curve_probability=.008,
             Fig1_actual_group={'C':'high','D':'low-intermediate','E':'high','F':'low-intermediate'},
             Fig1_printed_caption_group={'C':'high','D':'high','E':'low-intermediate','F':'low-intermediate'},
             Fig1_actual_MFS=['C','D'], Fig1_actual_OS=['E','F'],
             FigS2C_P_035_printed_in_fig_caption_analysis='omnibus log-rank on the four groups',
             same_number_035_in_article_body='c-index comparison with CINSARC alone, leiomyosarcoma MFS')


def verify_primary(raw, manifest, use_ocr):
    j=fromstring(raw['PMC9198343.1.xml'])
    p=lambda s:' '.join(''.join(s.itertext()).split())
    n=' '.join(p(s) for s in j.findall('./body/p'))
    assert '81/227' in n and '122/227' in n
    assert '0.035' in n and '0.023' in n
    assert 'merged these two categories' in n
    caps=[p(s) for s in j.findall('.//fig/caption')]
    c0=next(c for c in caps if 'SARCULATOR alone (A, B)' in c)
    assert 'SARCULATOR high (C, D)' in c0 and 'or intermediate (E, F)' in c0
    with ZipFile(BytesIO(raw['CAC2-42-563-s001.docx'])) as f:
        doc=fromstring(f.read('word/document.xml'))
    par=lambda e:' '.join(''.join(v.text or '' for v in x.findall('.//w:t',NS)).strip()
         for x in e.findall('.//w:p',NS)).strip()
    T=[[[par(c) for c in tr.findall('w:tc',NS)] for tr in t.findall('w:tr',NS)] for t in doc.findall('.//w:tbl',NS)]
    assert len(T)==6 and [len(t) for t in T]==[54,49,47,9,26,13]
    content=' '.join(' '.join(i.text or '' for i in item.findall('.//w:t',NS)) for item in doc.findall('.//w:p',NS))
    for k in ('relapse, death or last patient contact', 'entire population', 'Cox regression'):
        assert k in content,k
    for t,row,end,block,ref,lbl,d0,d1,h,lo,hi,pv in manifest['cox_inputs']:
        q=T[t-1][row]
        assert q[2]==lbl and int(q[4])==d1 and q[8]==pv,(t,row,q)
        assert re.findall(r'\d+\.\d+',q[7])==[h,lo,hi],(t,row,q)
        k=max(i for i in range(row) if T[t-1][i][1])
        assert T[t-1][k][1]==block
        ep=max(i for i in range(row) if T[t-1][i][0])
        assert T[t-1][ep][0]==end
        assert T[t-1][k+1][2]==ref and int(T[t-1][k+1][4])==d0
    for g in manifest['figure_groups']:
        assert g['table5']==[[int(T[4][k][3]),float(T[4][k][4].split()[0]),
            float(T[4][k][6].split()[0])] for k in g['rows']]
    assert T[4][22][5]=='0.035*' and T[4][22][7]=='0.173'
    for cells, E in [((21,22,23,24),81),((45,46,47,48),122)]:
        assert sum(int(T[1][i][3]) for i in cells)==227
        assert sum(int(T[1][i][4]) for i in cells)==E
    if use_ocr:
        from PIL import Image,ImageOps
        g=Image.open(BytesIO(raw['CAC2-42-563-g001.jpg']))
        assert g.size==(534,531)
        for lab,crop in {'C':(0,196,130,223),'D':(128,196,271,223),'E':(271,196,405,223),'F':(412,196,534,223)}.items():
            im=g.crop(crop).convert('L')
            im=ImageOps.expand(im.resize((im.width*5,im.height*5)),border=15,fill=255)
            p0=BytesIO()
            im.save(p0,'PNG')
            s0=subprocess.run(['tesseract','stdin','stdout','--psm','6'],input=p0.getvalue(),
                capture_output=True,check=True).stdout.decode().lower()
            assert ('high' in s0 if lab in 'CE' else 'intermediate' in s0), (lab,s0)
    figure_from_pixels(raw['CAC2-42-563-s002.jpg'],manifest['figure_panel_coordinates'],
        manifest['five_year_y_display_support'],use_ocr)


def grab(manifest,where):
    m=manifest['frozen_files']
    def get(item):
        k,v=item
        if where:
            b=(where/k).read_bytes()
        else:
            with urlopen(Request(v['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=15) as a:
                b=a.read()
        assert len(b)==v['bytes'] and sha256(b).hexdigest()==v['sha256'],k
        return k,b
    with ThreadPoolExecutor() as pool:
        return dict(pool.map(get,m.items()))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group()
    g.add_argument('--online',action='store_true',help='Authenticate/re-read released source docs and image')
    g.add_argument('--raw-dir',type=Path,help='Authenticate/re-read original source files offline')
    p.add_argument('--ocr',action='store_true',help='With source authentication, verify figure-count transcriptions with Tesseract')
    a=p.parse_args()
    manifest=json.loads(SOURCE.read_text(encoding='utf8'))
    if a.online or a.raw_dir:
        verify_primary(grab(manifest,a.raw_dir),manifest,a.ocr)
    e=manifest['endpoints']
    o=dict(figure_evidence=figures(manifest), cox_interval_evidence=cox_checks(manifest),
        events=dict(published=e, MFS_events_if_including_every_death_min=e['OS'],
            reported_shortfall_under_composite=e['OS']-e['MFS'],
            no_subject_level_claim=True))
    print(json.dumps(o,ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
