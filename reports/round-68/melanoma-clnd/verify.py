#!/usr/bin/env python3
"""Independent checks using published aggregates. Optional PDF and XML provenance checks."""
import argparse
import hashlib
from collections import Counter
from itertools import permutations
import json
import math
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

HERE=Path(__file__).resolve().parent
V=json.loads((HERE/'source-values.json').read_text())
P=argparse.ArgumentParser()
P.add_argument('--raw-dir',type=Path,help='original files named as in sources.json (needs pdftotext, pymupdf, Pillow)')
a=P.parse_args()

def perc(k,n): return 100*k/n

def qchi(x,df):
    u=x/2
    s=.5 if df%2 else 1.
    q=math.erfc(math.sqrt(u)) if df%2 else math.exp(-u)
    while s<df/2:
        q+=math.exp(-u)*u**s/math.gamma(s+1)
        s+=1
    return q

def chi(rows):
    sums=list(map(sum,rows)); cols=list(map(sum,zip(*rows))); n=sum(sums)
    vals=[[(rr*cc/n) for cc in cols] for rr in sums]
    x=sum((i-e)**2/e for row,ex in zip(rows,vals) for i,e in zip(row,ex) if e)
    df=(len(rows)-1)*(len(cols)-1)
    return {'chi2':x,'df':df,'p':qchi(x,df)}

def fisher(rows):
    [[x,b],[c,d]]=rows
    f=x+b; g=c+d; p=x+c;n=f+g
    denom=math.comb(n,p)
    q=lambda k: math.comb(f,k)*math.comb(g,p-k)
    cutoff=q(x)
    return sum(q(i) for i in range(max(0,p-g),min(p,f)+1) if q(i)<=cutoff)/denom

def taux(y,y1,y0): return 100*(y0-y)/(y0-y1)

def roi_percent(s):
    Y=V['zou_pixels']
    return [[taux(v,Y['y100'],Y['y0']) for v in sorted(s[c],reverse=True)] for c in ('negative','positive')]

def invert_display(vals):
    return [1/vals[0],1/vals[2],1/vals[1]]

zou,lin,hu,zhong,c,mslt,d=(V[k] for k in ('zou','lin','hu','zhong','crystal','mslt_initial','decog'))
assert zou['n']==hu['n']==zhong['source']
L,R,M=hu['clark']
candidates=[]
for j in range(len(L)):
    lp=[s+(i==j) for i,s in enumerate(L)]
    for rp in permutations(R):
        if list(map(sum,zip(lp,rp)))==zou['clark_totals']:
            candidates.append({'left_increment_row_zero_based':j,'left':lp,'right':list(rp),'test':chi([lp,rp])})
assert len(candidates)==1 and round(candidates[0]['test']['p'],3)==hu['clark_p']
shared=['primary_site','thickness','tnm_stage','age','n_categories','therapy_grouped','acral_cutaneous']
n_shared=sum(len(zou[k]) for k in shared)+4 # sex, separate ulceration yes, SLN-positive
assert all(zou[k]==hu[k] for k in shared)
assert all(zou[k]==hu[k] for k in ('male','female','ulceration'))
assert zou['sl_positive']==hu['sl_status'][1]
assert sum(hu['biopsy_count'])==zou['n'] and hu['biopsy_count']==[216,165]
pooled,am,cm=lin['station_table']
c_repair=[i-j for i,j in zip(pooled,am)]
clause=V['zou_pixels']
pixels={}
for t,s in clause['samples'].items():
    intervals=roi_percent(s)
    pixels[t]={'intervals_percent_negative_positive':intervals,'modes_percent_negative_positive':[taux(v,clause['y100'],clause['y0']) for v in s['mode']]}
for t,i in [('12',0),('24',1)]:
    assert abs(pixels[t]['modes_percent_negative_positive'][0]-zou['sl_neg_landmark_rfs_percent'][i])<.5
    assert abs(pixels[t]['modes_percent_negative_positive'][1]-zou['sl_pos_landmark_rfs_percent'][i])<.5
con=clause['conservative_17']
assert all(l[0]*.01>=k for l,k in zip(pixels['17']['intervals_percent_negative_positive'],con))
assert math.prod(con)>.5
assert c['one_basin']+c['two_basins']==c['observation_patients']
assert c['one_basin']+2*c['two_basins']==c['observed_basins']
cy=c['published_y']
jvals=[taux(cy[str(t)],cy['full'],cy['zero']) for t in (3,5,10)]
assert round(jvals[0],1)==83.2 and round(jvals[2],1)==80.2
assert sum(mslt['assigned'])==mslt['randomized']
assert sum(d['analysed'])==473
assert sum(d['randomized'])==483
fper=[perc(sum(zhong['male_by_arm']),zhong['n']),perc(zhong['dmax_below'],zhong['dmax_assessed']),perc(sum(zhong['nras_by_arm']),zhong['n'])]
branches=[
 chi(zhong['relapse']),
 chi([[3,28],[21,78]]),
 fisher([[3,28],[21,78]]),
 chi([[3,5],[21,18]]),
 fisher([[3,5],[21,18]])]
assert round(branches[0]['p'],3)==zhong['relapse_mode_p']

out={
 'zou':{'scope_count_residual':zou['source_size']-zou['source_cm']-zou['source_am_print'],'expected_acral_companion':lin['am'],
        'derived_percent_male_female_ulceration':[perc(zou[k],zou['n']) for k in ('male','female','ulceration')],
        'n1a_p_text_vs_figure_ratio':zou['n1a_p_fig']/zou['n1a_p_text'],
        'sl_micro_given_clnd_figure_p':zou['fig3_p'][-1],
        'median_at_17_months':{'colour_read':pixels,'pooled_KM_lower_bound':math.prod(con),'subgroups_count':[zou['sl_negative'],zou['sl_positive']]},
        'NSN_if_23_of_101':perc(23,101),'NSN_if_23_of_102':perc(23,102)},
 'hu':{'aligned_minimum_number_of_compared_cells':n_shared,'original_clark_test':chi([L,R]),'clark_actual_printed_sums':list(map(sum,(L,R,M))),
       'repaired_candidates':candidates,'sentinel_basin_missing_from_Hu':hu['n']-sum(hu['sentinel_basin']),
       'nonsln_total_explicit':sum(hu['nonsln']),'metastasis_subclass_exceeds_systemic_by':sum(hu['systemic_relapse_hi_arm_components'])-hu['systemic_relapse_hi_arm_total']},
 'lin':{'station_col_sums':list(map(sum,zip(am,cm))),'implied_cm_by_subtraction':c_repair,
        'printed_gaps': [p-x-y for p,x,y in zip(pooled,am,cm)],
        'printed_chi2_descriptive':chi([am,cm]),'transposition_chi2_descriptive':chi([am,c_repair])},
 'zhong':{'three_derived_overall_percent':fper,'nras_clnd_only_percent':perc(zhong['nras_by_arm'][1],zhong['arms'][1]),
          'one_mm_branch_risk_count':sum(zhong['fig3_dmax_risk_0']),'relapse_checks_3x2_then_2_pairs':branches,
          'subgroup_p_three_locations':[zhong[k] for k in ('abstract_p_acral_t4_ulcer','body_p_acral_t4_ulcer','fig3_p_acral_t4_ulcer')]},
 'crystal':{'figure_A_percent_at_3_5_10y':jvals,'published_5year_vs_graph_pct_diff':c['reported_rfs_at_3_5_10_percent'][1]-jvals[1],
            'ulceration_inverse':invert_display(c['ulceration_table3_forward']),
            'ulceration_lower_rounding_interval': [1/(3.89+.005),1/(3.89-.005)],
            'age_inverse_positive_control':invert_display(c['age_table3_forward']),
            'diameter_definition_effects':[c['threshold_table3'],c['relabelled_0point1_to_1_vs_above1']]},
 'trial_split':{'mslt_non_pp_by_arm':[x-y for x,y in zip(mslt['assigned'],mslt['per_protocol'])],
                'deco_screen_fraction_of_positive_both_versions':[perc(483,d[k]) for k in ('sl_positive_initial','sl_positive_final')],
                'deco_events_initial_and_final':[sum(d['initial_events']),sum(d['final_events'])],
                'deco_fig_p_and_abstract':[d['final_figure_DMFS'][-1],d['final_abstract_DMFS'][-1]]}
}

if a.raw_dir:
    import fitz
    from PIL import Image
    def compact(t):
        import unicodedata
        return re.sub(r'\s+','',unicodedata.normalize('NFKC',t).casefold())
    def pdf_text(p):
        return subprocess.check_output(['pdftotext','-layout',str(p),'-']).decode()
    def visible(p):
        from html import unescape
        h=p.read_text()
        return unescape(re.sub(r'<[^>]+>',' ',h))
    S=json.loads((HERE/'sources.json').read_text())
    check={}
    for row in S:
        f=a.raw_dir/row['file']
        assert f.is_file(),f
        if row.get('stable_sha256'):
            assert hashlib.sha256(f.read_bytes()).hexdigest()==row['sha256'],f
        t=pdf_text(f) if f.suffix=='.pdf' else visible(f) if f.suffix=='.html' else f.read_text() if f.suffix not in ('.png','.jpg') else ''
        norm=compact(t)
        misses=[x for x in row['anchors'] if compact(x) not in norm]
        assert not misses,(f.name,misses)
        check[f.name]={'anchors_pass':len(row['anchors']),'byte_check':row.get('stable_sha256',False)}
    hx=ET.parse(a.raw_dir/'hu-efetch.xml')
    tb=next(t for t in hx.findall('.//table-wrap') if 'Comparison of clinicopathological variables' in ''.join(t.find('caption').itertext()))
    trs=[[''.join(td.itertext()).strip() for td in q] for q in tb.findall('.//tr')]
    s=next(i for i,z in enumerate(trs) if z[0]=='Clark level')
    hrows=trs[s+1:s+7]
    assert [z[0] for z in hrows]==['I','II','III','IV','V','Unknown']
    assert [[int(re.search(r'\d+',j).group()) for j in z[1:4]] for z in hrows]==[list(w) for w in zip(L,R,M)]
    assert hrows[0][4]=='.462'
    with fitz.open(a.raw_dir/'crystal.pdf') as pdf:
        p=pdf[4]; draws=p.get_drawings()
        vector=next(z for z in draws if len(z['items'])==227 and 119<z['rect'].x0<121)
        tickx=[]
        for q in draws:
            w=q['rect']
            if len(q['items'])==1 and w.x0==w.x1 and 119<w.x0<302 and abs(w.y0-cy['zero'])<.005 and 1.8<w.height<2.1:
                tickx.append(w.x0)
        tickx=sorted(tickx)
        assert len(tickx)==12,tickx
        assert abs(vector['rect'].y0-cy['full'])<.005
        for k in (3,5,10):
            x=tickx[k]
            coord=[u.y for style,u,v in vector['items'] if style=='l' and u.y==v.y and min(u.x,v.x)<x<max(u.x,v.x)]
            assert len(coord)==1 and abs(coord[0]-cy[str(k)])<.005,(x,coord)
    with fitz.open(a.raw_dir/'zou.pdf') as pdf:
        p=pdf[clause['page_index']]
        pic=p.get_pixmap(matrix=fitz.Matrix(clause['scale'],clause['scale']),clip=fitz.Rect(*clause['clip']),alpha=False)
    im=Image.frombytes('RGB',(pic.width,pic.height),pic.samples)
    for kt,grp in clause['samples'].items():
        x=round(clause['x0']+int(kt)*(clause['x70']-clause['x0'])/70)
        for c0 in ['negative','positive']:
            counts=Counter()
            for xx in range(x-2,x+3):
                for y in range(66,270):
                    r,g,b=im.getpixel((xx,y))
                    if ((b-r>12 and g-r>5 and r<160) if c0=='negative' else (r-g>45 and r-b>42 and g<155)):
                        counts[y]+=1
            expected=grp[c0]
            assert abs(min(counts)-expected[0])<=3 and abs(max(counts)-expected[1])<=3,(kt,c0,counts)
    with Image.open(a.raw_dir/'decog-fig2.png') as im:
        assert im.size==(850,634) and hashlib.sha256(im.convert('RGB').tobytes()).hexdigest()=='035a0bb49ddcecf437f011d4b5e5d5994f4008c68cb4c531a6c236a02ff49cb1'
    with Image.open(a.raw_dir/'hu-fig2.jpg') as im:
        assert im.size==(709,251)
        him=im.convert('RGB')
    cm=V['sl_number_cross_article']
    with fitz.open(a.raw_dir/'zou.pdf') as pdf:
        p=pdf[6]
        px3=p.get_pixmap(matrix=fitz.Matrix(cm['zou_scale'],cm['zou_scale']),clip=fitz.Rect(*cm['zou_figure2_clip']),alpha=False)
    zim=Image.frombytes('RGB',(px3.width,px3.height),px3.samples)
    def read_upper_curve(rgb,axis,mt,which):
        x0,s,yhi,ylo=axis
        x=round(x0+s*mt)
        ys=[]
        for X in range(x-1,x+2):
            for y in range(yhi-1,ylo+1):
                r,g,b=rgb.getpixel((X,y))
                if ((b-r>10 and g-r>4 and r<170) if which=='b' else (r-g>36 and r-b>33 and g<155)):
                    ys.append(y)
        return taux(Counter(ys).most_common(1)[0][0],yhi,ylo)
    cross={}
    for k,m in cm['panels'].items():
        z=[read_upper_curve(zim,m['zou_axis'],t,'r') for t in m['months']]
        h=[read_upper_curve(him,m['hu_axis'],t,'b') for t in m['months']]
        assert max(abs(x-y) for x,y in zip(z,h))<1.5,(k,z,h)
        cross[k]={'months':m['months'],'zou_percent':z,'hu_percent':h}
    out['raw_cross_article_upper_curve']=cross
    out['raw_checks']=check
print(json.dumps(out,ensure_ascii=False,indent=2))
