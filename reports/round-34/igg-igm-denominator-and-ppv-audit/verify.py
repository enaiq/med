#!/usr/bin/env python3
"""Reproduce a published-vector and integer-rate diagnostic audit. Outputs aggregates."""
import argparse
from collections import Counter, defaultdict
from decimal import Decimal, ROUND_HALF_UP
from hashlib import sha256
import io
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import fitz
import numpy as np
from openpyxl import load_workbook
from scipy.stats import chi2_contingency, fisher_exact

S = json.loads(Path(__file__).with_name('sources.json').read_text())
W = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'


def inputs(folder):
    out = {}
    for key, m in S['frozen'].items():
        if folder:
            raw=(folder/key).read_bytes()
        else:
            request=Request(m['url'],headers={'User-Agent':'published-research-audit/1.0'})
            with urlopen(request,timeout=75) as f:
                raw=f.read()
        assert sha256(raw).hexdigest()==m['sha256'],key
        out[key]=raw
    return out


def plain(el):
    return ' '.join(''.join(el.itertext()).split())


def di(s):
    return Decimal(str(s).replace('%','').strip())


def candidates(p,n):
    # Published two-decimal percent: exact half-up rounding; at these denominators one numerator at most.
    k=int((p*n/100).to_integral_value(rounding=ROUND_HALF_UP))
    return k if (Decimal(100*k)/n).quantize(Decimal('.01'),rounding=ROUND_HALF_UP)==p else None


def possible(vals, max_n):
    return [n for n in range(1,max_n+1) if all(candidates(p,n) is not None for p in vals)]


def matches(vals,n):
    return sum(candidates(p,n) is not None for p in vals)


def table1(j):
    t=next(x for x in j.findall('.//table-wrap') if x.findtext('label')=='Table 1')
    rows=[[plain(c) for c in r] for r in t.findall('.//tr')]
    m=[[int(re.search(r'\d+',x).group()) for x in rows[2][i:i+3]] for i in [1,5,9]]
    g={k:rows.index(next(r for r in rows if r[0]==k)) for k in ['IMD','PMD','Stage','Lesion number','Smoke','Alcohol']}
    sizes={}
    for key in ['IMD','PMD']:
        data=rows[g[key]+1:g[key]+4]
        sizes[key]=[{'known_bins_cases':[int(r[c]) for r in data[:2]],
                     'known_bins_BLD':[int(r[c+1]) for r in data[:2]],
                     'missing_cases':int(data[2][c]),'missing_BLD':int(data[2][c+1]),
                     'printed_p':data[0][c+3]} for c in [1,5,9]]
    stages=[[int(r[i]) for r in rows[g['Stage']+1:g['Stage']+4]] for i in [1,5,9]]
    assert m==[[58,30,24],[342,150,193],[234,100,115]] and stages[0]==[20,20,18]
    return {'cohorts_cases_BLD_NHC':m,'stages_0_IA_IB':stages,**sizes}


def stage_strip(p):
    d=p.get_drawings()
    words=list(set(q[:5] for q in p.get_text('words')))
    labels=[q for q in words if q[4]=='Stage' and q[1]<p.rect.height*.16]
    assert len(labels)==1
    k=labels[0]
    y=(k[1]+k[3])/2
    cells=[q for q in d if q['type']=='f' and q['rect'].height<10
           and q['rect'].y0<y<q['rect'].y1 and 0<q['rect'].x0<k[0]]
    cells.sort(key=lambda r:r['rect'].x0)
    counts={}; swatches={}
    for t in words:
        if t[4]!='Stage' or t[0]<p.rect.width*.75 or not(200<t[1]<350):continue
        labs=[u[4] for u in words if u[0]>t[2] and abs(u[1]-t[1])<.6 and u[4] in {'0','IA','IB'}]
        if not labs:continue
        assert len(labs)==1
        yy=(t[1]+t[3])/2
        colors=[q['fill'] for q in d if q['type'] in {'f','fs'}
                and abs((q['rect'].y0+q['rect'].y1)/2-yy)<3
                and 0<t[0]-q['rect'].x1<9 and 3<q['rect'].width<14 and 3<q['rect'].height<14]
        assert len(colors)==1
        swatches[labs[0]]=colors[0]
    assert set(swatches)=={'0','IA','IB'}
    for k,col in swatches.items():
        counts[k]=sum(max(abs(a-b) for a,b in zip(col,x['fill']))<.015 for x in cells)
    known=sum(counts.values())
    # First colour-coded subjects are the early LUAD column band; controls have gray stage.
    coloured=[x for x in cells if any(max(abs(a-b) for a,b in zip(col,x['fill']))<.015 for col in swatches.values())]
    assert coloured==cells[:known]
    layer={'vector_stage_colors_rgb':{s:[round(v,6) for v in c] for s,c in swatches.items()},
           'stage_boxes':len(cells),'case_boxes':known,'control_gray_boxes':len(cells)-known,
           'cancer_stage_boxes':counts}
    strip_y=cells[0]['rect'].y0
    assert all(abs(c['rect'].y0-strip_y)<.07 for c in cells)
    layer['strip_y0_pt']=round(strip_y,4)
    return layer


def table_s1(z, upper):
    zz=ZipFile(io.BytesIO(z.read('Table S1.docx')))
    t=ET.fromstring(zz.read('word/document.xml')).find('.//'+W+'tbl')
    rows=[[''.join(q.text or '' for q in c.iter(W+'t')).strip() for c in r.findall(W+'tc')]
          for r in t.findall(W+'tr')]
    d=defaultdict(list); cited=0
    for row in rows[1:]:
        typ,contr=row[4],row[3]
        if typ.lower()=='reported':
            cited+=1
            continue
        d[(typ,contr)].append([di(row[6]),di(row[7])])
    w={}
    for typ in ['IgG','IgM']:
        k=[x for a,v in d.items() if a[0]==typ for x in v]
        n=possible([x[0] for x in k],upper)
        assert len(n)==1
        hs=Counter(candidates(row[0],n[0]) for row in k)
        by_comp={}
        for (u,c),v in d.items():
            if u!=typ:continue
            ctl={'BLD':30,'NHC':24,'Control':54}[c.split(' vs. ')[1]]
            counts=Counter(candidates(r[0],n[0]) for r in v)
            by_comp[c]={'n_data_rows':len(v),'known_control_n':ctl,'known_control_specificity_match':matches([r[1] for r in v],ctl),
                        'sensitivity_hits':dict(counts)}
        w[typ]={'new_rows':len(k),'all_match_at_denominators_up_to_58':n,
                'matches_printed_discovery_58':matches([x[0] for x in k],upper),
                'published_true_positive_count_histogram':dict(hs),'by_comparison':by_comp}
        if typ=='IgM':
            needed=min(i for i in range(upper+1) if Decimal(100*i)/upper>Decimal('7.5'))
            w[typ]['to_stay_above_7p5_at_fixed_threshold_n58']={
                'passes_with_all_unshown_cases_negative': sum(n for k,n in hs.items() if k>=needed),
                'requires_1_positive_among_unshown_cases': hs[needed-1],
                'requires_2_positives_among_unshown_cases': hs[needed-2],
                'minimum_tp_to_pass_at_n58':needed}
    return {'n_non_new_cited':cited, 'total_candidate_rows':len(rows)-1,'by_isotype':w}


def table_s2(z):
    a=load_workbook(io.BytesIO(z.read('Table S2.xlsx')),read_only=True,data_only=True)
    rows=list(a.active.values)[2:]
    groups=defaultdict(list)
    for r in rows:
        groups[r[8].split(' vs. ')[1]].append((di(r[5])*100,di(r[6])*100))
    x={}
    for g,n in {'BLD':150,'NHC':193,'Control':343}.items():
        v=groups[g]
        x[g]={'n_rows':len(v),'sensitivity_matches_342':matches([b for a,b in v],342),
              'specificity_matches_reported_n':matches([a for a,b in v],n),
              'single_printed_specificity_percentage':float(v[0][0])}
    paired=[n for n in range(1,194)
            if matches([a for a,b in groups['NHC']],n)==len(groups['NHC'])
            and matches([a for a,b in groups['Control']],n+150)==len(groups['Control'])]
    return {'n_rows':len(rows),'unique_antigen_ids':len({x[0] for x in rows}),
            'unique_antigen_isotype_pairs':len({(x[0],x[7]) for x in rows}),
            'groups':x,'allowed_joint_NHC_n_and_combined_n':[[n,n+150] for n in paired],
            'matching_integer_numerators_by_joint_solution':{
              str(n):{'NHC':candidates(groups['NHC'][0][0],n),
                      'BLD':candidates(groups['BLD'][0][0],150),
                      'combined':candidates(groups['Control'][0][0],n+150)} for n in paired}}


def fig5(p):
    words=sorted(set(w[:5] for w in p.get_text('words')),key=lambda a:(a[1],a[0],a[4]))
    sens=[di(w[4]) for w in words if 183<w[0]<191 and 485<w[1]<685 and w[4].endswith('%')]
    spec=[di(w[4]) for w in words if 140<w[0]<151 and 485<w[1]<685 and w[4].endswith('%')]
    assert len(sens)==len(spec)==20
    raws=sorted(set((q[0],q[4]) for q in words if 335<q[0]<500 and 520<q[1]<620 and re.fullmatch(r'\d{2}\.\d{2}',q[4])))
    assert len(raws)==8,raws
    vals=[di(v) for x,v in raws]
    assert vals==list(map(di,['47.27','79.17','52.00','71.13','62.90','87.88','53.92','78.20']))
    return {'sensitivity_percentages_in_printing_order':[float(x) for x in sens],
            'sensitivity_all_match_n_up_to_449':possible(sens,449),
            'sensitivity_matches_234':matches(sens,234),
            'sensitivity_counts_if_n235':[candidates(s,235) for s in sens],
            'specificity_matches_100_BLD':matches(spec[:10],100),
            'specificity_matches_115_NHC':matches(spec[10:],115)},vals


def ppv_solutions(v, max_size=334):
    ans=[]
    s=[]
    for p in v:
        s.append({(c,n) for n in range(1,max_size+1) if (c:=candidates(p,n)) is not None})
    for a in sorted(s[0]):
        for b in sorted(s[1]):
            for c in sorted(s[2]):
                x=(a[0]+b[0]+c[0],a[1]+b[1]+c[1])
                if x in s[3] and x[1]<=max_size and x[0]<=234 and x[1]-x[0]<=100:
                    ans.append([a,b,c,x])
    return ans


def pm_tests(t):
    ans={}
    for key in ['IMD','PMD']:
        vals=t[key][-1]
        a=[vals['known_bins_cases'],vals['known_bins_BLD']]
        ans[key]={'matrix_known':a,'pearson_p':float(f'{chi2_contingency(a,correction=False).pvalue:.9g}'),
                  'yates_p':float(f'{chi2_contingency(a,correction=True).pvalue:.9g}'),
                  'fisher_two_sided':float(f'{fisher_exact(a).pvalue:.9g}')}
    return ans


def roc_check(p):
    ds=p.get_drawings()
    out={}
    for typ,(x0,x1) in {'BLD':(126,260),'NHC':(365,499)}.items():
        paths=[d for d in ds if len(d['items'])==512 and abs(d['rect'].x0-x0)<1 and abs(d['rect'].x1-x1)<1]
        assert len(paths)==51
        groups=defaultdict(list)
        aucs=[]
        for i,d in enumerate(paths):
            assert all(l[0]=='l' for l in d['items'])
            a=np.array([(q.x,q.y) for q in [d['items'][0][1]]+[l[2] for l in d['items']]])
            # Serialize little-endian floats for a platform-stable exact path hash.
            groups[sha256(a.astype('<f8').tobytes()).hexdigest()].append(i+1)
            x=(a[:,0]-min(a[:,0]))/np.ptp(a[:,0])
            y=(max(a[:,1])-a[:,1])/np.ptp(a[:,1])
            aucs.append(float(np.trapezoid(y[::-1],x[::-1])))
        same={k:v for k,v in groups.items() if len(v)>1}
        assert list(same.values())==[[1,2]]
        def legend_key_presence(col):
            return any(d['color']==col and d['rect'].width<7 and d['rect'].height<2
                       and x0<d['rect'].x0<x1+15 and 350<d['rect'].y0<412 for d in ds)
        keys=[legend_key_presence(h['color']) for h in paths]
        assert all(keys) and paths[0]['color']==paths[-1]['color'] and len({p['color'] for p in paths[1:]})==50
        out[typ]={'paths_rendered':len(paths),'unique_paths':len(groups),
                  'plotting_underlay_duplicates':same,'underlay_color_repeats_last_path_color':True,
                  'distinct_colors_in_paths_2_through_51':len({p['color'] for p in paths[1:]}),
                  'drawn_smooth_auc_mean_min_max':[round(float(v),9) for v in [
                              np.mean(aucs[1:]),min(aucs[1:]),max(aucs[1:])]]}
    return out


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source-dir',type=Path)
    d=inputs(ap.parse_args().source_dir)
    j=ET.fromstring(d['lu.xml'])
    t=table1(j)
    z=ZipFile(io.BytesIO(d['lusupp.zip']))
    p=fitz.open(stream=d['lu.pdf'],filetype='pdf')
    q=fitz.open(stream=z.read('FigureS2.pdf'),filetype='pdf')
    a=stage_strip(p[4]); b=stage_strip(q[0])
    assert a['case_boxes']==38 and b['case_boxes']==58
    assert a['control_gray_boxes']==b['control_gray_boxes']==54
    figure5,vals=fig5(p[9])
    base=ppv_solutions(vals[::2]); both=ppv_solutions(vals[1::2])
    assert len(base)==1 and len(both)==2
    ref=base[0]
    ppv={'baseline_LDCT_solutions_as_TP_all_positive':base,
         'combined_solutions_as_TP_all_positive':both,
         'baseline_false_positive_by_bin_and_total':[b-a for a,b in ref],
         'combined_true_positive_delta_by_bin_and_total':[[u[0]-v[0] for u,v in zip(k,ref)] for k in both],
         'combined_false_positive_delta_by_bin_and_total':[[u[1]-u[0]-(v[1]-v[0]) for u,v in zip(k,ref)] for k in both],
         'published_elisa_BLD_with_IMD':sum(t['IMD'][-1]['known_bins_BLD']),
         'limit_subjects':334}
    result={'doi':S['doi'],'table1':t, 'figure2_IgM':a,'figureS2_IgG':b,
            's1_discovery':table_s1(z,58),'s2_focused':table_s2(z),
            'figure5c':figure5,'figure5d':ppv,'figure5b_rendering_control':roc_check(p[9]),
            'table1_categorical_p_check':pm_tests(t)}
    print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
