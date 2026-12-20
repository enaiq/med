#!/usr/bin/env python3
"""R100: reproduce aggregate publication relationships from exact originals."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import unicodedata

import fitz
import numpy as np
from lxml import html

HERE = Path(__file__).resolve().parent
MANIFEST = tuple(json.loads((HERE / 'sources.json').read_text(encoding='utf-8'))['sources'])
DASHES = str.maketrans(dict.fromkeys('‐‑‒–—−', '-'))


def normalize(s):
    return unicodedata.normalize('NFKC', s).translate(DASHES).replace('\xad', '')


def compact(s):
    return ' '.join(normalize(s).split())


def dense(s):
    return re.sub(r'\s+', '', normalize(s))


def all_present(s, tokens):
    assert all(t in s for t in tokens), [t for t in tokens if t not in s]


def group(pattern, text):
    m = re.search(pattern, text)
    assert m, pattern
    return m.groups()


def read_source(folder, s, download=False):
    p = folder / s['file']
    if download and not p.exists():
        subprocess.run(['curl', '-fLsS', '--retry', '2', '--max-time', '100',
                        s['download'], '-o', str(p)], check=True)
    b = p.read_bytes()
    assert len(b) == s['bytes'] and sha256(b).hexdigest() == s['sha256'], s['file']
    return s['id'], b


def file_doc(b):
    assert b.startswith(b'%PDF-')
    return fitz.open(stream=b, filetype='pdf')


def coords(v):
    return [round(float(x), 4) for x in v]


def figure_crossings(doc):
    """Read the displayed plots (not patient times); color identities read in legend."""
    p = doc[9]
    ids = sorted([i for i in p.get_image_info(xrefs=True) if i['bbox'][1] < 100],
                 key=lambda i: i['bbox'][0])
    assert len(ids) == 2
    out = {}
    for panel, info, colors in zip('AB', ids, [('red', 'purple'), ('purple', 'red')]):
        x, y, u, v = info['bbox']
        paths = [d['rect'] for d in p.get_drawings() if len(d['items']) == 1]
        # True PDF tick marks, without basing coordinates on the text's bounding box.
        xx = sorted(q.x0 for q in paths if x < q.x0 < u and 181 < q.y0 < 183
                    and q.width < .01 and 2.1 < q.height < 2.5)
        yy = sorted(q.y0 for q in paths if x-2 < q.x0 < x+1
                    and q.height < .01 and 2.1 < q.width < 2.5 and 85 < q.y0 < 184)
        assert len(xx) == 6 and len(yy) == 5, (xx, yy)
        assert np.max(np.abs(np.diff(xx) - np.mean(np.diff(xx)))) < .01
        assert np.max(np.abs(np.diff(yy) - np.mean(np.diff(yy)))) < .01
        a = fitz.Pixmap(fitz.csRGB, fitz.Pixmap(doc, info['xref']))
        rgb = np.frombuffer(a.samples, dtype=np.uint8).reshape(a.height, a.width, 3).astype(int)
        px = x + (np.arange(a.width) + .5) * (u-x)/a.width
        py = y + (np.arange(a.height) + .5) * (v-y)/a.height
        times = (px - xx[0]) * 120 / (xx[-1] - xx[0])
        r, g, b = rgb.transpose(2, 0, 1)
        masks = {'red': (r-g>45) & (r-b>45),
                 'purple': (b-g>35) & (b-r>10) & (r-g>0)}
        near50 = np.abs(py[:, None] - yy[2]) < 1.10
        out[panel] = dict(xref=info['xref'], bbox_pdf_pt=coords((x,y,u,v)),
                          xy_native_pixels=[a.width, a.height], x_ticks_months=list(range(0,121,24)),
                          x_tick_pdf_pt=coords(xx), y50_pdf_pt=round(yy[2],4),
                          native_pixel_months=round(120*(u-x)/a.width/(xx[-1]-xx[0]),4),
                          half_band_pdf_pt=1.1, colors=dict(zip(('CRT','surgery_CT'),colors)),
                          color_band_months={})
        for arm, c in zip(('CRT','surgery_CT'), colors):
            # Search window 5–40 months retains the central descending portions only.
            cols = np.where(masks[c] & near50 & (times[None,:] >= 5)
                            & (times[None,:] <= 40))[1]
            assert len(cols), (panel, c)
            out[panel]['color_band_months'][arm] = [round(float(times[cols.min()]),2),
                                                    round(float(times[cols.max()]),2)]
    assert 25 < min(out['A']['color_band_months']['CRT']) < 26.3
    assert max(out['A']['color_band_months']['CRT']) < 30
    assert 30 < out['A']['color_band_months']['surgery_CT'][1] < 33
    assert 10 < out['B']['color_band_months']['CRT'][0] < 12
    return out


def domestic(doc):
    p = [normalize(i.get_text()) for i in doc]
    pt5, pt6, pt9, pt10 = p[4], p[5], p[8], p[9]
    all_present(dense(p[2]+p[3]), ['2006年1月-2023年6月','仅锁骨上淋巴结转移也归为LS',
                                  '2202251-5','最终纳入261例','统计到首次治疗失败模式的患者169例',
                                  '有远处转移的患者为131例','1例SCEC标本'])
    fig = compact(pt10)
    a1 = list(map(float, group(r'mCSS: (\d+\.\d+) months vs (\d+\.\d+) months', fig)))
    b1 = list(map(float, group(r'mPFS: (\d+\.\d+) months vs (\d+\.\d+) months', fig)))
    case = dense(pt6)
    q = re.escape
    chemo = '放化综合治疗组患者的中位PFS为'
    surg = '根治性手术+辅助化疗组患者的中位PFS为'
    M = r'(\d+\.\d+)个月\(95%CI:(\d+\.\d+)~(\d+\.\d+)\)'
    crt = list(map(float, group(q(chemo)+M+r',中位CSS为'+M,case)))
    op = list(map(float, group(q(surg)+M+r',中位CSS为'+M,case)))
    assert a1 == [26.3,31.0] and b1 == [crt[0],op[0]] and a1[1] == op[3]
    assert crt[3] < crt[4] and a1[0] == round((crt[4]+crt[5])/2,1)
    locations1 = ['Cervical','Upper thoracic','Middle thoracic','Lower thoracic','Overlap']
    baseline = [int(group(q(k)+r'\s+(\d+) \(',pt5)[0]) for k in locations1]
    loc = pt9.split('Tumor location\n',1)[1].split('Chemotherapy cycle\n',1)[0]
    stage = pt9.split('TNM stage\n',1)[1].split('Tumor length/cm',1)[0]
    def count_rows(s, keys):
        return [[int(t) for t in group(r'\n'+q(k)+(r'\n(\d+)')*4,s)] for k in keys]
    sites = count_rows(loc,['Cervial']+locations1[1:])
    stage_items = count_rows(stage,['I','II','III','IVA','IVB'])
    heads = [int(t) for t in re.findall(r'\(n=(\d+)\)',pt9.split('TNM stage\n',1)[0])]
    assert heads == [172,88,81,91,44,44], heads
    sums = [sum(k) for k in zip(*sites)]
    stagesums = [sum(k) for k in zip(*stage_items)]
    assert sum(baseline)==261 and stagesums==heads[2:] and sums==[81,94,43,44]
    assert sum(sites[-1][:2])==5 > baseline[-1] == 3
    chemo_flags = pt5.split('Chemotherapy\n',1)[1].split('T stage (8th)',1)[0]
    ct_yes, ct_no = [int(group(r'(?:Yes|No)\n(\d+) \('+part+r'\)',chemo_flags)[0])
                     for part in (r'83\.9',r'16\.1')]
    table_regimen = pt5.split('Chemotherapy regimen\n',1)[1]
    ct_regimen = [int(group(k+r'\n(\d+) \(',table_regimen)[0]) for k in ('Etoposide\\+platinum','Others')]
    by_groups = list(map(int,group(r'(\d+)例\(64\.0%\)患者行手术治疗,包括(\d+)例根治性手术和(\d+)例姑息性手术.*?'
        r'患者中(\d+)例\(10\.3%\)仅行手术治疗.*?(\d+)例\(42\.1%\)患者术后行化疗和化放疗.*?'
        r'\(91例\).(\d+)例\(6\.1%\)患者行新辅助治疗后手术.*?14例行姑息性手术患者中(\d+)例行术后辅助化疗.*?'
        r'放化综合治疗(\d+)例.*?单纯化疗(\d+)例.*?单纯放疗(\d+)例',case)))
    st, radical, pal, only, act, neo, palct, crtct, onlyct, onlyrt = by_groups
    assert st==radical+pal and st+crtct+onlyct+onlyrt==261 and only+act+neo==radical
    assert ct_yes+ct_no==261
    reg_total=sum(ct_regimen)
    assert [round(x/reg_total*100,1) for x in ct_regimen]==[83.6,16.4]
    tbl6=compact(p[7]); pfsfig=compact(p[8])
    all_present(tbl6,['Univariate analysis of the prognostic factors for PFS','Median CSS (95%CI)/month',
                      '9.7 (7.1-12.3)','14.2 (11.7-16.7)','96 (36.8)','165 (63.2)'])
    all_present(pfsfig,['mPFS: 9.7 months vs 14.2 months'])
    all_present(compact(p[7]),['mCSS: 17.7 months vs 30.1 months'])
    all_present(compact(pt5),['M1 41 (15.7)','IVB 41 (15.7)','Pure SCEC 222 (85.0)'])
    return dict(css_crt_text=crt[3:],pfs_crt_text=crt[:3],css_op_text=op[3:],pfs_op_text=op[:3],
                css_fig5A=a1, pfs_fig5B=b1, css_interval_midpoint=round((crt[4]+crt[5])/2,1),
                crt_printed_median_below_lower_months=round(crt[4]-crt[3],1),
                source_pixel_bands=figure_crossings(doc),
                ps_columns_n=heads[2:],ps_location_rows=sites,ps_location_columns_summed=sums,
                cohort_location_rows=baseline,ps_tnm_columns_summed=stagesums,
                two_pre_psm_overlap_rows_sum=sum(sites[-1][:2]),
                chemo_yes_no=[ct_yes,ct_no],chemo_regimen_counts=ct_regimen,
                chemo_regimen_rows_total=reg_total,
                five_main_treatment_groups=[radical,pal,crtct,onlyct,onlyrt],
                chemo_text_component_rows=[act,neo,palct,crtct,onlyct],
                chemo_text_component_sum=act+neo+palct+crtct+onlyct,
                figure3_css_cycle_medians=[17.7,30.1],figure4_pfs_cycle_medians=[9.7,14.2],
                stage_positive_control={'LS':261,'AJCC8_M1':41},
                recurrence_pattern_control={'classified':169,'distant':131,'pct_among_classified':round(131/169*100,5)},
                table6_cycle_groups=[96,165],no_chemo_fraction_of_lt4_if_same_definition=round(ct_no/96,5))


def surgery(doc):
    p = [compact(t.get_text()) for t in doc]
    all_present(p[0], ['four or fewer chemo-', '≥ 4 cycles'])
    all_present(p[1], ['147 patients','R0 resection','June 2024','2202251-5','fewer than six lymph nodes',
                       'prior neoadju- vant CT or radiotherapy'])
    all_present(p[3], ['M1 (No. 102, No. 104) 8 5.4'])
    txt = p[5]
    disfree, relapse, unknown, distant = map(int,group(
      r'(\d+) patients remained disease- free, (\d+) patients experienced relapse, and (\d+) patients had unknown failure cause.*?\((\d+) patients, 77.2%\)',txt))
    rows = [int(group(x+r' (\d+) ',txt.split('TABLE 3 ',1)[1])[0])
            for x in ['Locoregional only','Distant only','Distant only 43 46.8 Both']]
    all_present(p[6],['CT cycle (< 4 vs. ≥ 4)'])
    assert disfree+relapse == 147 and sum(rows)==relapse-unknown and sum(rows[1:])==distant
    assert round(100*distant/sum(rows),1)==77.2
    return dict(n=147,AJCC8_M1_nodal=8,
                abstract_risk_group_max_inclusive=4,table4_risk_group_max_integer=3,
                recurrence_rows=rows,relapse=relapse,unknown_failure_pattern=unknown,
                distant=distant,pct_classified=round(100*distant/sum(rows),5),
                crude_all_relapses_compatible_bounds_pct=[round(100*x/relapse,5)
                   for x in (distant,distant+unknown)])


def extensive(doc):
    p = [compact(t.get_text()) for t in doc]
    all_present(p[0], ['112 patients with ES-SCEC','January 2006 to December 2024'])
    all_present(p[1], ['2202251-5', 'Disease stage was defined according to the VALSG',
                       'eighth edition'])
    s = p[2]
    n = int(group(r'characteristics of (\d+) patients',s)[0])
    age_mid, age_q1, age_q3 = map(int,group(r'The median age was (\d+) \[interquartile range \(IQR\), (\d+)-(\d+)\]',s))
    length_cells = group(r'Length of disease ≤ 7 cm (\d+) (\d+\.\d+) > 7 cm (\d+) (\d+\.\d+)',s)
    age_cells = group(r'Age < 70 (\d+) (\d+\.\d+) ≥ 70 (\d+) (\d+\.\d+)',s)
    path = group(r'Pathology Pure SCEC (\d+) (\d+\.\d+) Mixed SCC (\d+) .*? Mixed ADC (\d+) .*? Mixed large cell NEC (\d+)',s)
    tissue_count = int(group(r'(\d+) accessible samples',s)[0])
    prose_n = int(group(r'Pure SCEC accounted for 92\.0% of cases \(n\s*=\s*(\d+)\)',p[3])[0])
    marker = group(r'Syn Positive (\d+) (\d+\.\d+) Negative (\d+) (\d+\.\d+)',s)
    mprint = float(group(r'(\d+\.\d+)% for synaptophysin',p[3])[0])
    vals = lambda a: [int(a[0]),int(a[2])]
    pc = lambda a: [float(a[1]),float(a[3])]
    rate = lambda a,k: [round(100*x/k,1) for x in a]
    paths = [int(t) for t in (path[0],*path[2:])]
    assert n==112 and sum(vals(length_cells))==sum(vals(age_cells))==sum(paths)==n
    assert age_mid < age_q1 <= age_q3
    assert pc(length_cells)==pc(age_cells)==rate(vals(age_cells),n)
    assert pc(length_cells)!=rate(vals(length_cells),n)
    assert paths[0]==103 and prose_n==tissue_count==87 and round(100*paths[0]/n,1)==float(path[1])
    assert sum(vals(marker))==tissue_count and pc(marker)==rate(vals(marker),tissue_count)
    assert mprint==pc(marker)[1]!=pc(marker)[0]
    return dict(n=n, histology_counts=paths,pure_scec_text_n=prose_n,available_ihc_specimens=tissue_count,
                table1_Syn_pos_neg_counts=vals(marker),table1_Syn_pos_neg_percent=pc(marker),
                text_positive_Syn_percent=mprint,age_median=age_mid,age_iqr=[age_q1,age_q3],
                length_counts=vals(length_cells),length_print_pct=pc(length_cells),
                length_recalc_pct=rate(vals(length_cells),n),
                age_counts=vals(age_cells),age_table_pct=pc(age_cells))


def multi(doc,b):
    p=compact(doc[5].get_text())
    all_present(p, ['(n=156)','106 (67.9) 106 (60.9)','T3/4'])
    h=html.fromstring(b)
    t=[compact(x.text_content()) for x in h.xpath('//table') if '106 (60.9)' in x.text_content()]
    assert len(t)==1
    all_present(t[0], ['106 (67.9) 106 (60.9)','T3/4'])
    return dict(matched_columns_n=[156,156],T3_4=[106,106],
                printed_percent=[67.9,60.9],computed_percent=round(100*106/156,1))


def molecules(cell_doc,nat_doc):
    all_present(compact(cell_doc[0].get_text()),['55 patients'])
    abstract=compact(nat_doc[0].get_text())
    all_present(abstract,['98% (45/46)'])
    whole=' '.join(compact(p.get_text()) for p in nat_doc)
    all_present(whole,['15/55, 27.3%'])
    return dict(earlier_reference_printed_variant_frequency=[15,55],
                later_multimodal_disruption=[45,46])


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--source-dir',type=Path,required=True)
    ap.add_argument('--download',action='store_true')
    ns=ap.parse_args()
    if ns.download:
        ns.source_dir.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(8) as pool:
        data=dict(pool.map(lambda s: read_source(ns.source_dir,s,ns.download),MANIFEST))
    result=dict(domestic=domestic(file_doc(data['china261'])),
                resection=surgery(file_doc(data['surgery147'])),
                disseminated=extensive(file_doc(data['extensive112'])),
                multicenter=multi(file_doc(data['jtd_pdf']),data['jtd_html']),
                tissue_assay_comparator=molecules(file_doc(data['cell55']),file_doc(data['nat46'])),
                source_integrity={s['id']:s['sha256'] for s in MANIFEST})
    print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2))


if __name__=='__main__':
    main()
