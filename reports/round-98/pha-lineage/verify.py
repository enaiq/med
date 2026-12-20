#!/usr/bin/env python3
"""Aggregate-only published source check. Dependency: PyMuPDF. Python 3.10+."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from math import comb, erfc, log, sqrt
from pathlib import Path
from statistics import median
from urllib.request import Request, urlopen
import argparse, html, json, re, unicodedata, xml.etree.ElementTree as ET
import fitz

ROOT = Path(__file__).resolve().parent
NAMES = ('wang_pdf', 'wang_figure', 'yu_pdf', 'zeng_abstract', 'zhou_pub', 'wang_later')
MARKERS = ('ERG','CD31','CD34','FVIIIRAg')


def norm(s):
    s = unicodedata.normalize('NFKC', html.unescape(s))
    s = re.sub(r'(?<=\w)-\n(?=\w)', '', s)
    return ' '.join(s.split())


def req(s, *tokens):
    for x in tokens:
        if isinstance(x,tuple):
            # Longer normalized passage anchors are frozen as checksums so the
            # audit requires the publisher material rather than reproducing it.
            n,h=x
            assert any(sha256(s[j:j+n].encode()).hexdigest()==h
                       for j in range(len(s)-n+1)), ('published anchor fingerprint', h)
        else:
            assert x in s, ('expected source anchor',x)


def read_sources(cache, download):
    d = json.loads((ROOT/'sources.json').read_text())
    cache.mkdir(parents=True, exist_ok=True)
    def one(k):
        m = d['sources'][k]
        f = cache/m['file']
        if download and not f.exists():
            with urlopen(Request(m['fetch'], headers={'User-Agent':'Mozilla/5.0'}), timeout=55) as r:
                f.write_bytes(r.read())
        b = f.read_bytes()
        if m.get('fixed_binary'):
            assert sha256(b).hexdigest() == m['sha256_at_freeze'], (k,'source version changed')
        return k,b
    with ThreadPoolExecutor(max_workers=len(NAMES)) as p:
        return dict(p.map(one, NAMES)), d


def pdf(b):
    return fitz.open(stream=b,filetype='pdf')


def pdf_curve(page):
    ds = page.get_drawings()
    curve_candidates = [d for d in ds if len(d['items'])==30 and 340<d['rect'].x0<355
                        and 94<d['rect'].y0<100 and 230<d['rect'].y1<245]
    assert len(curve_candidates)==1
    curve = curve_candidates[0]
    # Six native x tick strokes (0, 10, ..., 50); six y ticks (0.0, ..., 1.0).
    x = sorted(d['rect'].x0 for d in ds if len(d['items'])==1 and
               345<d['rect'].x0<516 and d['rect'].width<.01 and 243<d['rect'].y0<245 and
               246<d['rect'].y1<248)
    y = sorted((d['rect'].y0 for d in ds if len(d['items'])==1 and
                336<d['rect'].x0<338 and 339<d['rect'].x1<341 and d['rect'].height<.01
                and 95<d['rect'].y0<241), reverse=True)
    assert len(x)==len(y)==6, (x,y)
    time = lambda u: (u-x[0])*50/(x[-1]-x[0])
    survival = lambda v: (y[0]-v)/(y[0]-y[-1])
    segments = [(a,b) for typ,a,b in curve['items'] if typ=='l']
    half = [time(a.x) for a,b in segments if abs(a.x-b.x)<.005
            and survival(a.y)>.5>=survival(b.y)]
    assert len(half)==1
    horiz = [(a,b) for a,b in segments if abs(a.y-b.y)<.005 and b.x>a.x]
    area = sum((time(b.x)-time(a.x))*survival(a.y) for a,b in horiz)
    at = next(survival(a.y) for a,b in horiz if time(a.x)<=12.1<time(b.x))
    crown = max(time(b.x) for a,b in segments)
    return dict(median_months=round(half[0],5), step_area_months=round(area,5),
                plotted_horizon_months=round(crown,5), survival_at_12_1_months=round(at,5))


def dark_line(gray, x, lo, hi):
    pts = [y for y in range(lo,hi+1) if gray.samples[y*gray.width+x] < 118]
    assert len(pts)>0
    return median(pts)


def wang_jpeg(data):
    pix = fitz.Pixmap(data)
    g = fitz.Pixmap(fitz.csGRAY,pix)
    assert (g.width,g.height)==(527,457)
    # Native JPEG caption-declared copy, axis tick origin (95,375), x=482 at
    # 50 months; midline inferred from y=46 (1), y=375 (0).
    lo,hi=155,160
    a,b=dark_line(g,lo,177,243),dark_line(g,hi,177,243)
    assert a<210.5<b, (a,b)
    crossings=[x for x in range(lo,hi+1) if g.samples[210*g.width+x]<118]
    assert len(crossings) in (1,2),crossings
    return round((median(crossings)-95)*50/(482-95),5)


def wang(b, fig):
    d=pdf(b)
    first=norm(d[0].get_text())
    p3,p4,p5,p6=[norm(d[i].get_text()) for i in (2,3,4,5)]
    req(first,'100%','19/24','21/24','10/24','24/1075','mean survival time was 12.1 mo.',
        'more sensitive and specific','comparison to CD31, CD34 and FVIIIRAg')
    req(p3,(77, "08be814680149d8253ea489d2079a983dbb3c7cb4498daedd57beddb9f236796"),
        (48, "b107050b77e051ec4e6606b0470859b3aae5a494a81e9a8333d173a52bc8e4f7"),
        (74, "bd2e8a9c04b7860ea683bb88a3c72012d2a8469a0a39aa0bbac1a7e5eee9b8ad"),
        (51, "e7ebc2842d3b150600da7f8a1a599a60adc078c60e7177ff43b5917cda49c2b9"),
        (89, "23dbc65e3ca4ac9639ee4c0fb7177c5dcb5adec418b18385c49673b153b98cb0"))
    req(p4+' '+p5,(52, "947d1800684cde0e8a0a1295c3621c8521830535574386807a6a7f91702746af"),
        'ERG, CD31 and FVIIIRAg were','absent.',
        (75, "4f52e495a47fa9076e698bc01551b53ad3cea9456455dd19b2196384cfb8d6af"),
        'but lacked ERG, CD31 and')
    req(p6,'Means for survival time','12.196 2.788 6.731 17.660',
        (54, "07140ead1b462ba2e352e94f32d980fd98d8a11f959a1b392cdefbfa8090cf60"))
    controls=[('declared_EHE_control',3,3,3,3,1),('undifferentiated_sarcoma',3,0,0,1,0),
              ('leiomyosarcoma',1,0,0,1,0),('sarcomatoid_carcinoma',3,0,0,1,0),
              ('GIST_liver_metastases',2,0,0,2,0)]
    csum=[sum(row[i] for row in controls) for i in range(1,6)]
    assert csum==[12,3,3,8,1]
    sens=[24,19,21,10]
    m={key:{'PHA_positive_n':s,'PHA_n':24,'sensitivity':round(s/24,6),
            'comparator_positive_n':c,'comparator_n':12,
            'comparator_negative_n':12-c,'specificity':round((12-c)/12,6),
            'ERG_vs_this_exact_McNemar_sensitivity_p':round(2**(1-(24-s)),8) if s!=24 else None}
       for key,s,c in zip(MARKERS,sens,csum[1:])}
    c=pdf_curve(d[2]); c['median_from_separate_publisher_jpeg_months']=wang_jpeg(fig)
    assert abs(c['median_months']-c['median_from_separate_publisher_jpeg_months'])<.2
    assert 8.10>c['median_months']>7.9 and abs(c['step_area_months']-12.196)<.10, c
    return dict(markers=m, marker_order=MARKERS,
                comparator_groups_n_and_positive_counts=controls,
                ERG_vs_FVIIIRAg_exact_McNemar_specificity_p=.5,
                study_PHA_among_liver_vascular_tumors_pct=round(100*24/1075,6),
                published_mean_months=12.196,published_abstract_mean_months=12.1,
                published_mean_ci=[6.731,17.66],figure1=c)


def binary(m,f,nm=5,nf=3):
    N=nm+nf
    k=m+f
    ties=(N-k,k)
    u = m*(nf-f)+(nm-m)*(nf-f)/2+m*f/2
    expected=nm*nf/2
    var=(nm*nf/12)*(N+1-sum(t**3-t for t in ties)/(N*(N-1)))
    z=-abs(u-expected)/sqrt(var)
    # For a 2x2 table with fixed margins, probability <= observed is Fisher two-sided.
    w=comb(nm,m)*comb(nf,f)
    pf=sum(comb(nm,x)*comb(nf,k-x) for x in range(max(0,k-nf),min(nm,k)+1)
           if comb(nm,x)*comb(nf,k-x)<=w)/comb(N,k)
    return dict(n=[nm,nf],positive=[m,f],tie_corrected_no_CC_z=round(z,8),
                asymptotic_p=round(erfc(abs(z)/sqrt(2)),8),fisher_exact_p=round(pf,8))


def yu(b):
    d=pdf(b)
    pg1,pg3,pg5,pg6,pg7=[norm(d[i].get_text()) for i in (0,2,4,5,6)]
    req(pg1,'median survival time was 2 months')
    req(pg3,(44, "58af1e5e30f2f791c6879212f42dcc78181111de7f0279aba8f70524e0481486"),
        'Other 1 [12.5] 1 [20] 0 [0] −1.366 0.17',
        (54, "e200c411445a424129d01664ba3c31476f22a24ce7f3d6bf9fe6663d7cec47f9"))
    req(pg5,'Figure 4','Survival time, months','Overall survival')
    req(pg6,'219',(46, "911daa906f1afc90d947ba731e3094ae668bd32369fdf1001d8a1e4585a64f35"),
        'Median survival','Wang et al. (24) China 24',
        (99, "9a36f3f89dc70e71afa87448b70bb4ff1aafe8eb913695e8d7fd8b99d85c915a"))
    req(pg7,(49, "5d94bd7e22f20d9f4e5159220cebe89ee98d303e138c11fcffccda98bfcbd04a"))
    p=d[4]
    img=[i for i in p.get_images() if i[2:4]==(976,678)]
    assert len(img)==1
    imgr=p.get_image_rects(img[0][0])[0]
    pix=fitz.Pixmap(d,img[0][0])
    g=fitz.Pixmap(fitz.csGRAY,pix)
    ds=p.get_drawings()
    ticks=sorted(v['rect'].x0 for v in ds if len(v['items'])==1 and
                 370<v['rect'].x0<513 and 531<v['rect'].y0<532 and 533<v['rect'].y1<535)
    y=sorted(v['rect'].y0 for v in ds if len(v['items'])==1 and 367<v['rect'].x0<368 and
             369<v['rect'].x1<371 and 434<v['rect'].y0<532)
    assert len(ticks)==5 and len(y)==6
    # First crossing with ordinate between 100% and 0%; ignoring curve dots:
    # use median y at two clear horizontal segments and the x center of the
    # crossing connecting line at the halfway ordinate.
    y50=round((((y[0]+y[-1])/2-imgr.y0)/imgr.height)*g.height)
    y_before=dark_line(g,175,125,200)
    y_plateau=dark_line(g,183,250,310)
    assert y_before<y50-5 and abs(y_plateau-y50)<=3,(y_before,y_plateau,y50)
    x50=median([j for j in range(175,184) if g.samples[(y50-14)*g.width+j]<118])
    xpdf=imgr.x0+x50*imgr.width/g.width
    t=(xpdf-ticks[0])*80/(ticks[-1]-ticks[0])
    assert round(t)==2, t
    return dict(literature_Wang_2014_survival_labeled_median_months=12.1,
                literature_Zeng_2020_cited_definite_metastases=143,
                own_n=8,own_reported_median_months=2,
                own_figure4_median_months=round(t,5),table1_no_symptom={**binary(1,0),'printed_z_p':[-.775,.44]},
                table1_other={**binary(1,0),'printed_z_p':[-1.366,.17]},
                table1_abdominal_discomfort={**binary(1,3),'printed_z_p':[-2.049,.04]})


def zeng(b):
    s=norm(re.sub('<[^>]+>',' ',b.decode()))
    req(s,'A total of 219',(92, "a118ad20a7a2def8f4fb833cb651a35d2f94d2cc6604e08bee6ad102699773b3"))
    return dict(all_cases=219,recorded_metastasis_status=143,distant_metastasis_among_recorded=45,
                recorded_no_distant_metastasis=143-45,missing_status=219-143,
                prevalence_among_recorded=round(45/143,8),
                upper_all_missing_positive_if_same_variable=45+(219-143),
                excess_cases_if_denominator_used_as_numerator=143-45)


def zhou(b, rows):
    # The CMA publisher HTML exposes the original abstract (the full-table
    # source of these four transcribed aggregate rows is the published PMC text).
    # The title has print and HTML-escaped fullwidth-character variants.
    alltext=norm(b.decode())
    req(alltext,'10.3760/cma.j.cn501113-20220224-00088',
        '预后情况','Ki-67','显著风险因素','肝血管肉瘤18例')
    m={}
    for k,(hr,low,high,p) in rows.items():
        se=(log(high)-log(low))/(2*1.959963984540054)
        pw=erfc(abs(log(hr)/se)/sqrt(2))
        assert round(pw,3)==p, (k,pw,p)
        assert (low<1<high)==(p>.05)
        m[k]=dict(hr=hr, CI=[low,high], exact_printed_p=p, recomputed_rounded_CI_Wald_p=round(pw,8))
    return dict(prespecified_p_threshold=.05, rows=m)


def wang_2017(b):
    recs={a.findtext("PMID"):norm(" ".join("".join(z.itertext()) for z in a.findall(".//AbstractText"))) 
          for a in ET.fromstring(b).findall(".//MedlineCitation")}
    s=recs["29136688"]
    req(s,"January 1986 to January 2014","24 cases of angiosarcoma",
        (44, "32f35326df03eaaa6dda1795f42a23e74db87ba4b872bbcdb9b03e1c2738e42e"),"63/63","41.3% (26/63)",
        "3.2% (1/31)", "3.2%(1/31)", "90.3% and 96.8%",
        "特异度优于Fli-1、CD34、CD31和FVIIIRAg")
    return dict(vascular_malignancy_n=63,PHA_n=24,other_comparator_n=31,
                same_author_center_case_window_containment=True,
                ERG_positive_in_63=63,FVIII_positive_in_63=26,
                ERG_positive_in_comparators=1,FVIII_positive_in_comparators=1,
                both_specificity=round(30/31,8),
                declared_HEHE_as_positive_in_broader_target_n=38)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path, required=True)
    p.add_argument('--download',action='store_true')
    p.add_argument('--out',type=Path)
    a=p.parse_args()
    b,d=read_sources(a.cache,a.download)
    r={'wang_2014':wang(b['wang_pdf'],b['wang_figure']), 'yu_2025':yu(b['yu_pdf']),
       'zeng_2020':zeng(b['zeng_abstract']), 'wang_2017':wang_2017(b['wang_later']),
       'zhou_2023':zhou(b['zhou_pub'],d['zhou_published_aggregate_rows'])}
    out=json.dumps(r,ensure_ascii=False,indent=2,sort_keys=True)+'\n'
    if a.out:
        a.out.write_text(out,encoding='utf-8')
    else:
        print(out,end='')


if __name__=='__main__':
    main()
