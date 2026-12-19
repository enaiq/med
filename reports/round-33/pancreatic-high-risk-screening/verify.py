#!/usr/bin/env python3
"""Audit aggregate primary tables and the supplemental PDF survival path."""
import argparse, hashlib, json, math, re, subprocess
from decimal import Decimal
from statistics import NormalDist
from pathlib import Path
from xml.etree import ElementTree as ET

HERE=Path(__file__).resolve().parent
def load(n): return json.loads((HERE/n).read_text())
N01=NormalDist()
def num(s): return int(re.match(r'[\d,]+',s).group().replace(',',''))
def clean(s): return ' '.join(s.split())
def tab(xml,i):
    return [[clean(''.join(c.itertext())) for c in r if c.tag in ('th','td')]
            for r in xml.find(".//table-wrap[@id='"+i+"']").findall('.//tr')]
def chi2_2x2(a,b,c,d,yates=False):
    n=a+b+c+d
    delta=abs(a*d-b*c)
    if yates: delta=max(0,delta-n/2)
    return n*delta**2/((a+b)*(c+d)*(a+c)*(b+d))
def pvalue(x): return math.erfc(math.sqrt(x/2))
def chi2inv(p): return N01.inv_cdf(1-p/2)**2
def decimal_pad(s): return 0.5*10**Decimal(s).as_tuple().exponent
def match(p,printout):
    s=printout.replace('≤','<')
    if s.startswith('<'): return p<float(s[1:])
    v=float(s); tol=decimal_pad(s)
    return v-tol-1e-13<=p<=v+tol+1e-13
def scale_interval(stat,s):
    if s[0]=='<': return [chi2inv(float(s[1:]))/stat,None]
    p=float(s); d=decimal_pad(s)
    return [chi2inv(p+d)/stat,chi2inv(p-d)/stat]

def pdf_vector(d,s):
    import fitz
    with fitz.open(d) as p:
        page=next(g for g in p if 'Figure S1 Cumulative incidence' in clean(g.get_text()))
        draw=page.get_drawings()
        long=[x for x in draw if len(x['items'])>300 and all(a[0]=='l' for a in x['items'])]
        solid=[x for x in long if x['dashes'].strip().startswith('[]')]
        assert len(solid)==1 and len(long)==3
        path=solid[0]
        possible_axis=[x for x in draw if len(x['items'])==1 and x['items'][0][0]=='l'
               and abs(x['rect'].y0-x['rect'].y1)<1e-4 and x['rect'].width>100]
        axis=next(x for x in possible_axis if abs(x['rect'].x0-path['rect'].x0)<.1)
        x0,x1=axis['rect'].x0,axis['rect'].x1
        assert abs(x0-s['x0'])<.0001 and abs(x1-s['x3'])<.001
        assert len(path['items'])==s['segments']
        paths=[[],[]]
        for _,a,b in path['items']:
            if abs(a.x-b.x)<.001 and a.y-b.y>.01:
                day=(a.x-x0)*3*365.25/(x1-x0)
                h=a.y-b.y
                paths[0].append(day)
                paths[1].append(h)
        result=vector_summary(*paths)
        assert result['intervals']==s['intervals']
        assert abs(result['maximum_day_grid_residual']-s['maximum_day_grid_residual'])<.00001
        return result
def vector_summary(axis_days,height):
    days=[round(k) for k in axis_days]
    counts=[round(v/.54) for v in height]
    assert all(q>=1 for q in counts)
    h0=min(v/n for v,n in zip(height,counts)); h1=max(v/n for v,n in zip(height,counts))
    assert h0>.529 and h1<.554 
    # For the largest observed vertical rises, plausible height bands for
    # adjacent multiplicities remain disjoint.
    assert all(k*h1<(k+1)*h0 for k in range(1,max(counts)+1))
    limits=[28,30,31,89,90,92,365,366,1096]
    return {"intervals":{str(g):{"steps":sum(i<=g for i in days),
          "integer_height_sum":sum(v for i,v in zip(days,counts) if i<=g)} for g in limits},
       "maximum_day_grid_residual":max(abs(k-round(k)) for k in axis_days),
       "height_band_per_unit":[h0,h1],"n_upward_steps":len(days),"max_same_day_height_units":max(counts)}
def pdf_text(p):
    return subprocess.check_output(['pdftotext','-layout',str(p),'-']).decode()
def verify_raw(d,s):
    for name,meta in load('sources.json')['snapshots'].items():
        assert hashlib.sha256((d/name).read_bytes()).hexdigest()==meta['sha256'],name
    x=ET.parse(d/'cheung.xml')
    assert tab(x,'t1')[3:15]==s['cheung']['table1_discrete']
    assert tab(x,'t3')[1:]==s['cheung']['table3']
    paras=[clean(''.join(z.itertext())) for z in x.findall('.//p')]
    assert any('ratio of inverse of prevalence' in v and 'to sensitivity' in v for v in paras)
    assert any('up to 1 month after the index date' in v for v in paras)
    assert any('3 months before or after the index date' in v for v in paras)
    assert any('five imputed datasets' in v for v in paras)
    suppl=pdf_text(d/'cheung-supp.pdf')
    assert '16 and 30 PC patients' in suppl
    assert all(re.search(r'\b'+str(a)+r'\s+\('+str(b)+r'\)',suppl) for a,b in [(12.04,73.37),(28.83,180.25),(17.49,119.29)])
    before=suppl.split('Table S5 Characteristics',1)[1].split('Table S6',1)[0]
    # Check the test leg of each row among fully observed variables.
    for name,(h1,h3) in s['cheung']['preimputation_yates_control_labels'].items():
        line=next(v for v in before.splitlines() if v.strip().startswith(name+' '))
        toks=line.split()
        assert h3 in toks[-1] or h3.replace('<','< ')==' '.join(toks[-2:]),line
        assert h1 in toks,toks
    cc=(d/'cmab2020.html').read_text()
    assert all(k in cc for k in ['78.2%','43%','99%','50%','10.1159/000477481','10.1038/ncomms8686','10.1073/pnas.1704961114'])
    nh=(d/'nj-final.html').read_text()
    assert all(k in nh for k in ['6.75','CSP-2026-00004-b54','Editorial update note','55.8%','82.0%'])
    early=(d/'nj2022.html').read_text()
    assert all(k in early for k in ['推荐意见7：50岁以上','短期内血糖波动较大','推荐强度：强推荐','24个月内诊断的糖尿病'])
    old=clean(pdf_text(d/'nj-proof.pdf'))
    assert 'unintentional weight loss exceeding 3.6 kg within 2 years' in old
    assert 'HR = 6.75' in old
    for name, need in [('liu-pubmed.xml',['95 consecutively diagnosed','48 healthy donors','75.8%','68.7%']),
                       ('cohen-pubmed.xml',['221 patients','182 control patients','66 patients (30%)','64%'])]:
        abstract=clean(''.join(ET.parse(d/name).find('.//Abstract').itertext()))
        assert all(a in abstract for a in need), (name,abstract)
    if (d/'liu.pdf').exists():
        pp=clean(pdf_text(d/'liu.pdf'))
        assert all(k in pp for k in ['68.7%', '83 out of 95', '95 (100%)','48 (100%)'])
    if (d/'yuan-jama.html').exists():
        yy=(d/'yuan-jama.html').read_text(errors='replace')
        assert all(k in yy for k in ['6.75','6.44','1.92'])
    return pdf_vector(d/'cheung-supp.pdf',s['vector'])

def audit(s,vector):
    h=s['cheung']; allr=[]
    for row in h['table1_discrete']:
        key=row[0]
        for yr,ii,n in [(1,2,82),(3,6,189)]:
            c,a=[num(p) for p in row[ii:ii+2]]
            cells=[a,n-a,c,117121-n-c]
            X=chi2_2x2(*cells)
            printed=row[ii+2]
            yr_p= pvalue(chi2_2x2(*cells,yates=True))
            pre=h['post_to_pre'].get(key)
            pre_p= h['preimputation_yates_control_labels'][pre][int(yr==3)] if pre else None
            allr.append({'variable':key,'years':yr,'has_complete_original_counts':bool(pre),
                  'case_exposed_unexposed_noncase_exposed_unexposed':cells,
                  'published_P':printed,'pearson_chi_squared':X,'pearson_P':pvalue(X),
                  'pearson_P_at_six_times':pvalue(6*X),'Yates_once_P':yr_p,
                  'permitted_factor':scale_interval(X,printed),
                  'preimputation_reported_P':pre_p})
    complete=[r for r in allr if r['has_complete_original_counts']]
    assert len(complete)==22
    counts={k:sum(match(pvalue(k*r['pearson_chi_squared']),r['published_P']) for r in allr) for k in range(1,21)}
    all_range=[max(r['permitted_factor'][0] for r in allr),
          min(r['permitted_factor'][1] for r in allr if r['permitted_factor'][1] is not None)]
    control=sum(match(t['Yates_once_P'],t['preimputation_reported_P']) for t in complete)
    assert control==22 and counts[6]==24 and [k for k in counts if counts[k]==24]==[6]
    nns=[]; yr=None
    for rr in h['table3']:
        if rr[0].endswith('PC'):
            yr=1 if rr[0].startswith('1') else 3;continue
        spec,se,p_risk,ppv,npv,f1,n=rr
        a,b=float(se),float(ppv)/100; d,e=decimal_pad(se),decimal_pad(ppv)/100
        rng=[1/((a+d)*(b+e)),1/((a-d)*(b-e))]
        num_printed=int(n)
        nns.append({'years':yr,'specificity_target':float(spec),'published_NNS':num_printed,'published_formula_recalc':1/(a*b),
              'flags_per_case_from_public_PPV':1/b,'formula_interval_from_displayed_precision':rng,
              'printed_integer_hits_ratio_interval':rng[0]<=num_printed+.5 and rng[1]>=num_printed-.5})
    assert sum(z['printed_integer_hits_ratio_interval'] for z in nns)==9
    glu=[]
    for n,a,b in h['preimputation_glucose']:
        # Conservative provenance bound considering last printed digit.
        m0,m1=a-.005,a+.005; sig=b-.005; v=(n-1)*sig**2/n
        f=lambda m:m+v/m
        lower=min(f(m0),f(m1)) if not m0<=math.sqrt(v)<=m1 else 2*math.sqrt(v)
        glu.append({'n_as_printed':n,'mean_printed':a,'SD_printed':b,'nonnegative_observations_maximum_lower_bound':lower})
    c=s['clinical']; outc={}
    ctr,ca=c['liu_figure2_control'],c['liu_figure2_pca']
    outc.update(liu_healthy_any=[sum(ctr[1:]),sum(ctr)],liu_cancer_any=[sum(ca[1:]),sum(ca)],
          liu_early_threshold_fraction=c['liu_table2_early_ctc'],
          liu_early_threshold_percent=100*c['liu_table2_early_ctc'][0]/c['liu_table2_early_ctc'][1],
          liu_healthy_any_percent=100*sum(ctr[1:])/sum(ctr), 
          liu_healthy_false_positive_percent_from_spec=100-c['liu_spec'],
          sausen_localized_mutation_percent=100*c['sausen_pca'][0]/c['sausen_pca'][1],
          cohen_localized_KRAS_percent=100*c['cohen_pca'][0]/c['cohen_pca'][1],
          cohen_controls_KRAS_percent=100*c['cohen_control'][0]/c['cohen_control'][1])
    rates={k:100000*n/py for k,(n,py) in c['yuan_frequencies'].items()}
    outc['yuan_rates_per_100k_person_years']=rates
    outc['yuan_joint_to_reference_rate_ratio']=rates['recentDM_loss8']/rates['noDM_noLoss']
    outc['eight_lb_in_kg']=8*.45359237
    # Rounded Wald interval diagnostic; methods may have pooled tests.
    or_value,lo,hi=c['cheung_S8_1y_BMI']
    se=(math.log(hi)-math.log(lo))/(2*1.959963984540054)
    return {'baseline_P':{'rows':allr,'scale_match_counts':counts,'identified_real_scaling_range':all_range,
                'unchanged_complete_22_cells_that_match_supplement_S5_Yates':control,
                'single_Yates_to_main_matches':sum(match(t['Yates_once_P'],t['published_P']) for t in allr)},
            'NNS':nns,'vector':vector,
            'pre_imputation_glucose_bound_if_nonnegative':glu,'cross_reference':outc,
            'S8_one_year_BMI_Wald_P_if_same_test':math.erfc(abs(math.log(or_value)/se)/math.sqrt(2))}

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--raw-dir',type=Path)
    args=parser.parse_args()
    s=load('source-values.json')
    v=verify_raw(args.raw_dir,s) if args.raw_dir else s['vector']['frozen_vector_summary']
    print(json.dumps(audit(s,v),ensure_ascii=False,indent=2))
