#!/usr/bin/env python3
"""Recompute aggregate closure and, with Pillow, inspect the publisher's original figure."""
import argparse, collections, hashlib, json, math, re
from fractions import Fraction as Q
from pathlib import Path
from statistics import median
from html.parser import HTMLParser
from urllib.request import Request, urlopen
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
p = argparse.ArgumentParser()
p.add_argument("--raw-dir",type=Path,help="check local evidence backs the same values; no patient data needed")
p.add_argument("--fetch", action="store_true", help="download the public raw-check sources into --raw-dir")
a = p.parse_args()
v = json.loads((ROOT/"source-values.json").read_text())
sc = json.loads((ROOT/"sources.json").read_text())

def Pearson(success, total):
    p=[e/n for e,n in zip(success,total)]; q=sum(success)/sum(total)
    stat=(p[0]-p[1])**2/(q*(1-q)*sum(1/n for n in total))
    return math.erfc(math.sqrt(stat/2))
def Fisher(success, total):
    f=sum(success); n1,n2=total
    mul = lambda x: math.comb(n1,x)*math.comb(n2,f-x)
    return sum(mul(x) for x in range(max(0,f-n2),min(n1,f)+1) if mul(x)<=mul(success[0]))/math.comb(n1+n2,f)
def compare(success,total):
    return {"events":success,"denominators":total,"percentage":[100*x/n for x,n in zip(success,total)],
      "pp_difference":100*(success[0]/total[0]-success[1]/total[1]),
      "risk_ratio":(success[0]/total[0])/(success[1]/total[1]) if success[1] else None,
      "pearson_p":Pearson(success,total),"fisher_exact_p":Fisher(success,total)}
def pearson_2x3(groups):
    n = sum(map(sum,groups)); e=[sum(g) for g in zip(*groups)]
    x=sum((o-a)**2/a for g in groups for o,a in zip(g,[sum(g)*b/n for b in e]))
    return math.exp(-x/2)
def solutions(pct, decimals, max_n):
    y=Q(str(pct))/100; tol=Q(1,2*100*10**decimals)
    return {n:[k for k in range(n+1) if y-tol<=Q(k,n)<y+tol] for n in range(1,max_n+1)}
def armflow(x):
    z={k:sum(x[k]) for k in ['esmo_randomized','randomized','mITT','PP']}
    z['assessed']=x['assessed']; z['before_randomization']=x['assessed']-z['randomized']
    z['excluded_randomized_to_mITT']=[u-w for u,w in zip(x['randomized'],x['mITT'])]
    z['excluded_mITT_to_PP']=[u-w for u,w in zip(x['mITT'],x['PP'])]
    z['randomized_exclusion_percent']=100*(z['randomized']-z['mITT'])/z['randomized']
    assert z['excluded_randomized_to_mITT']==x['esmo_reported_protocol_deviations'] and z['mITT']==x['registry_planned']
    return z
out = {"flow":armflow(v['find_flow']),"table2":{}, "table3":{}}
for group in ('mITT','PP'):
    w=v['find_curative_mdt'][group]; rec=w['recurrences']
    k=[s[0] for s in w['curative_by_site']]; n=[s[0] for s in w['sites']]
    assert [sum(row) for row in w['sites']]==rec
    assert [sum(row) for row in w['curative_by_site']]==w['curative_all_sites']
    out['table2'][group]=d={
      'liver_lung_intent_given_exclusive_site':compare(k,n),
      'liver_lung_intent_as_fraction_of_all_recurrences':compare(k,rec),
      'liver_lung_intent_as_fraction_of_all_analysis_arms':compare(k,v['find_flow'][group]),
      'exclusive_site_given_recurrence':compare(n,rec),
      'any_site_curative_intent_among_recurrences':compare(w['curative_all_sites'],rec),
      'any_site_curative_intent_among_analysis_arms':compare(w['curative_all_sites'],v['find_flow'][group]),
      'site_2x3_pearson_p':pearson_2x3(w['sites'])}
    assert [round(t,1) for t in d['liver_lung_intent_as_fraction_of_all_recurrences']['percentage']]==w['printed_liver_lung_pct']
    assert f"{d['site_2x3_pearson_p']:.3f}".lstrip("0")==w['overall_site_mix_p']
    if group=='mITT':
        assert round(d['liver_lung_intent_given_exclusive_site']['pearson_p'],3)==0.002
        assert round(d['any_site_curative_intent_among_recurrences']['pearson_p'],3)==0.008
    else:
        assert d['liver_lung_intent_given_exclusive_site']['pearson_p']<0.001<d['liver_lung_intent_as_fraction_of_all_recurrences']['pearson_p']
        assert round(d['any_site_curative_intent_among_analysis_arms']['pearson_p'],3)==0.009
    h=v['find_curative_mdt'][group+'_hepatic']; out['table3'][group]={q:compare(k,h['n']) for q,k in h.items() if q!='n'}

f=v['figure3']
out['figure3_risk_rows']={}
for name in ('mitt','pp'):
    out['figure3_risk_rows'][name]=d=[]
    for armed,(r,c) in enumerate(zip(f[name+'risk'],f[name+'censored'])):
        implied=[r[0]-x-y for x,y in zip(r,c)]
        d.append({'arm':['ctDNA','control'][armed],'risk':r,'censored_as_cumulative':c,'implied_cumulative_events':implied,'implied_interval_events':[j-i for i,j in zip(implied,implied[1:])]})
    assert d[1]['implied_interval_events'][-1]==0 and d[1]['implied_interval_events'][-2]>0
ds=[solutions(n,0,v['find_curative_mdt']['mITT']['recurrences'][0]) for n in f['printed_cumulative_pct']]
both={n:[d[n] for d in ds] for n in ds[0] if all(d[n] for d in ds)}
assert both=={36:[[13],[20],[29]]}
out['figure3_two_clocks']={'common_empirical_denominator_solutions':both,'solutions_at_all_52':[d[52] for d in ds], 'fig3C_two_arm_median_difference_months':round(f['ttcr_medians_months'][1]-f['ttcr_medians_months'][0],2)}
out['fig_s4_unweighted_recurrence_denominators'] = [{n:k for n,k in solutions(pct,1,52).items() if k} for pct in v['figure_s4_printed_pct']['sensitivity']]
assert out['fig_s4_unweighted_recurrence_denominators']==[{44:[37]},{14:[5],28:[10],42:[15]}]
out['dynamic']=d={}
for k,w in v['dynamic_controls'].items():
    d[k]={'rfs_pct':w['rfs_pct'],'analysis_n':sum(w.get('randomized',w.get('ctdna_negative_randomized_for_report'))),
    'contrast_pp':round(w['rfs_pct'][0]-w['rfs_pct'][1],2), 'lower_ci_minus_boundary_pp':round(w['ci_pp'][0]-w['NI_margin_pp'],2)}
assert d['II']['lower_ci_minus_boundary_pp']>0>d['III']['lower_ci_minus_boundary_pp']

def imagecheck(q):
    from PIL import Image
    im=Image.open(q).convert("RGB"); assert im.size==tuple(f['image_size']); px=im.load()
    def green(r,g,b): return g>=120 and g-r>=47 and b-r>=30
    def orange(r,g,b): return r>190 and r-g>=44 and g-b>=28
    ans={}
    for name,windows in f['image_control_windows'].items():
        d=[]
        for lo,hi in windows:
            ys=[y for x in range(lo,hi) for y in range(255,581) if green(*px[x,y])]
            d.append((len(ys),median(ys)))
        ydelta=d[0][1]-d[1][1]
        ans[name]={'n_hue_pixels_and_median_y':d,'y_rise_px':ydelta,
          'y_rise_in_axis_units':ydelta*0.05/f['image_axis_ppm']['hazard_pixels_per_0p05']}
    assert ans['A']['y_rise_px']>=10 and ans['B']['y_rise_px']>=17
    assert ans['A_earlier']['y_rise_px']>40 and ans['B_earlier']['y_rise_px']>40
    (a_,b_),(l,h)=f['image_d_orange_x'],f['image_d_orange_y']
    raw=[(y,sum(orange(*px[x,y]) for x in range(a_,b_))) for y in range(l,h)]
    peaks=[]
    for y,num in sorted(raw,key=lambda z:(-z[1],z[0])):
        if num<10: break
        if all(abs(y-Y)>6 for Y,_ in peaks): peaks.append((y,num))
    base,top=f['image_d_orange_y_zero'],f['image_d_orange_y_100']
    def score(n):
        e=[]
        for y,num in sorted(peaks):
            number=round(n*(base-y)/(base-top))
            dy=abs(y-(base-(base-top)*number/n))
            if 0<=number<=n and dy<=2: e.append([y,num,number,round(dy,5)])
        return e
    rank=sorted([(len(score(n)),n) for n in range(1,53)],reverse=True)
    assert rank[0]==(21,36) and rank[1][0]==12 and len(score(52))==9
    return {'figure3_A_B_control_windows':ans, 'figure3D_all_detected_plateau_rows':sorted(peaks),
       'figure3D_top_candidate_denominators':rank[:10],'figure3D_grid_matches_at_36':score(36),
       'figure3D_grid_matches_at_52':len(score(52))}

class Txt(HTMLParser):
    def __init__(self):
        super().__init__(); self.s=[]; self.ignore=0
    def handle_starttag(self,t,attrs):
        if t in ('script','style'): self.ignore+=1
    def handle_endtag(self,t):
        if t in ('script','style'): self.ignore=max(0,self.ignore-1)
    def handle_data(self,d):
        if not self.ignore:self.s.append(d)
def canonical(path):
    ss=Txt(); ss.feed(path.read_text(encoding='utf-8'));return re.sub(r'\s+',' ',' '.join(ss.s)).strip()
def fetchone(z):
    req=Request(z['raw_url'],headers={"User-Agent":"open-evidence-audit/1.0"})
    with urlopen(req,timeout=30) as ff:
        (a.raw_dir/z['cache']).write_bytes(ff.read())
if a.fetch:
    if not a.raw_dir: p.error("--fetch requires --raw-dir")
    a.raw_dir.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(fetchone,[z for z in sc if z.get('raw_check')]))
if a.raw_dir:
    raw=a.raw_dir; check={}
    stable=next(s for s in sc if s['id']=='F3')
    path=raw/stable['cache']
    byte_sha=hashlib.sha256(path.read_bytes()).hexdigest()
    assert byte_sha==stable['sha256']
    out['figure3_public_image']=imagecheck(path)
    phi=json.loads((raw/'find-reg.json').read_text())['protocolSection']
    assert phi['identificationModule']['nctId']=='NCT05904665'
    assert phi['designModule']['enrollmentInfo']=={'count':584,'type':'ESTIMATED'}
    assert phi['statusModule']['startDateStruct']['date']==v['find_flow']['registry_study_start']
    assert 'patients with CRC recurrence' in phi['outcomesModule']['primaryOutcomes'][0]['description']
    check['registry']=True
    for file,anchors in {
       'fudan.html':('共计纳入 584 名术后结直肠癌患者，随机分为','转移灶小于3 个患者的占比 75%','2023年到2026年间'),
       'shca.html':('Between 2023 and 2026, a total of 584 postoperative CRC patients were enrolled and randomly assigned','median time to clinical recurrence in the monitoring group was 9.5 months'),
       'bjcancer.html':('2023~2026年入组584例术后结直肠癌患者','转移灶少于3个的患者的占比75%'),
       'jebm.html':('93.5%和92.4%','-8.5个百分点'),
       'cma-reprint.html':('DYNAMIC研究首次','2年无病生存率比较','93.5%和92.4%')
    }.items():
        s=''.join(canonical(raw/file).split()); a2=[''.join(k.split()) for k in anchors]; assert all(k in s for k in a2),(file,[k for k in a2 if k not in s])
        check[file]=True
    from xml.etree import ElementTree as ET
    xml=' '.join(ET.parse(raw/'dyn2.xml').getroot().itertext())
    for t in ('93.5% and 92.4%','noninferiority margin, −8.5 percentage points','Of the 455 patients who underwent randomization'):
        assert t in ' '.join(xml.split()),t
    check['dyn2.xml']=True
    x=' '.join(ET.parse(raw/'find-pubmed.xml').getroot().itertext())
    for t in ('23.3 months','42.3%','18.2%','48.1%','23.6%'):
        assert t in x,t
    check['find-pubmed.xml']=True
    out['independently_checked_source_anchors']=check
print(json.dumps(out,ensure_ascii=False,indent=2))
