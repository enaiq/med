#!/usr/bin/env python3
"""Recompute from cells.json; --verify downloads and hashes publisher originals before checking primary markers.
Python 3 standard library; --verify additionally requires Poppler pdftotext.
--directory PATH with --verify uses local originals under the names listed in cells.json.
"""
import argparse, concurrent.futures, hashlib, io, json, math, re, subprocess, zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
from urllib.request import Request, urlopen

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--verify', action='store_true')
p.add_argument('--directory',type=Path)
args=p.parse_args()
c=json.loads(Path(__file__).with_name('cells.json').read_text())
liu=c['liu']; mc=c['mcwilliams']; f=mc['full_with_spiculation']
m=liu['malignant']; b=liu['benign']
source_state={}
def get(item):
    name, row=item
    if args.directory: content=(args.directory/name).read_bytes()
    else:
        with urlopen(Request(row['url'],headers={'User-Agent':'medical-literature-evidence-check/1.0'}),timeout=40) as r: content=r.read()
    digest=hashlib.sha256(content).hexdigest()
    if digest!=row['sha256']: raise ValueError('Source version changed: '+name+' SHA-256 '+digest)
    return name,content
if args.verify:
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool: doc=dict(pool.map(get,c['sources'].items()))
    texts={n:subprocess.run(['pdftotext','-layout','-','-'],input=d,capture_output=True,check=True).stdout.decode()
           for n,d in doc.items() if n.endswith('.pdf')}
    l=texts['liu.pdf']
    for pat in (r'结节直径为（4~30）mm',r'－（5\.3854×直径）',r'7\.13±4\.34\s+13\.62±7\.01',r'56\.13±11\.84\s+62\.10±11\.36',
                r'Brock\s+0\.833\s+0\.782-0\.883',r'PPV\s+2\.51\s+2\.12\s+2\.63\s+3\.13',
                r'NPV\s+0\.27\s+0\.47\s+0\.41\s+0\.26',r'\+LR\(%\)\s+34\.18\s+30\.43\s+35\.19\s+39\.29',
                r'-LR\(%\)\s+94\.70\s+91\.19\s+92\.11\s+94\.86'):
        assert re.search(pat,l),pat
    w=texts['wang.pdf']
    assert '5.553,7×' in w and '直径（mm）' in w and '0.942和0.970' in w
    x=ET.fromstring(doc['mcwilliams.xml'])
    tab=x.find('.//table-wrap[@id="T2"]')
    ftn=tab.find('.//fn[@id="TFN8"]'); ft=' '.join(''.join(ftn.itertext()).split())
    mathml=ftn.find('.//{http://www.w3.org/1998/Math/MathML}math')
    assert 'multiple fractional polynomial' in ft and ''.join(mathml.itertext())=='((Nodulesize10)-0.5)-1.58113883'
    ns={'m':'http://www.w3.org/1998/Math/MathML'}
    fraction=mathml.find('.//m:mfrac',ns)
    assert len(fraction)==2 and ''.join(fraction[0].itertext())=='Nodulesize' and fraction[1].text=='10'
    exponent=mathml.find('.//m:msup',ns)
    assert len(exponent)==2 and ''.join(exponent[1].itertext())=='-0.5'
    t2=' '.join(''.join(tab.itertext()).split()); assert '−5.5537' in t2 and '−5.3854' in t2
    whole=' '.join(''.join(x.itertext()).split())
    assert '0.970 (95% CI, 0.947 to 0.986) in model 2a' in whole
    assert 'spiculation were not collected in the BCCA studies' in whole
    with zipfile.ZipFile(io.BytesIO(doc['meta-cdn2.docx'])) as z: dx=ET.fromstring(z.read('word/document.xml'))
    wn={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    def read_row(tr):
        return [''.join(t.text or '' for t in td.findall('.//w:t',wn)) for td in tr.findall('w:tc',wn)]
    matches=[row for tr in dx.findall('.//w:tr',wn) if len(row:=read_row(tr))>2 and row[:2]==['28','Liu-2023']]
    assert len(matches)==2 and matches[0][3]=='479' and '0.833（0.782-0.883）' in matches[1] and 'full model' in matches[1]
    source_state={'liu_pages_formula_diameters_ages_aucs_and_labels':True,
                  'wang_untransformed_mm':True,'mcwilliams_mathml_sha':True,
                  'meta_supplement_rows':matches}

# For score = const - b*(d - a*age) + K, the margin in logit units
# from categorical variables is at most max(K)-min(K) for any pair.
ib=abs(f['diameter']); a=f['age']/ib
span=sum(f[k] for k in ('female','family','emphysema','upper','spic','partsolid'))-f['nonsolid']
delta=span/ib
def moment_bound(round_pad):
    logit_d_mean_min=(m['diameter_mean']-b['diameter_mean']-2*round_pad)-a*(m['age_mean']-b['age_mean']+2*round_pad)
    # Population SD <= published sample SD. Covariance gets the least favorable sign.
    var_max=sum((h['diameter_sample_sd']+round_pad+a*(h['age_sample_sd']+round_pad))**2 for h in (m,b))
    gap=logit_d_mean_min-delta
    assert gap>0
    return {'difference_mean_lower_mm':logit_d_mean_min,'difference_variance_upper_mm2':var_max,
            'mm_gap_over_categorical_span':gap,'AUC_high_score_malignant_upper':var_max/(var_max+gap**2)}

def probability(age,d,number=1,female=0,family=0,emphysema=0,upper=0,spic=0,density='solid',variant='full',literal=False):
    coeff=mc['full_with_spiculation' if variant=='full' else 'simple_with_spiculation']
    z= coeff['intercept']+coeff['diameter']*(d if literal else (d/mc['nodule_scale'])**mc['nodule_exponent']-mc['nodule_center'])
    z+=sum(coeff.get(k,0)*val for k,val in [('female',female),('family',family),('emphysema',emphysema),('upper',upper),('spic',spic)])
    if variant=='full':
        z+=coeff['age']*(age if literal else age-mc['age_center'])+coeff['count']*(number if literal else number-mc['count_center'])+coeff.get(density,0)
    return (math.exp(z)/(1+math.exp(z)) if z<0 else 1/(1+math.exp(-z)))*100

def values(tp,tn):
    npos=m['n']; nneg=b['n']; fn=npos-tp; fp=nneg-tn
    se=tp/npos; sp=tn/nneg
    return (se*100,sp*100,se/(1-sp),(1-se)/sp,100*tp/(tp+fp),100*tn/(tn+fn))
pairs={}
for name,row in liu['table3'].items():
    fits=[]
    for tp in range(1,m['n']):
        if f'{tp/m["n"]*100:.2f}'!=row[0]: continue
        for tn in range(1,b['n']):
            v=values(tp,tn)
            if tuple(f'{i:.2f}' for i in v[2:])==tuple(row[2:]): fits.append([tp,tn])
    assert len(fits)==1, (name,fits)
    p,n=fits[0]; v=values(p,n)
    pairs[name]={'TP':p,'FN':m['n']-p,'TN':n,'FP':b['n']-n,
                'calc_formatted':dict(zip(['sensitivity_percent','specificity_percent','LR+','LR-','PPV_percent','NPV_percent'],[f'{i:.2f}' for i in v])),
                'printed_row_order':liu['table3_printed_row_order'],'printed_values':row,
                'specificity_matches':f'{v[1]:.2f}'==row[1]}
result={
    'categorical_total_span_logit':span,'categorical_total_span_mm_equivalent':delta,'age_per_mm_equivalent':a,
    'point_values_bound':moment_bound(0),'conservative_rounded_means_and_sds':moment_bound(.005),
    'printed_high_score_AUC':liu['table2_Brock_AUC'],
    'synthetic_inputs_example_percent':[{'d_mm':d,
      'original_2b':probability(62,d),'as_printed_2023':probability(62,d,literal=True),
      'original_1b':probability(62,d,variant='simple'),'as_printed_2021':probability(62,d,variant='simple',literal=True)} for d in (4,8,12)],
    'table3_reconstruction':pairs,
}
if source_state: result['source_verification']=source_state
print(json.dumps(result,ensure_ascii=False,indent=2))
