#!/usr/bin/env python3
"""Reproduce public figure counts and exact residual-df inference from summary statistics."""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
import subprocess
import urllib.request
from xml.etree import ElementTree as ET

import fitz
from openpyxl import load_workbook
from PIL import Image
from scipy.stats import t


def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--source-dir',type=Path)
    p=arg.parse_args()
    manifest=json.loads(Path(__file__).with_name('eqtl-sources.json').read_text())
    d={}
    for k,v in manifest.items():
        if p.source_dir:
            content=(p.source_dir/v['filename']).read_bytes()
        else:
            with urllib.request.urlopen(v['url'],timeout=90) as r:
                content=r.read()
        assert sha256(content).hexdigest()==v['sha256'],v['filename']
        d[k]=content
    x=ET.fromstring(d['article_jats'])
    ps=[' '.join(''.join(p.itertext()).split()) for p in x.iter('p')]
    sample=next(p for p in ps if '67 serous cystadenocarcinoma' in p)
    m=re.search(r'(\d+) Chinese ovarian cancer patients.+?(\d+) serous cystadenocarcinoma, (\d+) endometrioid adenocarcinoma, and (\d+) other',sample)
    assert m
    initial,serous,eno,other=map(int,m.groups())
    assert serous+eno+other==initial==112
    method=next(p for p in ps if 'After removing outliers' in p and 'grade' in p and 'TPM' in p)
    assert all(m in method for m in ('CNV','methylation','age','stage','grade','ENOC'))
    cap=next(f for f in x.iter('fig') if f.get('id')=='Fig3').find('caption')
    title=' '.join(''.join(cap.itertext()).split())
    assert 'outlier samples' in title and 'regression adjusted' in title

    doc=fitz.open(stream=d['article_pdf'],filetype='pdf')
    assert 99 in [q[0] for q in doc[5].get_images()]
    im=Image.open(BytesIO(doc.extract_image(99)['image']))
    assert im.size==(1975,1480)
    results=[]
    for roi in ((100,672,625,730),(110,679,610,723),(98,676,625,725)):
        buf=BytesIO()
        im.crop(roi).resize((1050,106)).save(buf,format='PNG')
        a=subprocess.run(['tesseract','stdin','stdout','--psm','7'],input=buf.getvalue(),
                         capture_output=True,check=True).stdout.decode()
        results.append({g:int(n) for g,n in re.findall(r'\b(AA|AC|CC)\s*\(n\s*=\s*(\d+)\)',a)})
    assert all(v=={'AA':4,'AC':28,'CC':68} for v in results)
    counts=results[0]
    n=sum(counts.values())

    w=load_workbook(BytesIO(d['supplementary_data5']),read_only=True,data_only=True)
    rows=list(w.worksheets[0].values)
    assert rows[1][0].strip()=='Chinese samples'
    g0,g1,ra,ea,beta,se,reported=rows[3][:7]
    assert (g0,g1,ra,ea)==('BHLHE40-AS1','rs9311399','C','A')
    stat=beta/se
    possible_df=[v for v in range(1,initial+1) if abs(2*t.sf(abs(stat),v)-reported)<1e-12]
    assert possible_df==[98]

    min_eno=max(0,eno-(initial-n))
    max_eno=min(eno,n)
    sx=2*counts['AA']+counts['AC']
    sxx=4*counts['AA']+counts['AC']
    def gram(eAA,eAC,eCC):
        en=eAA+eAC+eCC
        sxz=2*eAA+eAC
        # Gram matrix of columns 1, A-dose, ENOC dummy. Integer determinant.
        return n*(sxx*en-sxz*sxz)-sx*(sx*en-en*sxz)+en*(sx*sxz-sxx*en)
    determinants=[]
    for eAA in range(counts['AA']+1):
        for eAC in range(counts['AC']+1):
            for eCC in range(counts['CC']+1):
                if min_eno<=eAA+eAC+eCC<=max_eno:
                    determinants.append(gram(eAA,eAC,eCC))
    assert min(determinants)>0 and gram(0,0,0)==0
    print(json.dumps({
      'figure_3a_axis_counts_cross_crop_controls':results,
      'original_tianjin_tissue_n':initial,'original_serous_ENOC_other':[serous,eno,other],
      'plotted_n':n, 'maximum_rows_absent_if_plot_is_a_subset':initial-n,
      'same_100_rows_UNADJUSTED_dose_model_df':n-2,
      'lower_upper_ENOC_n_if_plot_is_a_subset':[min_eno,max_eno],
      'rank_control':{'admissible_synthetic_ENOC_allocations':len(determinants),
          'min_intercept_dosage_ENOC_gram_determinant':min(determinants),
          'constant_dummy_negative_control_determinant':gram(0,0,0),
          'max_standard_df_after_NONCONSTANT_ENOC_indicator_in_same_100_rows':n-3},
      'data5_BHLHE40_AS1_rs9311399':{'beta':beta,'SE':se,'P':reported, 'unique_implied_t_df':possible_df[0],
             't_statistic_conditional_on_printed_beta_SE':stat,
             'p_with_df_97_if_same_statistic':float(2*t.sf(abs(stat),97)),
             'p_with_df98_from_table_beta_and_SE':float(2*t.sf(abs(stat),98))}
    },sort_keys=True,indent=2))

if __name__=='__main__':
    main()
