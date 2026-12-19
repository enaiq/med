#!/usr/bin/env python3
"""Aggregate comparators for Shi et al., Supplementary Fig. S6."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import urllib.request

import fitz
import numpy as np
from scipy.stats import chi2_contingency, fisher_exact, ttest_ind

HERE=Path(__file__).resolve().parent
MAIN=HERE.parent/'mtc-srfs-tnxb-audit'/'verify.py'
SNAME='41421_2022_479_MOESM1_ESM.pdf'
URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC9640541.1/'+SNAME
SHA='5f24ee510723aa69f9bb4db9e5a9f3274a4e4144cc4fe691778e750a0a10d321'


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache',type=Path,default=HERE/'source_cache')
    ap.add_argument('--offline',action='store_true')
    opt=ap.parse_args()
    spec=importlib.util.spec_from_file_location('mtc_main_verify',MAIN)
    base=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(base)
    src=base.inputs(opt.cache,opt.offline)
    path=opt.cache/SNAME
    if not path.exists():
        if opt.offline: raise FileNotFoundError(path)
        req=urllib.request.Request(URL,headers={'User-Agent':'MedAggregateAudit/1.0'})
        with urllib.request.urlopen(req,timeout=90) as src_pdf:
            path.write_bytes(src_pdf.read())
    with path.open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==SHA
    with fitz.open(path) as p:
        text=' '.join((p[15].get_text()+p[16].get_text()).split())
        assert 'Supplementary Fig. S6 Clinical Relevance of Tenascins' in text
        assert 'p-values are calculated with Fisher’s exact test' in text
    t,e,ok,sub,gen,ab,records,_=base.data(src)
    late=np.array([r['TNM stage'] in ('III','IV') for r in records])
    stage={}
    for name,printed in [('TNC',1.36e-5),('TNXB',4.28e-4)]:
        h=ab[name]>np.median(ab[name])
        m=[[int(sum(g&s)) for s in (late,~late)] for g in (h,~h)]
        fisher=float(fisher_exact(m).pvalue)
        yates=float(chi2_contingency(m,correction=True).pvalue)
        pearson=float(chi2_contingency(m,correction=False).pvalue)
        stage[name]={'rows_high_low_columns_III_IV_then_I_II':m,'printed_P':printed,
            'Fisher_two_sided_P':fisher,'Yates_chi_square_P':yates,'ordinary_chi_square_P':pearson,
            'Yates_three_significant_digits':float(f'{yates:.3g}'),'Yates_diff_from_printed':yates-printed}
    g=sub=='Metabolic'; b=sub=='Basal'
    x=ab['TNC'][g]; y=ab['TNC'][b]
    s6a={'printed_P':.0036,'Fig6d_TNXB_printed_P':.0036,'n_groups':[len(x),len(y)],
         'ordinary_Student_P':float(ttest_ind(x,y,equal_var=True).pvalue),
         'Welch_P':float(ttest_ind(x,y,equal_var=False).pvalue)}
    missing={}
    h=ab['TNXB']>np.median(ab['TNXB'])
    assert np.max(t[ok])==133 and sum(~ok&h)==3 and sum(~ok&~h)==6
    for month in (133,134):
        times=t.copy()
        times[~ok&h]=month; times[~ok&~h]=2
        missing[str(month)]={'high_missing_at_month':month,'low_missing_at_month':2,'ordinary_logrank_P':base.lr2(times,e,h)['P']}
    assert missing['133']['ordinary_logrank_P']<.05<missing['134']['ordinary_logrank_P']
    print(json.dumps({'source_S6':{'url':URL,'sha256':SHA,'one_based_figure_page':16},
         'S6a_TNC_Metabolic_Basal':s6a,'S6d_stage':stage,'missing_time_boundary_scenario_TNXB':missing},indent=2))

if __name__=='__main__':
    main()
