#!/usr/bin/env python3
"""Rebuild public aggregate evidence; --raw-dir validates original articles, tables, and registry."""
import argparse
import hashlib
import json
from functools import lru_cache
from math import comb, erfc, sqrt
from pathlib import Path
import re
import subprocess
import unicodedata
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent

def norm(x):
    return re.sub(r'\s+', '', unicodedata.normalize('NFKC', x)).casefold()

def textof(obj):
    return ''.join(obj.itertext())

def pdf(path):
    return subprocess.check_output(['pdftotext', '-layout', str(path), '-'], text=True)

def indexed_rows(root, ident):
    return [[norm(textof(c)) for c in tr] for tr in root.findall(f".//table-wrap[@id='{ident}']//tr")]

def anchors(doc, specs):
    s=norm(doc)
    return {str(x): norm(str(x)) in s for x in specs}

def pct(x,n):
    return 100*x/n

def complement(triple):
    p,lo,hi=triple
    return [100-p,100-hi,100-lo]

def free_integer_counts(n, rounded):
    return [k for k in range(n+1) if rounded-.5 <= pct(k,n) < rounded+.5]

def matching_confusion(n,sens,spec,ppv):
    def match(k,d,y):
        z=int(round(10*y))
        return (2*z-1)*d <= 2000*k < (2*z+1)*d
    out=[]
    for true_pos in range(1,n):
        neg=n-true_pos
        for tp in range(true_pos+1):
            if not match(tp,true_pos,sens): continue
            for tn in range(neg+1):
                fp=neg-tn
                if match(tn,neg,spec) and tp+fp and match(tp,tp+fp,ppv):
                    out.append([tp,fp,true_pos-tp,tn])
    return out

@lru_cache(maxsize=None)
def exact_mcnemar(b,c):
    if b+c==0: return 1.0
    return min(1.0,2*sum(comb(b+c,i) for i in range(min(b,c)+1)) / 2**(b+c))

def feasible_paired(n, a, b):
    # a,b: all observed assessments at each site and their agreement counts
    an,ag=a[:2]; bn,bg=b[:2]
    out=[]
    for m in range(an+bn-n,min(an,bn)+1):
        for i in range(max(0,ag-an+m),min(ag,m)+1):
            for j in range(max(0,bg-bn+m),min(bg,m)+1):
                for x in range(max(0,i+j-m),min(i,j)+1):
                    out.append((exact_mcnemar(i-x,j-x),m,x,i-x,j-x,m-i-j+x))
    return {'n_overlap_range':[an+bn-n,min(an,bn)],'feasible_tables':len(out),
            'min_p_and_witness_n_n11_n10_n01_n00':list(min(out)),
            'max_p_and_witness_n_n11_n10_n01_n00':list(max(out))}

def raw_checks(directory):
    specs={
        'china26.pdf':['44%~66%', '特异度为 45%', '成本效益低于积极监测', '9%~13% 未经治','12 个月随访时无病灶','一项系统综述报道红外线凝固', '60%（29/48）', '10.1007/s10350-004-6813-9'], 
        'china23.pdf':['4 459 例肛门 HSIL','癌的风险较观察组降低 57%'],
        'anchor.xml':['Of 4459 participants who underwent randomization, 4446', '173 per 100,000 person-years', '402 per 100,000 person-years', 'time to progression to anal cancer', '0.9% in the treatment group and 1.8%', '35 years of age or older'],
        'gaisa.xml':['38% (95% CI: 33%−44%) at 12 months','50% (95% CI: 44%−55%) at 12 months', 'HSIL-free at the ablation site', 'overall198', 'a single ablation treatment'],
        'lima.xml':[], 'lima-corr.xml':['incorrectly copied from the R output'],
        'pm-16044425.xml':['Excision of localized high-grade AIN was carried out in 28 patients','Three immunosuppressed patients developed invasive anal squamous carcinoma','63 (range 14-120) months'],
        'pm-16916390.xml':['invasive malignancy in eight patients despite undergoing surveillance','Regression following treatment or biopsy was seen in 25 patients'],
        'pm-28857936.xml':['performed at a single center','Ten male participants','qai.0000000000001535'],
        'pm-35522783.xml':['Ten participants from the identically conducted pilot','Fifty-one participants','48 participants returned','Sixty percent had no recurrence','dcr.0000000000002365'],
        'pm-14605579.xml':['53-year-old female','s10350-004-6813-9'],
        'pm-22899359.xml':['15 HIV-positive MSM with AIN 3','25 PDT-sessions','4/25 (16%)','lsm.22062'],
        'model-abs.xml':['do nothing was cost-effective until the age of 38 years','Active monitoring was the most effective approach in patients 29 years or younger','34-43 years'],
        'liu-abs.xml':['1255 18-to-34-year-old','916 were co-tested','467 underwent'],
        'irc-abs.xml':['We randomized 120 participants','62% vs 30%','complete clearance of index HSIL at month 12'],
        'li-abs.xml':['included 142 patients','95/124, perianal','84/120, anal canal','97.8% and 74.7%','90.9% and 66.7%','68.8%','50.8%'],
    }
    for filename,s in specs.items():
        path=directory/filename
        raw=pdf(path) if filename.endswith('.pdf') else textof(ET.parse(path).getroot())
        results=anchors(raw,s)
        if failed:=[a for a,ok in results.items() if not ok]:
            raise AssertionError((filename,failed))
    meta=json.loads((directory/'anchor-reg.json').read_text())
    assert meta['protocolSection']['identificationModule']['nctId']=='NCT02135419'
    assert meta['protocolSection']['designModule']['enrollmentInfo']=={'count':4446,'type':'ACTUAL'}
    old=indexed_rows(ET.parse(directory/'lima.xml').getroot(),'T2')
    new=indexed_rows(ET.parse(directory/'lima-corr.xml').getroot(),'ofad371-ILT1')
    assert old[1][4:8]==['82','(74–87)','45','(44–66)']
    assert new[1][4:8]==['82','(74–87)','45','(34–56)']
    assert old[2][4:8]==['44','(45–67)','79','(69–87)']
    assert new[2][4:8]==['56','(45–67)','79','(69–87)']
    assert old[3][4:8]==new[3][4:8]==['91','(82–95)','27','(21–33)']
    hashes={i:hashlib.sha256((directory/i).read_bytes()).hexdigest() for i in [*specs,'anchor-reg.json']}
    source_meta={row['file']:row for row in json.loads((HERE/'sources.json').read_text()) if 'file' in row}
    for f in ('china26.pdf','china23.pdf'):
        assert hashes[f]==source_meta[f]['snapshot_sha256'],(f,'fixed print PDF SHA')
    return {'protocol_n_source_checked':4446,'lima_cell_patterns':5,'text_anchors':sum(map(len,specs.values())),
            'raw_file_sha256':hashes}

def main(v):
    a=v['anchor']
    gt, gm=a['arm_n']; t, m=a['events']; rr0,rr1=a['rates_per100k_years']
    g=v['electrocautery_gaisa']
    n=g['baseline_n']; local, later, any_=g['crude_recurrence']
    r=v['rfa_publications']
    h=v['li_hra']; pa=h['perianal']; ca=h['anal_canal']; aa,bb,cc,dd=pa[1],pa[0]-pa[1],ca[1],ca[0]-ca[1]
    s=aa+bb+cc+dd; x2=s*(aa*dd-bb*cc)**2/((aa+bb)*(cc+dd)*(aa+cc)*(bb+dd))
    k=v['natural_history']; sch=k['scholefield']; wat=k['watson']
    return {
      'anchor':{'analyzed_n_check':gt+gm,'randomized_minus_analyzed':a['randomized']-a['primary_analysis'],
                'crude_progression_pct':[pct(t,gt),pct(m,gm)],'crude_difference_percentage_points':pct(m,gm)-pct(t,gt),
                'relative_rate_reduction_pct':100*(1-rr0/rr1),
                'km_48month_difference_percentage_points':a['four_year_km_pct'][1]-a['four_year_km_pct'][0]},
      'gaisa_12_month':{'site_free_point_low_high':complement(g['local_12mo_recurrence']),
                        'any_site_free_point_low_high':complement(g['overall_12mo_recurrence']),
                        'site_to_all_difference_percentage_points':g['overall_12mo_recurrence'][0]-g['local_12mo_recurrence'][0],
                        'crude_point_all_sites_at_variable_followup':pct(any_,n),
                        'crude_point_local':pct(local,n),
                        'crude_both_local_and_metachronous_by_inclusion_exclusion': local+later-any_},
      'rfa':{'returned_minus_treated':r['dual_center_evaluable']-r['dual_center_treated'],
              'publisher_integer_counts_compatible':free_integer_counts(r['dual_center_evaluable'],r['dual_center_recurrence_free_pct_rounded']),
              'china_pct':pct(r['china_recurrence_free_n'],r['dual_center_evaluable'])},
      'irc_index_clearance':{'printed_arm_difference_percentage_points':v['irc_goldstone']['index_hsil_complete_clearance_pct'][0]-v['irc_goldstone']['index_hsil_complete_clearance_pct'][1]},
      'photodynamic':{'initial_full_pct_of_sessions':pct(7,25),'persistent_full_pct_of_sessions':pct(4,25)},
      'lima':{'spec_delta_lo_hi':[v['lima_cytology']['any_sil_spec_corrected'][i]-v['lima_cytology']['any_sil_spec_old'][i] for i in [1,2]],
              'hsil_sensitivity_point_delta':v['lima_cytology']['hsil_sens_corrected'][0]-v['lima_cytology']['hsil_sens_old'][0]},
      'natural_history':{'scholefield_crude_ascc_pct':pct(sch['ascc'],sch['n']),'scholefield_excised_pct':pct(sch['excised'],sch['n']), 'watson_all_ain_ascc_pct':pct(wat['all_ascc'],wat['all_n'])},
      'li_hra':{'independent_pearson_chi2':x2,'independent_pearson_p':erfc(sqrt(x2/2)),
                'unique_matrices_tp_fp_fn_tn':[matching_confusion(a[0],*a[2:]) for a in [pa,ca]],
                'hypothetical_paired_bounds_assuming_one_assessment_each_site_per_person':feasible_paired(h['cohort_n'],pa,ca)}
    }

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--raw-dir',type=Path)
    args=p.parse_args()
    results=main(json.loads((HERE/'source-values.json').read_text()))
    if args.raw_dir:
        results['raw_checks']=raw_checks(args.raw_dir)
    print(json.dumps(results,ensure_ascii=False,sort_keys=True,indent=2))
