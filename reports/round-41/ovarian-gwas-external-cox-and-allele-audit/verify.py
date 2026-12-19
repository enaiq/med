#!/usr/bin/env python3
"""Reproduce published cohort summaries, Cox bounds and allele labels; no participant data."""
import argparse
from collections import Counter
import hashlib
import io
import json
import math
from pathlib import Path
import re
import subprocess
import urllib.request
from xml.etree import ElementTree as ET

import numpy as np
import fitz
from PIL import Image
from openpyxl import load_workbook
from scipy.stats import norm, t, chi2

HERE=Path(__file__).resolve().parent
Z=float(norm.ppf(.975))


def load_source(d,local):
    if local:
        data=(local/d['filename']).read_bytes()
    else:
        with urllib.request.urlopen(d['url'],timeout=100) as r:
            data=r.read()
    assert hashlib.sha256(data).hexdigest()==d['sha256'],d['filename']
    return data


def pdf_text(raw):
    return subprocess.run(["pdftotext","-layout","-","-"],input=raw,capture_output=True,
                          check=True).stdout.decode()


def ws(x):
    return list(load_workbook(io.BytesIO(x),read_only=True,data_only=True).worksheets[0].values)


def tx(e):
    return "".join(e.itertext()).strip()


def list_table(e,id):
    z=next(u for u in e.iter("table-wrap") if u.attrib.get("id")==id)
    return [[tx(c) for c in r] for r in z.iter("tr")]


def rows_main(e):
    t1=list_table(e,'Tab1')
    t2=list_table(e,'Tab2')
    headers=t1[1]
    sample=[int(re.search(r'N\s*=\s*(\d+)',s)[1]) for s in headers]
    assert sample==[337,1009,199,585]
    def t2_count(i):
        return int(re.search(r'^\s*(\d+)',t2[i][1])[1])
    gg={k:[t2_count(i) for i in range(start,start+3)] for k,start in
        (('SOCS',2),('TOCS',6),('Combined',10))}
    assert gg=={'SOCS':[962,354,29],'TOCS':[540,224,20],'Combined':[1502,578,49]}
    assert sum(gg['SOCS'])==1345 and sum(gg['TOCS'])==784
    mr=next(r[1:] for r in t1 if r[0].startswith('Mortality'))
    rates=[]
    for n,z in zip(sample,mr[:4]):
        x=float(z)
        rates.append([k for k in range(n+1) if abs(100*k/n-x)<.05])
    ps=next(tx(p) for p in e.iter('p') if '588 deaths' in tx(p))
    assert '5697 person-years' in ps
    compatible=[]
    import itertools
    for v in itertools.product(*rates):
        if sum(v)==588:
            compatible.append(v)
    assert compatible==[(162,169,96,161)]
    return {'group_sizes_S1_S2_T1_T2':sample,'case_genotypes_table2':gg,
            'inferred_observed_death_counts_from_both_sources':compatible[0],
            'genotype_count_effect_G_frequency':{k:(n[1]+2*n[2])/(2*sum(n)) for k,n in gg.items()},
            'expected_missing_hard_calls':sum(sample)-sum(gg['Combined'])}


def ratio_model(z,n_max):
    h,low,high,p=z
    # Use the largest possible endpoint ratio and largest possible |log HR|,
    # permitting the nearest rounding interval for all printed table values.
    hg=(h-.005,h+.005)
    rg=(high+.005)/(low-.005)
    var_required=(2*Z/math.log(rg))**2
    z_cap=math.sqrt(n_max)*max(abs(math.log(v)) for v in hg)
    def LR_upper(theta):
        return 2*n_max*max(0., math.exp(theta)-1-theta)
    edges=[LR_upper(math.log((low-.005)/(h+.005))),
           LR_upper(math.log((high+.005)/(h-.005)))]
    # Endpoints required to have likelihood-ratio statistic 3.841 for profiling.
    threshold=float(chi2.ppf(.95,1))
    mids=[math.sqrt((low-.005)*(high-.005)),math.sqrt((low+.005)*(high+.005))]
    return {
        'printed_HR_CI_and_P':z,
        'printed_U_over_L':high/low,
        'max_U_over_L_under_rounding':rg,
        'max_possible_Cox_information_from_group_event_bound':n_max,
        'smallest_model_based_SE':1/math.sqrt(n_max),
        'min_Wald_CI_U_over_L':math.exp(2*Z/math.sqrt(n_max)),
        'min_group_events_required_by_printed_Wald_CI_width_even_with_rounding':math.ceil(var_required),
        'min_two_sided_model_based_Wald_P_from_printed_HR_with_rounding':float(2*norm.sf(z_cap)),
        'printed_p_compatible_as_model_based_Wald_with_rounding':p+.0005>=float(2*norm.sf(z_cap)),
        'log_Wald_GEOMEAN_range_given_printed_endpoints':mids,
        'wald_point_and_center_can_overlap_after_rounding':hg[1]>=mids[0] and hg[0]<=mids[1],
        'conservative_LR_max_at_reported_CI_endpoints':edges,
        'endpoint_acceptability_under_standard_profile_LR': [v>=threshold for v in edges],
        'profile_LR_95_percent_chi_squared_cutoff':threshold,
    }


def extra_validation(pdf,e):
    ps=next(tx(p) for p in e.iter('p') if 'independent validation' in tx(p) and '304' in tx(p))
    assert 'adjusted HR' in ps and '1.79' in ps
    meth=next(tx(p) for p in e.iter('p') if 'Zhejiang Cancer Hospital' in tx(p))
    assert '304' in meth
    s=pdf.split("Supplementary Table S3. Associations between rs7631664 and overall survival",1)[1].split("Supplementary Table S4",1)[0]
    n=[]
    for term in ('AA','AG','GG'):
        m=re.search(r'(?m)^\s*'+term+r'\s+(\d+)\s+\(',s)
        n.append(int(m[1]))
    assert n==[228,73,3]
    resolved={}
    for term in ('AG','GG','Additive model'):
        line=next(q for q in s.splitlines() if q.lstrip().startswith(term+' '))
        pieces=re.findall(r'(\d+\.\d+)\s*\((\d+\.\d+)-(\d+\.\d+)\)\s+(\d+\.\d+)',line)
        assert len(pieces)==2,line
        resolved[term]=[tuple(map(float,x)) for x in pieces]
    stats={'zhejiang_n':sum(n),'genotype_counts_AA_AG_GG':n}
    stats['categorical_GG']={k:ratio_model(v,n[-1]) for k,v in zip(('basic','adjusted'),resolved['GG'])}
    stats['categorical_AG_control']={k:ratio_model(v,n[-2]) for k,v in zip(('basic','adjusted'),resolved['AG'])}
    stats['additive_dosage_control']={}
    for k,v in zip(('basic','adjusted'),resolved['Additive model']):
        h,l,u,p=v
        se=math.log(u/l)/(2*Z)
        pp=float(2*norm.sf(abs(math.log(h))/se))
        stats['additive_dosage_control'][k]={'printed':v,'approximate_two_sided_Wald_P':pp}
    assert [r['min_group_events_required_by_printed_Wald_CI_width_even_with_rounding'] for r in stats['categorical_GG'].values()]==[4,9]
    assert [r['endpoint_acceptability_under_standard_profile_LR'] for r in stats['categorical_GG'].values()]==[[False,True],[False,False]]
    assert all(r['wald_point_and_center_can_overlap_after_rounding'] for r in stats['categorical_AG_control'].values())
    assert round(stats['additive_dosage_control']['adjusted']['approximate_two_sided_Wald_P'],3)==.027
    return stats


def read_s1(pdf):
    s=pdf.split("Supplementary Table S1.",1)[1].split("Abbreviations: SOCS,",1)[0]
    q=r'([0-9]+\.?[0-9]*)'
    trip=r'\s+'.join([q,q+r'\s*\('+q+'-'+q+r'\)',r'([0-9.Ee+-]+)'])
    result={}
    for row in s.splitlines():
        if not row.lstrip().startswith('rs'):
            continue
        m=re.fullmatch(r'\s*(rs[0-9]+)\s+(\d+)\s+(\d+)\s+(\S+)\s+(\S+)\s+'+trip+r'\s+'+trip+r'\s+'+trip+r'\s*',row)
        assert m,row
        f=m.groups()
        result[f[0]]={'allele_label':f[4],
                      'stage_tuples_eaf_HR_low_high_P':[[float(x) for x in f[i:i+5]] for i in (5,10,15)]}
    assert len(result)==31
    return result


def meta(a,b):
    aa=np.log([a[0],b[0]])
    se=(np.log([a[2],b[2]])-np.log([a[1],b[1]]))/(2*Z)
    w=1/se**2
    eff=float(np.dot(aa,w)/w.sum())
    es=float(1/math.sqrt(w.sum()))
    return [float(x) for x in (math.exp(eff),math.exp(eff-Z*es),math.exp(eff+Z*es),2*norm.sf(abs(eff)/es))]


def main_gwas(s,pdf,e,d1,d2):
    records=read_s1(pdf)
    outliers={}
    centers={}
    replicate=[]
    for id,v in records.items():
        a,b,c=v['stage_tuples_eaf_HR_low_high_P']
        lo,hi=sorted([a[0],b[0]])
        if b[-1]<.1 and (a[1]-1)*(b[1]-1)>0:
            replicate.append(id)
        if c[0]<lo-.0001 or c[0]>hi+.0001:
            outliers[id]={**v,'combined_complement_inside_stage_range':lo<1-c[0]<hi,
                          'combined_HR_if_switch_effect_allele':1/c[1]}
        for lab,r in zip(('SOCS','TOCS','Combined'),(a,b,c)):
            h,l,u=r[1:4]
            lower_center=math.sqrt((l-.005)*(u-.005)); upper_center=math.sqrt((l+.005)*(u+.005))
            gap=max(lower_center-(h+.005), (h-.005)-upper_center, 0.)
            if gap>0:
                centers[id]={'cohort':lab,'reported_HR_low_high_p':r[1:],
                             'min_separation_between_rounded_point_and_center':gap}
    assert replicate==['rs7631664','rs142897723']
    assert list(outliers)==['rs2582403','rs178903'] and all(x['combined_complement_inside_stage_range'] for x in outliers.values())
    assert [k for k,v in centers.items() if v['min_separation_between_rounded_point_and_center']>.001]==['rs2428928']
    lead=records['rs7631664']
    assert lead['allele_label']=='A/G'
    data1=next(x for x in ws(d1) if x[0]=='rs7631664')
    assert data1[8]==lead['stage_tuples_eaf_HR_low_high_P'][2][-1]==8.9e-10
    assert data1[5]==lead['stage_tuples_eaf_HR_low_high_P'][2][0]==.1521
    g=s['genotype_count_effect_G_frequency']
    contrast={k:{'S1_EAF':x[0],'proportion_from_Table_2_counts':g[k],
                 'deviation':x[0]-g[k]} for k,x in zip(('SOCS','TOCS','Combined'),lead['stage_tuples_eaf_HR_low_high_P'])}
    assert contrast['TOCS']['S1_EAF']==.1517 and abs(g['TOCS']-264/1568)<1e-14
    # Strong positive control: compute fixed effects across the two published stages.
    joint=meta(*(p[1:4] for p in lead['stage_tuples_eaf_HR_low_high_P'][:2]))
    assert 1.58<joint[0]<1.59 and .85<joint[3]/8.9e-10<1.15
    inputs=lead['stage_tuples_eaf_HR_low_high_P'][:2]
    beta_ivw=[math.log(v[1]) for v in inputs]
    se_from_p=[abs(b)/float(norm.isf(v[-1]/2)) for b,v in zip(beta_ivw,inputs)]
    w=[1/S**2 for S in se_from_p]
    beta_p=sum(q*b for q,b in zip(w,beta_ivw))/sum(w)
    se_p=1/math.sqrt(sum(w))
    joint_from_p=[math.exp(beta_p),math.exp(beta_p-Z*se_p),math.exp(beta_p+Z*se_p),float(2*norm.sf(abs(beta_p)/se_p))]
    # The HGSOC workbook carries higher precision, providing an independent control.
    hgsoc=[]
    for row in ws(d2)[3:]:
        if len(row)<17 or not str(row[2]).startswith('rs'):
            continue
        hgsoc.append((row,meta(row[5:8],row[9:12])))
    assert len(hgsoc)>70
    rels=[abs(u[3]-v[16])/v[16] for v,u in hgsoc if isinstance(v[16],(int,float))]
    hr_errors=[abs(u[0]-v[13]) for v,u in hgsoc]
    issue_text=next(tx(p) for p in e.iter('p') if 'The strongest association' in tx(p))
    assert '3.29' in issue_text and '8.94' in issue_text
    ccoc_line=next(r for r in pdf.splitlines() if re.search(r'^\s*CCOC\s+58/23/2\b',r))
    assert '3.73' in ccoc_line and '2.34' in ccoc_line
    return {
        'S1_number_rows':len(records),'same_effect_frequency_positive_weight_exceptions':outliers,
        'Wald_same_center_exceptions_under_rounding':centers,
        'S1_low_p_same_effect_replication_positive_control':replicate,
        'main_marker_in_S1':lead,
        'main_marker_S1_vs_genotype_count_frequency':contrast,
        'main_marker_Supplementary_Data_1_record':{'Alt':data1[3],'Ref':data1[4],
            'Eaf_Ref_column':data1[5],'Effect':data1[6],'StdErr':data1[7],'P':data1[8],'HR':data1[9]},
        'fixed_effect_recalculation_from_published_stage_hazard_ratios':joint,
        'fixed_effect_recalculation_from_published_stage_HR_and_P':joint_from_p,
        'HGSOC_summary_wb_fixed_effect_reconstruction_control':{'comparable_rows':len(hr_errors),
            'joint_HR_max_absolute_error':max(hr_errors),'joint_P_max_relative_error':max(rels)},
        'CCOC_stratum_reported_fits':{'main_text':[3.29,1.21,8.94],
                                   'S2_basic':[3.73,1.23,10.71],
                                   'S2_adjusted':[2.34,.78,7.06]}
    }


def eqtl(x):
    d={}
    k=None
    df_grid=np.arange(1,1001)
    for j,r in enumerate(ws(x),1):
        if str(r[0]).strip() in ("Chinese samples","TCGA samples"):
            k=r[0].strip();d[k]=[]
        elif str(r[1]).startswith("rs"):
            stat=r[4]/r[5]
            pp=2*t.sf(abs(stat),df_grid)
            candidates=df_grid[np.abs(pp-r[6])<1e-12]
            assert len(candidates)==1,j
            d[k].append((j,r,int(candidates[0])))
    diag={}
    for k,v in d.items():
        assert len(v)==35 
        av=sorted(float(r[6]) for _,r,n in v)
        m=len(av)
        fdr=np.minimum.accumulate((np.array(av)*m/np.arange(1,m+1))[::-1])[::-1]
        j,marker,df=next((j,r,n) for j,r,n in v if r[:2]==('BHLHE40-AS1','rs9311399'))
        diag[k]={'target_row':j,'target_beta':marker[4],'target_SE':marker[5],'target_P':marker[6],
                 'target_implied_student_t_df':df,'all_implied_df_frequency':dict(sorted(Counter(n for _,_,n in v).items())),
                 'tested_public_pairs':m,'smallest_raw_p':av[0],'smallest_BH_if_using_35_public_pairs':float(fdr[0])}
    a,b=diag['Chinese samples'],diag['TCGA samples']
    bf=a['target_beta']-b['target_beta'];se=math.hypot(a['target_SE'],b['target_SE'])
    return {**diag,'conditional_same_scale_independent_formal_difference':{
        'beta_difference':bf,'SE':se,'95_CI':[bf-Z*se,bf+Z*se],
        'P':float(2*norm.sf(abs(bf)/se))}}



def figure_label(supp, text, sources):
    # Only the two public text labels in an axis crop leave the OCR pipeline.
    ds=fitz.open(stream=supp, filetype="pdf")
    page=ds[3]
    assert 34 in [x[0] for x in page.get_images()]
    pix=page.get_pixmap(matrix=fitz.Matrix(3,3),alpha=False)
    panel=Image.frombytes('RGB',(pix.width,pix.height),pix.samples).crop((245,670,570,855)).convert('L')
    labels=[]
    for coords,suffix in (((78,43,233,148),'A'),((125,34,283,144),'G')):
        p=panel.crop(coords).rotate(-45,expand=True,fillcolor=255).resize((750,450))
        b=io.BytesIO(); p.save(b,format='PNG')
        raw=subprocess.run(['tesseract','stdin','stdout','--psm','11'],input=b.getvalue(),
                           capture_output=True,check=True).stdout.decode('utf-8')
        assert '7631664-'+suffix in raw,raw
        labels.append('rs7631664-'+suffix)
    cap=text.split('Supplementary Fig. S4.',1)[1].split('Supplementary Fig. S5.',1)[0]
    assert cap.count('rs7631644')==2 and 'rs7631664' not in cap

    def coordinate(n):
        d=json.loads(sources[f'refsnp_{n}'])
        assert d['refsnp_id']==str(n)
        raw=[]
        for p in d['primary_snapshot_data']['placements_with_allele']:
            a=p['placement_annot']
            if a['seq_type']!='refseq_chromosome' or a['is_aln_opposite_orientation']:
                continue
            if not any(t['assembly_name'].startswith('GRCh37') for t in a['seq_id_traits_by_assembly']):
                continue
            g={('chr3',c['allele']['spdi']['position']+1) for c in p['alleles']
               if c['allele']['spdi']['seq_id']=='NC_000003.11'}
            raw.extend(g)
        [xy]=raw
        return xy[1]

    p1,p2=coordinate(7631664),coordinate(7631644)
    assert (p1,p2)==(4751252,70158233)
    return {'page4_FigS4a_axis_OCR_labels':labels,'caption_variant_token_twice':'rs7631644',
            'RefSNP_GRCh37_one_based_chr3':{'rs7631664':p1,'rs7631644':p2}, 'separation_bp':p2-p1}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-dir',type=Path);a=p.parse_args()
    specs=json.loads((HERE/'sources.json').read_text())['files']
    file={k:load_source(f,a.source_dir) for k,f in specs.items()}
    e=ET.fromstring(file['journal_jats'])
    pdf=pdf_text(file['supplement'])
    s=rows_main(e)
    y={'primary_population_summary':s,
       'zhejiang_external_validation':extra_validation(pdf,e),
       'published_GWAS_meta_summaries':main_gwas(s,pdf,e,file['data1'],file['data2']),
       'published_expression_summary_optional_conditional_check':eqtl(file['data5']),
       'supp_figure_S4_variant_label_identity':figure_label(file['supplement'],pdf,file)}
    print(json.dumps(y,indent=2,sort_keys=True,allow_nan=False))


if __name__=='__main__':
    main()
