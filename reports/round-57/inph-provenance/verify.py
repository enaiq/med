#!/usr/bin/env python3
"""Reproduce aggregate iNPH audits; only group totals leave this program."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
import csv
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
from subprocess import check_call, check_output
from tempfile import TemporaryDirectory
import math
from fractions import Fraction
from itertools import product
from scipy import stats
from openpyxl import load_workbook
from PIL import Image
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent


def arguments():
    p = ArgumentParser(description=__doc__)
    p.add_argument('--cache-dir', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--offline', action='store_true')
    return p.parse_args()


def file_hash(p):
    with p.open('rb') as f:
        return sha256_stream(f)


def sha256_stream(f):
    h = sha256()
    for x in iter(lambda: f.read(1 << 20), b''):
        h.update(x)
    return h.hexdigest()


def stage_inputs(args, entries):
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    def ensure(z):
        f = args.cache_dir / z['file']
        if not f.exists():
            if args.offline:
                raise FileNotFoundError(f)
            tmp = f.with_suffix(f.suffix+'.part')
            check_call(['curl','-fsSL','--retry','2','--max-time','240',z['url'],'-o',str(tmp)])
            if file_hash(tmp) != z['sha256'] or tmp.stat().st_size != z['bytes']:
                raise ValueError('Source snapshot mismatch: '+f.name)
            tmp.replace(f)
        elif file_hash(f) != z['sha256'] or f.stat().st_size != z['bytes']:
            raise ValueError('Source snapshot mismatch: '+f.name)
        return f.name, f
    with ThreadPoolExecutor(max_workers=8) as p:
        return dict(p.map(ensure, entries))



def pdf_pages(p):
    return [re.sub(r'\s+',' ',s).strip() for s in check_output(['pdftotext','-layout',str(p),'-']).decode().split('\f') if s.strip()]


def page(p,*queries):
    hits=[i for i,x in enumerate(p,1) if all(q.casefold() in x.casefold() for q in queries)]
    assert hits,queries
    return hits


def wb(p,s):
    book=load_workbook(p,read_only=True,data_only=True)
    try:return list(book[s].values)
    finally:book.close()


def md_kong(fs):
    src=pdf_pages(fs['Kong.pdf'])
    pg1=page(src,'19/18','12/8','99.71±18.20','-8.729')
    pg2=page(src,'-0.240','0.136','-0.478','0.002','0.492','0.001')
    pg3=page(src,'-0.169','0.297','-0.395','0.012','0.386','0.014')
    pg4=page(src,'0.227','0.808','101.19±13.76','96.32±13.96')
    pg5=page(src,'0.35±0.03','125.35±8.31','-7.374','0.032')
    n1,n0=37,20
    sex=[[19,18],[12,8]]
    sx=stats.chi2_contingency(sex,correction=False);sy=stats.chi2_contingency(sex,correction=True)
    ps={}
    for name,ar in {'MMSE':[(-.240,.136),(-.478,.002),(.492,.001),(.183,.287),(.145,.407),(.179,.269),(-.136,.449)],
                    'MoCA':[(-.169,.297),(-.395,.012),(.386,.014),(.176,.306),(.208,.229),(.061,.709),(.002,.990)]}.items():
        for label,(r,p) in zip(['csf_ratio','gray_ratio','white_ratio','age','symptom_duration','callosal_angle','Evans_index'],ar):
            pp=lambda rr,n: float(2*stats.t.sf(rr*math.sqrt((n-2)/(1-rr**2)),n-2))
            # Accept rounding intervals for both r and p; compare p direction monotonically.
            nr=[n for n in range(3,121) if pp(abs(r)+.0005,n)<p+.0005 and pp(max(0.,abs(r)-.0005),n)>p-.0005]
            assert nr and max(nr)<120
            ps[name+'/'+label]=dict(printed_r=r,printed_p=p,ordinary_p_at_reported_n37=pp(abs(r),37),rounding_compatible_n=nr)
    def t_from(x,y,sx,sy,a,b,equal):
        se2=((a-1)*sx*sx+(b-1)*sy*sy)/(a+b-2)*(1/a+1/b) if equal else sx*sx/a+sy*sy/b
        return (x-y)/math.sqrt(se2)
    full=[]
    for flavor in (True,False):
        z=[t_from(*r,n1,n0,flavor) for r in product(*[(q-.005,q+.005) for q in (99.71,125.42,18.20,8.32)])]
        full.append([min(z),max(z)])
    def combine(vals):
        res=[]
        for x,y,sx,sy in product(*[(q-.005,q+.005) for q in vals]):
            mu=(26*x+11*y)/37
            s=math.sqrt((25*sx*sx+10*sy*sy+26*11/37*(x-y)**2)/36)
            res.append((mu,s))
        return dict(mean=[min(m for m,s in res),max(m for m,s in res)],sample_sd=[min(s for m,s in res),max(s for m,s in res)])
    age_t=t_from(74.5,71.8,8.13,5.42,n1,n0,True)
    def score_check(m,n):
        q=Fraction(m); h=Fraction(1,200)
        bounds=((q-h)*n,(q+h)*n)
        ints=[k for k in range(math.ceil(bounds[0]),math.ceil(bounds[1]))]
        return dict(displayed_mean=float(q),n=n,allowed_integer_sums=ints,sum_interval=[float(y) for y in bounds])
    raw_score_mean={'MoCA_n37':score_check('14.91',37),'MMSE_n37':score_check('20.78',37),
                    'MoCA_feasible_n_up_to_37_if_raw_integers':[n for n in range(1,38) if score_check('14.91',n)['allowed_integer_sums']],
                    'printed_PDF_page':page(src,'20.78±7.16','14.91±7.16')}
    return dict(integer_scale_mean=raw_score_mean,original_PDF_pages=[pg1,pg2,pg3,pg4,pg5],original_table_dimensions={f:Image.open(fs[f]).size for f in fs if f.startswith('Kong-T')},
                cohort_sizes=[37,20],subgroup_sizes=[26,11],sex={'counts':sex,'printed_chisq':2.000,'printed_p':.368,
                    'pearson_stat':float(sx.statistic),'pearson_p':float(sx.pvalue),'yates_p':float(sy.pvalue),'fisher_2s_p':float(stats.fisher_exact(sex).pvalue),
                    'if_chisq_2_df1_p':float(stats.chi2.sf(2,1)),'if_chisq_2_df2_p':float(stats.chi2.sf(2,2))},
                pearson_table_rows=ps,pearson_rows_requiring_n_above37=sum(min(q['rounding_compatible_n'])>37 for q in ps.values()),
                visible_t_table4_csf={'printed_t':.227,'printed_p':.808,'two_sided_p_at_df35':float(2*stats.t.sf(.227,35)),
                                     'all_df_minimum_with_printed_t_rounding':float(2*stats.norm.sf(.2275))},
                CC_angle_full_t={'printed':-8.729,'rounding_bound_equal_variance':full[0],'rounding_bound_welch':full[1]},
                full_37_from_subgroups={'callosal_angle':combine((101.19,96.32,13.76,13.96)), 'Evans_index':combine((.35,.35,.02,.03))},
                full_cohort_printed_angle=[99.71,18.20],full_cohort_printed_EI=[.35,.04],
                age_positive_control={'printed_t':1.335,'printed_p':.187,'t_from_midpoints':age_t,'p_from_printed_t':float(2*stats.t.sf(1.335,55))})


def usable(n):
    return isinstance(n,(int,float)) and math.isfinite(n)


def grouped_sheets(fs):
    a=wb(fs['mmc3.xlsx'],'Table S1A')[3:]; b=wb(fs['mmc3.xlsx'],'Table S1B')[3:]
    def sample(s):
        k=re.fullmatch(r'(NPH|Control)(\d+)-(LCSF|pre-VCSF|post-VCSF)',s.strip(),re.I) if isinstance(s,str) else None
        if not k:return None
        prefix,n,phase=k.groups()
        return prefix+'_'+n,(prefix+'_' if phase=='LCSF' else '')+phase
    phases=defaultdict(set); reg={}; br=set(); phase_count=Counter(); person_visits=Counter()
    for row in a:
        x=sample(row[0]);
        if x is None:continue
        person,g=x
        assert row[1] not in reg
        phases[g].add(person); phase_count[g]+=1;person_visits[person]+=1;reg[row[1]]=x
        if isinstance(row[2],str):br.add(row[2])
    v={x[0] for r in b if (x:=sample(r[0])) is not None}
    visit_names=list(phase_count)
    assert len(reg)==73 and len(person_visits)==53 and len(v)==33 and len(v&set(person_visits))==21
    for g in ['pre-VCSF','post-VCSF']:
        assert len(phases[g])==10 and phases[g] <= phases['NPH_LCSF']
    assert phases['pre-VCSF']==phases['post-VCSF']
    matrix=wb(fs['mmc4.xlsx'],'Table S2A'); assert '73 individuals' in matrix[0][0]
    headers=matrix[2][4:]; assert len(headers)==len(set(headers))==73
    unknown=set(headers)-reg.keys(); omitted=reg.keys()-set(headers); assert len(unknown)==len(omitted)==1 and not unknown&br
    columns={g:[I for I,k in enumerate(headers) if reg.get(k,(None,None))[1]==g] for g in visit_names}
    rows=[r[4:] for r in matrix[3:] if isinstance(r[0],str)]; assert len(rows)==2762
    full=sum(all(usable(z) for z in k) for k in rows)
    def in_all_groups(cols): return sum(all(any(usable(r[i]) for i in ii) for ii in cols.values()) for r in rows)
    all_known=in_all_groups(columns)
    uix=headers.index(next(iter(unknown)))
    possible_reassign={g:in_all_groups({k:v+([uix] if k==g else []) for k,v in columns.items()}) for g in columns}
    assert full==1192 and all_known==1684
    # S1 contains shared patient labels across technical modalities; no records leave the function.
    return dict(S1A_sample_rows=len(reg),S1A_distinct_local_subject_codes=len(person_visits),S1A_sample_phase_counts=dict(phase_count),
                intraoperative_and_postoperative_matching_people=len(phases['pre-VCSF']&phases['post-VCSF']),
                all_VCSF_people_already_NPH_lumbar=len(phases['pre-VCSF']&phases['NPH_LCSF']),
                S1B_sample_rows=len(v),S1B_discovery_participants_repeated=len(v&set(person_visits)),S1B_new_participants=len(v-set(person_visits)),
                S2A_proteins=len(rows),S2A_assay_columns=len(headers),S2A_assay_columns_matching_S1A_batch_exact=len(set(headers)&reg.keys()),
                S2A_one_unmatched_excluded_from_stratified_check=len(unknown),S2A_technical_alias_matches_for_unmatched=len(unknown&br),
                S2A_all_assay_columns_numeric=full,S2A_detected_at_least_once_in_each_known_stratum=all_known,
                S2A_coverage_sensitivity_if_unmatched_assign_to_group=possible_reassign)


def correction_bh(r):
    ids=sorted(range(len(r)),key=lambda i:r[i]);n=len(ids);res=[None]*n;v=1.0
    for p in range(n-1,-1,-1):
        i=ids[p];v=min(v,r[i]*n/(p+1));res[i]=v
    return res


def differential(fs):
    all_tables={s:[r for r in wb(fs['mmc5.xlsx'],s)[6:] if isinstance(r[0],str) and all(usable(x) for x in r[2:])] for s in ['Table S3A','Table S3D','Table S3G','Table S3J']}
    ret={}
    for tab,lst in all_tables.items():
        def signs(ix,p,fc=.25):
            return dict(up=sum(r[ix]<p and r[4]>fc for r in lst),down=sum(r[ix]<p and r[4]<-fc for r in lst))
        q=correction_bh([r[2] for r in lst]);d=[abs(v-r[3]) for v,r in zip(q,lst)]
        ret[tab]=dict(usable_rows=len(lst),min_nominal_p=min(r[2] for r in lst),min_BH_FDR=min(r[3] for r in lst),
                      BH_recalc_max_absolute_diff=max(d),q_below_005=sum(r[3]<.05 for r in lst),q_below_0001=sum(r[3]<.001 for r in lst),
                      q_below_005_and_abs_logFC_above_025=signs(3,.05),p_below_005_and_abs_logFC_above_025=signs(2,.05))
    l=all_tables['Table S3A'];selected=sorted(-r[4] for r in l if r[3]<.05 and r[4]<0)
    keys=['CCL14','NEFL','SLC39A10']
    ret['Figure_2A']={'published_up_down':[39,285],
                      'q_only_up_down':{'up':sum(r[3]<.05 and r[4]>0 for r in l),'down':len(selected)},
                      'alternate_symmetric_effect_cutoff_interval_to_reproduce_counts':[selected[1],selected[2]],
                      'alternate_effect_cutoff_interval_boundary':'lower inclusive, upper exclusive for strict > comparison',
                      'sample_markers_named_in_original_figure':{r[1]:{'log2_iNPH_minus_control':r[4],'printed_BH_q':r[3]} for r in l if r[1] in keys},
                      'printed_x_axis_sign':'minus log2 FC (iNPH vs Control)'}
    assert ret['Table S3A']['q_below_005_and_abs_logFC_above_025']=={'up':38,'down':269}
    assert ret['Table S3G']['p_below_005_and_abs_logFC_above_025']=={'up':65,'down':123}
    assert ret['Table S3J']['p_below_005_and_abs_logFC_above_025']=={'up':15,'down':18}
    vv={}
    for tag,baseline,intersection,post in [('decrease',139,36,123),('increase',432,44,65)]:
        vv[tag]={'left_exterior_print':baseline,'intersection_print':intersection,'right_exterior_print':post,
                 'observed_circle_sets_sum':[baseline+intersection,post+intersection],
                 'published_text_intersection_fraction':intersection/post,
                 'fraction_if_read_chart_as_ordinary_venn':intersection/(post+intersection),'corrected_right_exterior_if_text_count_and_overlap_kept':post-intersection}
    ret['Figure_6C']=vv
    return ret


def han(fs):
    a=fs['Han-Data_sheet_1.csv'].read_bytes();b=fs['Han-Figshare.csv'].read_bytes();assert a==b
    with fs['Han-Data_sheet_1.csv'].open() as f:
        d=list(csv.DictReader(f));samples=[r for r in d if r['SampleType']=='SAMPLE']
    rows=wb(fs['Han-Table_2.xlsx'],'Clinical summary');h=rows[0];g=h.index('Group');k=h.index('Clinical diagnosis')
    groups=Counter(r[g] for r in rows[1:] if isinstance(r[g],str)); ctl=Counter(r[k] for r in rows[1:] if r[g]=='Healthy control')
    assert len({x['SampleID'] for x in samples})==11 and len({x['OlinkID'] for x in d if x['AssayType']=='assay'})==1034
    return dict(exact_bytes_published_supplement_vs_Figshare=True,data_rows=len(d),public_measurement_roles=dict(Counter(x['SampleType'] for x in d)),
                actual_subject_sample_labels=len({x['SampleID'] for x in samples}),target_assays=len({x['OlinkID'] for x in d if x['AssayType']=='assay'}),
                labeled_sample_groups=dict(groups),control_clinical_diagnosis_aggregate=dict(ctl),all_subject_assay_rows_QC_pass=all(x['SampleQC']=='PASS' for x in samples))



def image_identity(fs,work):
    # Compare full panels against independent high-resolution rasters embedded in the PDF.
    panel_page={"gr1.jpg":4,"gr2.jpg":6,"gr6.jpg":10}
    def xv(q):
        with Image.open(q) as im:
            return im.size,list(im.convert('L').resize((144,144),Image.Resampling.LANCZOS).getdata())
    def corr(a,b):
        av=sum(a)/len(a);bv=sum(b)/len(b)
        u=[x-av for x in a];v=[x-bv for x in b]
        return sum(x*y for x,y in zip(u,v))/math.sqrt(sum(x*x for x in u)*sum(y*y for y in v))
    out={};raws={}
    with TemporaryDirectory(dir=work) as loc:
        for fig,n in panel_page.items():
            pp=Path(loc)/('page'+str(n))
            check_output(['pdfimages','-f',str(n),'-l',str(n),'-j',str(fs['PMC12869226.pdf']),str(pp)])
            imgs=sorted(Path(loc).glob(pp.name+'-*.jpg'));assert len(imgs)==1
            rawsize,d=xv(imgs[0]); pubsize,j=xv(fs[fig]);r=corr(d,j)
            assert r>.98,(fig,r)
            raws[fig]=d
            out[fig]=dict(PDF_page=n,PDF_embedded_size=rawsize,archive_JPEG_size=pubsize,normalized_full_image_Pearson=round(r,8))
    out['wrong_panel_negative_control_Fig2_v_Fig6']=round(corr(raws['gr2.jpg'],raws['gr6.jpg']),8)
    return out


def paper_checks(fs):
    Ying=pdf_pages(fs['PMC12869226.pdf']); r0=pdf_pages(fs['PMC9863210.pdf']);review=pdf_pages(fs['PMC13363446.pdf']); Weiner=pdf_pages(fs['PMC10243080.pdf']); h=pdf_pages(fs['PMC13260795.pdf']);
    reviewxml=ET.parse(fs['PMC13363446.xml'])
    tab=reviewxml.find(".//table-wrap[@id='molecules-31-02319-t001']")
    rr={}
    for tr in tab.findall('.//tbody/tr'):
        cells=[' '.join(''.join(t.itertext()).split()) for t in tr]
        rr[cells[0]]=int(cells[1])
    assert len(rr)==14 and sum(rr.values())==1303
    px=ET.parse(fs['pxd.xml'])
    desc=next((' '.join(''.join(x.itertext()).split()) for x in px.iter() if 'a total of 73 CSF proteomic data' in ''.join(x.itertext()) and ('Description' in x.tag or 'description' in x.tag)),None)
    if desc is None:
        assert 'a total of 73 CSF proteomic data' in fs['pxd.xml'].read_text()
    return {'Ying':{'fig1_p':page(Ying,'Fig. 1. Proteomic characterization','CSF collection'),
                    'fig6_p':page(Ying,'Fig. 6. VCSF proteome alterations','co-expressed proteins'),
                    'all_samples_1684_p':page(Ying,'1684 proteins detected in all samples','2762'),
                    'fig2_p':page(Ying,'Fig. 2. LCSF','Volcano'),
                    'p_Venn_overlap_in_text':page(Ying,'123 decreased proteins, 36 (29.3','among the 65 increased proteins, 44'),
                    'figures_from_archived_publisher':{f:Image.open(fs[f]).size for f in ['gr1.jpg','gr2.jpg','gr6.jpg']},
                    'archive_PXD_materials':[37,16,20]},
            'review':{'table_1_counts':rr,'emitted_sum':sum(rr.values()),'reported_n':1171,'difference':sum(rr.values())-1171,
                      'p_printed_1171':page(review,'1171','iNPH'),
                      'p_misassigned_FABP3_ANXA4':page(review,'fatty acid binding protein 3','annexin A4','Ying'),
                      'p_Rostgaard_1251_and_1231':page(review,'1251 and 1231 unique proteins'),
                      'Rostgaard_1231_both_compartments_source_pp':page(r0,'1231 proteins','two CSF compartments'),
                      'Weiner_FABP3_ANXA4_source_pp':page(Weiner,'FABP3','ANXA4','B3GAT2'),
                      'Ying_credits_previous_work_pp':page(Ying,'68 iNPH patients','FABP3','B3GAT2')},
            'Han':{'source_p_control_and_disease_labels':page(h,'hemifacial spasm','trigeminal neuralgia'),
                   'source_p_FDR_iNPH':page(h,'no proteins','false discovery rate')}}


def main():
    args=arguments();meta=json.loads((HERE/'sources.json').read_text());fs=stage_inputs(args,meta['assets'])
    x={'Kong_MRI':md_kong(fs),'Ying_subject_and_assay_denominators':grouped_sheets(fs),'Ying_differential_expression':differential(fs),
       'Han_metadata_positive_controls':han(fs),'original_paper_anchors':paper_checks(fs),
       'Ying_pdf_versus_archive_original_figures':image_identity(fs,args.out.parent)}
    args.out.write_text(json.dumps(x,indent=2,ensure_ascii=False,sort_keys=True)+'\n',encoding='utf-8')


if __name__=='__main__':
    main()
