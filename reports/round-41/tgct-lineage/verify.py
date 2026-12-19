#!/usr/bin/env python3
"""TGCT audit: source units, anonymous group totals, and original figure/text labels."""
import argparse, collections, csv, gzip, hashlib, io, json, re, subprocess, tempfile, urllib.request, zipfile
from pathlib import Path
import numpy as np
from lxml import etree, html
from PIL import Image
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parent
C = collections.Counter
sha = lambda b: hashlib.sha256(b).hexdigest()
norm = lambda s: ' '.join(s.split())
def xml(b):
    return etree.fromstring(b, etree.XMLParser(resolve_entities=False,no_network=True))
def node_str(t):
    return norm(''.join(t.itertext()))
def stage_rows(b):
    root = html.fromstring(b)
    return [[norm(c.text_content()) for c in r.xpath('./th|./td')] for r in root.xpath('//table//tr')]
def zip_content(b):
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        return z.read('PSI_download_TGCT.txt')
def stable(name,b):
    if name == 'psi75-avg1.zip':
        return zip_content(b)
    if name == 'stage7-html':
        return json.dumps(stage_rows(b),ensure_ascii=False,separators=(',',':')).encode()
    if name in ('aja-xml','a5-xml','m6a-xml'):
        return '\n'.join(node_str(p) for p in xml(b).xpath('//abstract|//body//p|//table-wrap')).encode()
    return b
def load(spec, cache, offline=False):
    dest=cache/spec['file']
    if not dest.exists():
        if offline:
            raise FileNotFoundError(dest)
        cache.mkdir(parents=True,exist_ok=True)
        hdr={'User-Agent':'Mozilla/5.0 public source reproducibility audit'}
        h=spec.get('POST_form')
        if h is not None:
            hdr['Content-Type']='application/x-www-form-urlencoded'
        req=urllib.request.Request(spec['url'],data=h.encode() if h is not None else None,headers=hdr)
        with urllib.request.urlopen(req,timeout=160) as response:
            dest.write_bytes(response.read())
    b=dest.read_bytes()
    if sha(b)!=spec['sha256'] and (not spec.get('content_sha256') or sha(stable(spec['file'],b))!=spec['content_sha256']):
        raise ValueError('Source digest changed: '+spec['file'])
    return b
def tsv(b):
    return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig')),delimiter='\t'))
def tables(b):
    return {t.get('id'):[[node_str(e) for e in row.xpath('./td|./th')] for row in t.xpath('.//tr')]
            for t in xml(b).xpath('//table-wrap')}
def pairnum(obj, field, scan_rows, prefix):
    pairs=[]
    for title,d in zip(obj['!Sample_title'],obj[field]):
        m=scan_rows.search(d)
        if m:
            here=prefix(title)
            there=m[1]
            pairs.append((here,there))
    links=set(tuple(sorted(x)) for x in pairs)
    return {'records_with_cross_reference':len(pairs),'cross_reference_pairs':len(links),
            'mutual_cross_reference_pairs':sum(a!=b and (b,a) in pairs for a,b in pairs)//2}
def matrix(b):
    head={}
    with gzip.open(io.BytesIO(b),'rt') as k:
        rr=csv.reader(k,delimiter='\t')
        for row in rr:
            if not row: continue
            if row[0]=='!series_matrix_table_begin': break
            if row[0].startswith('!Sample_'):
                head.setdefault(row[0],[]).append(row[1:])
        labels=next(rr)[1:]
        assert labels==head['!Sample_geo_accession'][0]
        uu=[]; m=[]
        for row in rr:
            if row[0]=='!series_matrix_table_end':break
            uu.append(row[0]);m.append(row[1:])
    a=np.array(m,dtype='<f8')
    assert np.isfinite(a).all()
    return {k:v[0] for k,v in head.items()},uu,[sha(np.ascontiguousarray(i).tobytes()) for i in a.T]
def main_geo(raw):
    ss={}
    named={}
    pat=re.compile(r'(?:same patient as) ([0-9]+[A-Z])',re.I)
    train=lambda t: t.split()[-2]
    test=lambda t: t.split('_')[1]
    for g in ('GPL96','GPL97'):
        a,p,q=matrix(raw['GSE3218-'+g+'.gz'])
        b,r,s=matrix(raw['GSE10783-'+g+'.gz'])
        assert p==r
        a0=list(map(train,a['!Sample_title']))
        b0=list(map(test,b['!Sample_title']))
        assert set(a0).isdisjoint(b0)
        tags=a['!Sample_description'][:len(b0)]
        assert tags==b['!Sample_description'] and len(set(tags))==9
        hits=[i+1 for i,d in enumerate(tags) if pat.search(d)]
        assert hits==[2,3,8,9,17,18,27,28]
        assert pairnum({k:v[:34] for k,v in a.items()},'!Sample_description',pat,train)['mutual_cross_reference_pairs']==4
        assert pairnum(b,'!Sample_description',pat,test)['mutual_cross_reference_pairs']==0
        assert all(pat.search(tags[i-1])[1] in a0 and pat.search(tags[i-1])[1] not in b0 for i in hits)
        assert len(set(q)&set(s))==0
        ss[g]={'old_array_n':len(a0),'new_array_n':len(b0),'shared_probe_rows':len(p),
               'old_source_groups':dict(C(a['!Sample_source_name_ch1'])),
               'identical_description_prefix_n':len(tags),'specialized_description_ordinals':hits,
               'matched_ordinal_histology_n':sum(x==y for x,y in zip(a['!Sample_characteristics_ch1'],b['!Sample_characteristics_ch1'])),
               'same_tissue_identifier_intersection_n':len(set(a0)&set(b0)),
               'overlap_geo_ids_n':len(set(a['!Sample_geo_accession'])&set(b['!Sample_geo_accession'])),
               'complete_numeric_columns_exactly_equal_across_cohorts_n':0,
               'new_description_targets_seen_only_in_old_source_n':len(hits),
               'old_prefix_reciprocal_tissue_reference_pairs_n':4,
               'new_prefix_reciprocal_tissue_reference_pairs_n':0}
        named[g]=[a0,b0,a['!Sample_characteristics_ch1'],b['!Sample_characteristics_ch1']]
    assert named['GPL96']==named['GPL97']
    return {'technical_platform_pairs_confirmed_n_by_dataset':[len(x) for x in named['GPL96'][:2]],'platform_results':ss}
def main_stage(raw):
    clin={r['sampleID']:r for r in tsv(raw['fr-clin'])}
    allss=[r for r in tsv(raw['fr-score']) if r['cancer type abbreviation']=='TGCT']
    assert all(r['sample'] in clin for r in allss)
    rows=[(r,clin[r['sample']]) for r in allss if clin[r['sample']]['sample_type_id']=='01']
    src=list(load_workbook(io.BytesIO(raw['nci-cdr.xlsx']),read_only=True)['TCGA-CDR'].values)
    original={r[1]:dict(zip(src[0],r)) for r in src[1:] if r[2]=='TGCT'}
    keys=('OS','OS.time','DSS','DSS.time','DFI','DFI.time','PFI','PFI.time')
    check=lambda x: '' if x in (None,'#N/A','NA') else str(x)
    match={k:sum(check(r[k])==check(original[r['_PATIENT']][k]) for r,_ in rows) for k in keys}
    assert len(allss)==139 and len(rows)==len(original)==134 and set(match.values())=={134}
    vals=lambda k:[z[k] for r,z in rows]
    stage=lambda s:re.sub(r'[ABC]$','',s) if s.startswith('Stage') else ('Unknown' if s in ('','[Discrepancy]') else s)
    age=lambda a:'<20' if int(a)<20 else ('>40' if int(a)>40 else '20–40')
    t=lambda k:norm(k).upper()
    data={
      'patient_age':dict(C(age(r['age_at_initial_pathologic_diagnosis']) for r,z in rows)),
      'pathologic_stage':dict(C(map(stage,vals('pathologic_stage')))),
      'pathologic_T':dict(C(k if k!='TX' else 'Unknown' for k in vals('pathologic_T'))),
      'pathologic_N':dict(C(k if k not in ('','NX') else 'Unknown' for k in vals('pathologic_N'))),
      'pathologic_M':dict(C('M1' if k.startswith('M1') else (k or 'Unknown') for k in vals('pathologic_M'))),
      'OS':dict(C('Dead' if r['OS']=='1' else 'Alive' for r,z in rows)),
      'PFI':dict(C('Occurred' if r['PFI']=='1' else 'Free' for r,z in rows))}
    ss=tables(raw['aja-xml'])['T1'][1:]
    print_order=['patient_age','pathologic_stage','pathologic_T','pathologic_N','pathologic_M','OS','PFI']
    i=-1
    for a,k,v in ss:
        if a:i+=1
        v=int(v.split()[0])
        if k=='In situ':k='IS'
        assert data[print_order[i]][k]==v
    assert len(ss)==23
    stage_T=dict(C(z['pathologic_T'] for r,z in rows if z['pathologic_stage']=='IS'))
    assert stage_T=={'T1':26,'T2':19,'T3':1}
    rr=stage_rows(raw['stage7-html'])
    assert any(r[:6]==['1S','IS','T0-4,X','N0','M0','S1-S3'] for r in rr)
    assert any(r[:3]==['0','0','Tis'] for r in rr)
    times=np.array([float(r['PFI.time']) for r,z in rows])/365
    return {'Xena_clinical_sample_type_counts':dict(C(z['sample_type'] for z in clin.values())),
            'Xena_CDR_joined_total_biosamples':len(allss),'CDR_01_primary_donor_n':len(rows),
            'official_CDR_Xena_matching_endpoint_cells_n_by_field':match,
            'original_134_aggregate_counts_reproduced':data,'matched_aggregate_count_cells':len(ss),
            'pathologic_T_among_46_pathologic_IS':stage_T,
            'PFI_followup_using_365_days_mean_and_population_sd_years':[round(float(times.mean()),7),round(float(times.std(ddof=0)),7)],
            'excluded_05_secondary_rows_n':len(allss)-len(rows)}
def pdftext(path,p=None):
    args=['pdftotext','-layout']
    if p is not None:args+=['-f',str(p),'-l',str(p)]
    return subprocess.check_output([*args,str(path),'-'],text=True)
def main_aja(raw,cache):
    tb=tables(raw['aja-xml'])
    txt=norm(pdftext(cache/'aja.pdf')).replace('‑','-')
    print_rows=[('ES',15879),('AT',8721),('AP',8431),('AA',3441),('AD',2992),('RI',2790),('ME',179)]
    body=' '.join(node_str(x) for x in xml(raw['aja-xml']).xpath('//body//p'))
    assert '422 415 splicing events' in txt and '422 415 splicing events' in body and '149 TGCT' in txt
    pat=re.compile(r'(ES|AT|AP|AA|AD|RI|ME)\s*\(([\d ]+) events')
    assert [(a,int(b.replace(' ',''))) for a,b in pat.findall(body)]==print_rows
    assert '2.78E-18' in txt and '2.78E18' in ' '.join(tb['T4'][1]) and '229 AS events' in txt
    pos_neg=C(); groups=collections.defaultdict(set);category=C()
    for a,z,hr,l,h,p in tb['T4'][1:]:
        gene,_,k=a.split('|')
        v=float(z.replace('−','-')); pos_neg['HR_gt_1_via_Z' if v>0 else 'HR_lt_1_via_Z']+=1
        groups[gene].add(k);category[k]+=1
    assert pos_neg=={'HR_gt_1_via_Z':72,'HR_lt_1_via_Z':228}
    inter=C(':'.join(sorted(v)) for v in groups.values())
    assert len(groups)==268 and sorted(inter.values(),reverse=True)==[130,35,26,25,24,22,3,1,1,1]
    im=np.asarray(Image.open(io.BytesIO(raw['aja-fig2.jpg'])).convert('RGB'),dtype=np.int16)
    assert im.shape==(1411,743,3)
    r,g,b=im.transpose(2,0,1)
    m=(r-g>80)&(r-b>60)&(r>130)
    xy=(699,338,353,368,383,398,413,428)
    cells=[int(m[y-2:y+3,xy[0]-3:xy[0]+5].sum()) for y in xy[1:]]
    wings=[int(m[810:821,a:b].sum()) for a,b in ((330,354),(478,506))]
    assert all(i>15 for i in cells) and min(wings)>=15
    pr=[10**(-(884-y)*8/(884-529)) for y in (810,820)]
    rr=csv.reader(io.StringIO(zip_content(raw['psi75-avg1.zip']).decode('utf-8-sig')),delimiter='\t')
    header=next(rr);genes=set();cc=C();ex={}
    targets={'80440','18638','7618'}
    for a in rr:
        if not a:continue
        genes.add(a[0]);cc[a[2]]+=1
        if a[1] in targets:ex[a[1]]=a[3]
    assert ex=={'80440':'3:4:5','18638':'5:6','7618':'6:7'}
    serial={}
    for a,n,k,p,*_ in tb['T3'][1:]:
        if n not in targets:continue
        seconds=round(float(p)*86400)
        time=f'{seconds//3600:02d}:{seconds%3600//60:02d}:{seconds%60:02d}'
        serial[a]={'event_id':n,'published_Exons':p,'official_SpliceSeq_Exons':ex[n],'decimal_day_seconds':seconds,'decode_clock_display':time}
    return {'printed_figure1_total':422415,'printed_subtype_counts':dict(print_rows),'printed_subtype_sum':sum(x[1] for x in print_rows),
            'official_SpliceSeq_current_parameters_event_counts':dict(cc),'official_SpliceSeq_current_event_n':sum(cc.values()),
            'official_SpliceSeq_current_gene_n':len(genes),'official_SpliceSeq_current_case_headers_n':sum(x.startswith('TCGA_') for x in header),
            'supplement_table_3_exon_label_version_pairs':serial,
            'supplement_table_4_Z_signs':dict(pos_neg),'supplement_table_4_event_types':dict(category),
            'supplement_table_4_unique_genes':len(groups),'supplement_table_4_gene_intersections':dict(inter),
            'figure2a_rightmost_red_sampling_xy':list(xy),'figure2a_red_pixels_by_SEVEN_event_rows':cells,
            'figure2b_red_pixels_left_right_band':[wings[0],wings[1]],'figure2b_y_ticks_RAW':[884,529],
            'figure2b_approximate_p_bounds_for_red_pixel_band':[round(i,5) for i in pr],
            'PDF_vs_NCBI_EFetch_sample_PEX1_HR':['2.78E-18','2.78E18']}
def main_tau(raw,cache):
    ax=xml(raw['a5-xml']); mx=xml(raw['m6a-xml'])
    pp=[node_str(x) for x in ax.xpath('//body//p')]
    fig=[node_str(x) for x in ax.xpath('//fig[@id="f6"]//caption')]
    tt=norm(pdftext(cache/'a5-pdf',8))
    figpage=norm(pdftext(cache/'a5-pdf',10))
    assert 'poorer OS' in tt and all(x in tt for x in ('1-year DFS','=0.622','=0.682','=0.726','=0.707','1.794e-07'))
    assert 'relapse status in the GEO dataset' in figpage
    assert all(x in figpage for x in ('P=0.054','P=0.13','P=0.056','P=0.0021','P=1e-04'))
    assert any('all statistically significant' in a and 'LPCAT1' in a and 'PSMB5' in a for a in pp)
    assert any('1.794' in a and 'poorer OS' in a for a in pp)
    assert any('108 samples' in node_str(x) for x in mx.xpath('//body//p'))
    assert any('OS outcomes' in node_str(x) for x in mx.xpath('//fig[@id="f11"]//caption'))
    return {'Zeng_PDF_page_8_printed_KM_endpoint':'OS', 'Zeng_PDF_page_10_fig6C_status_label':'Relapse/Relapse-free',
            'Zeng_PDF_page_10_fig6D_initial_risk_manually_transcribed_high_low':[12,96],
            'Zeng_PDF_page_8_figure6E_H_printed_ROC_endpoint':'DFS',
            'Zeng_PDF_printed_ROC_AUC_1_2_3_5_year':[.622,.682,.726,.707],
            'Zeng_external_figure6D_p':1.794e-7,
            'Zeng_PDF_fig6I_to_M_p':{'CHGA':.054,'LPCAT1':.13,'PPP1CA':.056,'PSMB5':.0021,'UBR2':.0001},
            'Cong_Figure11_control_endpoint':'OS'}
def main():
    pa=argparse.ArgumentParser();pa.add_argument('--cache',type=Path,default=ROOT/'cache');pa.add_argument('--out',type=Path)
    pa.add_argument('--offline',action='store_true');a=pa.parse_args()
    manifest=json.loads((ROOT/'sources.json').read_text())
    raw={s['file']:load(s,a.cache,a.offline) for s in manifest['inputs']}
    result={'AJA_original_subtype_and_plot_checks':main_aja(raw,a.cache),
            'TCGA_AJA_stage_reconstruction':main_stage(raw),'GEO_metadata_comparison':main_geo(raw),
            'TAU_same_cohort_endpoint_crosscheck':main_tau(raw,a.cache)}
    out=json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2)+'\n'
    if a.out:a.out.write_text(out)
    else:print(out,end='')
if __name__=='__main__':main()
