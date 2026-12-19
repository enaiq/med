#!/usr/bin/env python3
"""Repeat the published-source checks and emit only counts, labels, probes and aggregate risk sets."""
import argparse, collections, csv, gzip, hashlib, io, itertools, json, re, subprocess, urllib.request, zipfile
from pathlib import Path
from lxml import etree
from PIL import Image
from openpyxl import load_workbook
import xlrd

HERE=Path(__file__).resolve().parent
C=collections.Counter
norm=lambda x:' '.join(x.split())
sha=lambda x:hashlib.sha256(x).hexdigest()
def xml(b):return etree.fromstring(b,etree.XMLParser(resolve_entities=False,no_network=True))
def txt(q):return norm(''.join(q.itertext()))
def tab(q,key):
    return [[txt(c) for c in r.xpath('./td|./th')] for r in q.xpath(f'//table-wrap[@id="{key}"]//tr')]
def stable(name,b):
    if name.endswith('.xml'):
        return '\n'.join(txt(a) for a in xml(b).xpath('//abstract|//body//p|//fig//caption|//table-wrap')).encode()
    return b
def load(s,cache,offline):
    f=cache/s['file']
    if not f.exists():
        if offline:raise FileNotFoundError(f)
        r=urllib.request.Request(s['url'],headers={'User-Agent':'Mozilla/5.0 reproducibility audit'})
        with urllib.request.urlopen(r,timeout=120) as k:b=k.read()
        cache.mkdir(parents=True,exist_ok=True);f.write_bytes(b)
    b=f.read_bytes()
    if sha(b)!=s['sha256'] and (not s.get('content_sha256') or sha(stable(s['file'],b))!=s['content_sha256']):
        raise ValueError('Changed source '+s['file'])
    return b
def ssv(b):
    return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig',errors='replace')),delimiter='\t'))
def geo(b,all_rows=False):
    h={};ids=set()
    with gzip.open(io.BytesIO(b),'rt',errors='replace') as f:
        rr=csv.reader(f,delimiter='\t')
        for a in rr:
            if not a:continue
            if a[0]=='!series_matrix_table_begin':break
            if a[0].startswith('!Sample_'):h.setdefault(a[0],[]).append(a[1:])
        if all_rows:
            header=next(rr)
            assert header[1:]==h['!Sample_geo_accession'][0]
            ids={a[0] for a in rr if a and a[0]!='!series_matrix_table_end'}
    return h,ids
def ann(b,genes):
    z={g:[] for g in genes}; raw=0
    with gzip.open(io.BytesIO(b),'rt',errors='replace') as f:
        rr=csv.reader(f,delimiter='\t')
        for a in rr:
            if len(a)>3 and re.match(r'^\d',a[0]):
                raw+=1
                for g in genes:
                    if g in {k.strip() for k in a[2].split('///')} or g=='TNFSF13B' and '10673' in {k.strip() for k in a[3].split('///')}:z[g].append(a[0])
    return {g:sorted(set(v)) for g,v in z.items()},raw
def info(h):
    return h['!Sample_source_name_ch1'][0]
def counts2549(h):
    z=C('MPM_surgical_tumor' if t.startswith('MPM tumor specimen') else 'normal_pleura' if t.startswith('Normal Pleura')
       else 'normal_lung' if t.startswith('Normal Lung') else 'MPM_cell_line' if t.startswith('MPM cell line')
       else 'non_tumorigenic_transformed_cell_line' if 'non-tumorigenic mesothelial' in t else 'other' for t in info(h))
    assert z=={'MPM_surgical_tumor':40,'normal_pleura':5,'normal_lung':4,'MPM_cell_line':4,'non_tumorigenic_transformed_cell_line':1}
    return z
def pdftext(p,pg=None):
    args=[] if pg is None else ['-f',str(pg),'-l',str(pg)]
    t=subprocess.check_output(['pdftotext','-layout',*args,str(p),'-'],text=True)
    return t.replace('−','-')
def atm(raw,cache,d):
    a=xml(raw['atm.xml']); t=pdftext(cache/'atm.pdf',5); s=norm(t)
    assert len(re.findall('GSE51024',s))==4 and s.count('GSE2549')==1
    lines=[norm(x) for x in t.splitlines()]
    hi=next(l for l in lines if l.startswith('High risk 42 19'));lo=next(l for l in lines if l.startswith('Low risk 42 37'))
    convert=lambda k:[[int(i) for i in x.split()] for x in re.split(r'(?:High|Low) risk ',k) if x]
    hg=convert(hi);lg=convert(lo)
    assert [pair[0] for pair in hg]==[42,32,40,40] and [pair[0] for pair in lg]==[42,40,42,42]
    assert hg[2:]==[[40,11,1,0,0,0,0]]*2 and lg[2:]==[[42,30,15,6,4,2,1]]*2
    hI=next(x for x in lines if x=='High risk 20 8 3 2')
    lI=next(x for x in lines if x=='Low risk 19 11 7 1')
    assert 'P=4.59e-02' in s and 'P=3.866e-07' in s and 'P=1.3e-04' in s
    tt=tab(a,'t2')
    assert ['Number of patients','84','39'] in tt and ['Alive','12','8'] in tt and ['Dead','72','31'] in tt
    body=' '.join(txt(p) for p in a.xpath('//body//p'))
    for st in ('0.0889','0.0523','0.0358','0.0446','0.0222','Figure 1I','GSE2549'):
        assert st in body
    g=['BIRC5','SORT1','CAT','INHBA','TNFSF13B']
    matrices={}
    for gpl,k in [('GPL96','GSE2549'),('GPL570','GSE51024'),('GPL97',None)]:
        ar,n=ann(raw[gpl+'.annot.gz'],g)
        matrices[gpl]={'matching_official_probes':ar,
                       'matching_probes_in_GEO_matrix':None if k is None else {x:[p for p in y if p in d[k][1]] for x,y in ar.items()}}
    assert matrices['GPL96']['matching_official_probes']['TNFSF13B']==[]
    assert [len(matrices['GPL96']['matching_probes_in_GEO_matrix'][q]) for q in g]==[3,2,3,2,0]
    for k in ('GPL97','GPL570'):assert matrices[k]['matching_official_probes']['TNFSF13B']==['223501_at','223502_s_at']
    assert matrices['GPL570']['matching_probes_in_GEO_matrix']['TNFSF13B']==['223501_at','223502_s_at']
    im=Image.open(io.BytesIO(raw['atm-fig1.jpg']))
    assert im.size==(683,457)
    wb=xlrd.open_workbook(file_contents=raw['zhou-table2.xls'])
    ws=wb.sheet_by_name('geo.others.multiInput1')
    rr=[(str(x[0]),float(x[1]),int(x[2])) for x in (ws.row_values(i)[:3] for i in range(1,ws.nrows))]
    old=d['GSE2549'][0]
    assert len(rr)==39 and len(set(q[0] for q in rr))==39
    assert set(q[0] for q in rr).issubset({s for s,v in zip(old['!Sample_geo_accession'][0],info(old)) if v.startswith('MPM tumor specimen')})
    assert C(j for s,t,j in rr)=={0:8,1:31}
    cdr=[q for q in ssv(raw['pan-cdr']) if q['cancer type abbreviation']=='MESO']
    rows=list(load_workbook(io.BytesIO(raw['nci-cdr.xlsx']),read_only=True)['TCGA-CDR'].values)
    nci={q[1]:dict(zip(rows[0],q)) for q in rows[1:] if q[2]=='MESO'}
    codes=('OS','DSS','DFI','PFI')
    conv=lambda z:'' if z in (None,'#N/A','NA') else str(z)
    assert len(cdr)==len(nci)==87
    for q in cdr:
        for k in codes+tuple(k+'.time' for k in codes):
            assert conv(q[k])==conv(nci[q['_PATIENT']][k])
    cdrstats={k:dict(C(x[k] if x[k] else 'missing' for x in cdr)) for k in codes}
    assert cdrstats['DFI']=={'0':8,'1':7,'missing':72}
    return {'original_Figure1I_GEO_in_axes':'GSE2549','original_Figure1I_L_caption':'GSE51024',
            'figure1A_to_D_by_endpoint_high_risk':dict(zip(('OS','RFS','PFS','DFI'),hg)),
            'figure1A_to_D_by_endpoint_low_risk':dict(zip(('OS','RFS','PFS','DFI'),lg)),
            'figure1I_high_low_risk_at_0_1_2_3yr':[convert(hI)[0],convert(lI)[0]],
            'figure1I_p':.0459,'figure1C_PFS_p':3.866e-7,'figure1D_DFI_p':1.3e-4,
            'cohort_39_public_OS_event_counts':dict(C(i for _,_,i in rr)),
            'public_upstream_followup_risk_if_values_are_months':[sum(t>=12*a for _,t,_ in rr) for a in range(4)],
            'platform_coverage':matrices,'official_CDR_87_MESO_by_endpoint':cdrstats}
def damp(raw,cache,d):
    q=xml(raw['immune.xml']); r=xml(raw['breast.xml'])
    main=norm(pdftext(cache/'damp.pdf',3))
    assert '397 TNBCs' in main and '397 MPM patients' in main
    assert '330 TNBCs' in ' '.join(txt(z) for z in r.xpath('//fig[@id="f1"]//caption'))
    v=ssv(raw['e-meta.sdrf']);e=[r for r in v if r['Characteristics[disease]']=='malignant pleural mesothelioma']
    assert len(v)==67 and len(e)==63
    rows=tab(q,'T1')
    by={r[0]:r[1] for r in rows if len(r)>1}
    age=C('>60 years' if int(x['Characteristics[age]'])>60 else '≤60 years' for x in e)
    stage=C(x['Characteristics[tnm.stage]'] for x in e)
    asp=C(x['Characteristics[asbestos.exposure]'] for x in e)
    for k,n in age.items():assert int(by[k])==n
    for k,m in zip(('I','II','III','IV'),('1','2','3','4')):assert int(by[k])==stage[m]
    for k in ('Exposed','Not exposed','Probably exposed'):assert int(by[k])==asp[k.lower()]
    dsex=C(z['Characteristics[sex]'] for z in e)
    sexes=C(x.split(': ')[1] for rr in d['GSE163720'][0]['!Sample_characteristics_ch1'] for x in rr if x.startswith('Sex: '))
    assert (int(by['Male']),int(by['Female']))==(dsex['male']+sexes['M'],dsex['female']+sexes['F'])==(111,83)
    os=[(float(x['Characteristics[overall survival]']),x['Characteristics[event death]']) for x in e if x['Characteristics[overall survival]']!='NA']
    tt=[0,12,24,36,48,60]
    R=lambda a:[sum(t>=k for t,v in a) for k in tt]
    f=[[39,25,17,10,8,6],[20,11,2,2,1,1]] # visual transcription from frozen official Fig 2E
    assert len(os)==60 and sum(t==0 for t,v in os)==1 and R([(t,v) for t,v in os if t!=0])==list(map(sum,zip(*f)))
    img=Image.open(io.BytesIO(raw['fig-damp2.jpg'])); assert img.size==(767,802)
    actual={'GSE42977':sum(x.startswith('tissue: MPM ') for x in d['GSE42977'][0]['!Sample_characteristics_ch1'][0]),
       'GSE2549':counts2549(d['GSE2549'][0])['MPM_surgical_tumor'],
       'GSE12345':info(d['GSE12345'][0]).count('mesothelioma tissue'),
       'GSE51024':info(d['GSE51024'][0]).count('Malignant Pleural Mesothelioma'),
       'GSE163720':info(d['GSE163720'][0]).count('Pleural Mesothelioma Tumor'),
       'GSE163721':info(d['GSE163721'][0]).count('Pleural Mesothelioma Tumor'),
       'GSE29354':sum(x.startswith('Mesothelioma tumor,') for x in info(d['GSE29354'][0])),
       'E-MTAB-6877':len(e)}
    assert list(actual.values())==[39,40,9,55,131,46,53,63] and sum(actual.values())==436
    possible=[list(k) for j in range(1,9) for k in itertools.combinations(actual,j) if sum(actual[g] for g in k)==39]
    assert possible==[['GSE42977']]
    b=zipfile.ZipFile(io.BytesIO(raw['yang-table1.docx']))
    xx=xml(b.read('word/document.xml'))
    sm=[[norm(' '.join(t.itertext())) for t in p.xpath('./*[local-name()="tc"]')] for p in xx.xpath('//*[local-name()="tr"]')]
    yy={z[0]:int(z[4]) for z in sm if len(z)>4 and z[4].isdigit() and z[0]!='TCGA-MESO'}
    assert sum(yy.values())==333 and list(yy.values())==[52,40,47,131,63]
    return {'published_figure1_training_label':'397 TNBCs','published_training_methods_MP_mesothelioma_n':397,
            'earlier_TNBC_Figure1_label_in_separate_study':'330 TNBCs',
            'eight_official_MPM_tissue_column_counts':actual,'sum_before_unknown_exclusions_or_overlaps':436,
            'full_source_omission_subset_sum_of_39':possible,
            'table1_sex_reproduced_by_cohort':{'E-MTAB-6877':dict(dsex),'GSE163720':dict(sexes),'printed_male_female':[111,83]},
            'table1_age_stage_asbestos_counts_reproduced':[dict(age),dict(stage),dict(asp)],
            'E_MTAB_6877_tumors_with_OS':len(os),'E_MTAB_6877_OS_status':dict(C(w for t,w in os)),
            'E_MTAB_6877_times_gridded':tt,'E_MTAB_6877_risk_all_known':R(os),
            'E_MTAB_6877_risk_omit_time_zero':R([x for x in os if x[0]!=0]),
            'Figure2E_transcribed_group_risk_counts':f,
            'other_published_reanalysis_explicit_training_filter_by_series':yy}
def eqtl(raw,d):
    q=tab(xml(raw['eqtl.xml']),'Tab1')
    z={a[0]:a[1:] for a in q[1:]}
    assert z['GSE29370'][:3]==['GPL6790-11603','21','1']
    assert z['GSE42977'][:3]==['GPL570-55999','39','9']
    vs=C(info(d['GSE29370'][0]))
    assert vs=={'cultured normal pleura transformant':1,'cultured reactive mesothelial hyperplasia primary cells':2,'cultured malignant mesothelioma primary cells':14,'cultured malignant mesothelioma cells':5}
    dp={}
    for k in ('GSE2549','GSE42977','GSE29370','GSE51024'):
        a=d[k][0]
        c=C(a['!Sample_platform_id'][0])
        assert len(c)==1
        dp[k]=next(iter(c))
    assert dp=={'GSE2549':'GPL96','GSE42977':'GPL6790','GSE29370':'GPL570','GSE51024':'GPL570'}
    assert z['GSE2549'][1:3]==['45','9']
    return {'printed_table1_platforms_and_group_counts':z,
            'official_matrix_platforms':dp,'GSE29370_actual_material_labels':dict(vs),
            'GSE2549_actual_material_counts':dict(counts2549(d['GSE2549'][0])),
            'GSE42977_control_tissues':dict(C(w for w in d['GSE42977'][0]['!Sample_characteristics_ch1'][0] if 'Normal' in w))}
def main():
    p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=HERE/'cache');p.add_argument('--offline',action='store_true');p.add_argument('--out',type=Path)
    a=p.parse_args();spec=json.loads((HERE/'sources.json').read_text())
    raw={i['file']:load(i,a.cache,a.offline) for i in spec['inputs']}
    dd={k[:-3]:geo(v,k in ('GSE2549.gz','GSE51024.gz')) for k,v in raw.items() if k.startswith('GSE') and k.endswith('.gz')}
    r={'Zhang_ATM_Fig1_and_platform_provenance':atm(raw,a.cache,dd),
       'Liu_DAMP_training_and_followup_provenance':damp(raw,a.cache,dd),
       'Li_Respiratory_source_unit_checks':eqtl(raw,dd)}
    t=json.dumps(r,ensure_ascii=False,sort_keys=True,indent=2)+'\n'
    if a.out:a.out.write_text(t)
    else:print(t,end='')
if __name__=='__main__':main()
