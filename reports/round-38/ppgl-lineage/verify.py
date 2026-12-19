#!/usr/bin/env python3
"""Independent public-source PPGL aggregate checks; no patient rows or identifiers are emitted."""
import argparse,csv,gzip,hashlib,io,json,re,urllib.request,zipfile
from collections import Counter
from pathlib import Path
import fitz,numpy as np,openpyxl
from lxml import etree,html
from PIL import Image
from scipy.stats import chi2_contingency,fisher_exact

ROOT=Path(__file__).resolve().parent
def norm(s): return ' '.join(s.replace(chr(173),'').split())
def cma_xml(b):
    d=html.fromstring(b,parser=html.HTMLParser(encoding='utf-8'))
    s=''.join(d.xpath('//script[contains(text(),"xmlData:")]/text()'))
    m=re.search(r'xmlData:("(?:\\.|[^"\\])*")',s)
    return etree.fromstring(json.loads(m[1]).encode(),parser=etree.XMLParser(resolve_entities=False,load_dtd=False,no_network=True))
def cma_component(b):
    d=cma_xml(b)
    return '\n'.join(norm(''.join(n.itertext())) for n in d.xpath('//body')).encode()
def get(cache,s,offline):
    p=cache/s['file']
    if not p.exists():
        if offline: raise FileNotFoundError(p)
        rq=urllib.request.Request(s['url'],headers={'User-Agent':'Mozilla/5.0 PPGL public-source reproducibility audit'})
        with urllib.request.urlopen(rq,timeout=65) as h: b=h.read()
        cache.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
    b=p.read_bytes()
    if hashlib.sha256(b).hexdigest()!=s['sha256']:
        if s.get('normalized_body_sha256') and hashlib.sha256(cma_component(b)).hexdigest()==s['normalized_body_sha256']:return b
        raise ValueError(f'Source digest changed: {s["file"]}')
    return b

def matrix(b):
    meta={};rows=[]
    with gzip.open(io.BytesIO(b),'rt',encoding='utf-8-sig') as f:
        rr=csv.reader(f,delimiter='\t')
        for row in rr:
            if not row: continue
            if row[0]=='!series_matrix_table_begin':break
            if row[0].startswith('!Sample_'):meta.setdefault(row[0],[]).append(row[1:])
        ids=next(rr)[1:]
        assert ids==meta['!Sample_geo_accession'][0]
        for row in rr:
            if not row: continue
            if row[0]=='!series_matrix_table_end':break
            if len(row)==len(ids)+1:
                rows.append([float(v) if v not in ('','null','NA','NaN','nan') else np.nan for v in row[1:]])
    assert rows
    a=np.array(rows); med=np.nanmedian(a,axis=0)
    outs={'platform':dict(Counter(meta['!Sample_platform_id'][0])),
          'columns':len(ids),'matrix_rows':len(rows),
          'sources_channel_1':dict(Counter(meta['!Sample_source_name_ch1'][0])),
          'matrix_column_median_range':[round(float(np.min(med)),7),round(float(np.max(med)),7)]}
    return meta,outs

def accession(b):
    s=b.decode('utf-8','replace')
    return {'records':len(re.findall(r'^!Series_sample_id\s*=',s,re.M)),
            'platform':re.findall(r'^!Series_platform_id\s*=\s*(\S+)',s,re.M),
            'children':re.findall(r'^!Series_relation = SuperSeries of:\s*(GSE\d+)',s,re.M)}

def publication(b):
    d=fitz.open(stream=b,filetype='pdf')
    return d,[norm(p.get_text()) for p in d]
def smooth(d): return norm(''.join(d.itertext()))
def ci(binary):
    x=chi2_contingency(binary)
    return {'yates_chi2':round(float(x.statistic),9),'yates_p':round(float(x.pvalue),9),
            'pearson_p':round(float(chi2_contingency(binary,correction=False).pvalue),9),
            'fisher_two_sided_p':round(float(fisher_exact(binary).pvalue),9)}
def intervals(m,x1,x2,y1,y2):
    on=m[y1:y2,x1:x2].any(axis=0)
    inds=np.where(np.r_[False,on,False][1:]!=np.r_[False,on,False][:-1])[0]
    return [[int(a+x1),int(b+x1-1)] for a,b in zip(inds[::2],inds[1::2])]
def main(raw):
    meta={};g={}
    for name in ['GSE19422','GSE60457','GSE60458']:
        meta[name],g[name]=matrix(raw[name+'-matrix.txt.gz'])
    g['GSE60459']=accession(raw['GSE60459.soft'])
    assert g['GSE60459']['children']==['GSE60457','GSE60458']
    C,E=meta['GSE60457'],meta['GSE60458']
    cl=lambda s:re.sub(r'\s*\[aCGH\]\s*$','',s).strip()
    keys=lambda m:{cl(t):list(x) for t,*x in zip(m['!Sample_title'][0],*m['!Sample_characteristics_ch1'])}
    c,e=keys(C),keys(E);z=c.keys()&e.keys()
    assert len(c)==12 and len(e)==15 and len(z)==12 and all(c[k]==e[k] for k in z)
    g['aCGH_to_expression_pairing']={'matching_material_labels':len(z),'all_six_public_characteristics_fields_agree':sum(c[k]==e[k] for k in z),'aCGH_and_expression_GSM_ID_intersection':len(set(C['!Sample_geo_accession'][0])&set(E['!Sample_geo_accession'][0]))}
    joint_sources=Counter(meta['GSE19422']['!Sample_characteristics_ch1'][0])
    g['GSE19422']['source_tissue_classification']=dict(joint_sources)
    g['GSE60458']['source_diagnosis_classification']=dict(Counter(E['!Sample_characteristics_ch1'][2]))
    disc,dt=publication(raw['disc.pdf'])
    ggs,gt=publication(raw['ggs.pdf'])
    assert any('108 PPGLs and 9 control samples' in t and '24 PPGL samples and 3 control samples' in t for t in dt)
    assert any('three PCPG tumor samples and three normal adrenal tissue samples' in t for t in gt)
    assert any('GPL13607' in t for t in gt)
    sr=html.fromstring(raw['disc-t1.html'])
    disc_tab=[[' '.join(c.text_content().split()) for c in r] for r in sr.xpath('//table//tr')]
    assert ['Samples in PPGL group','84','24'] in disc_tab
    assert ['Platform','GPL6480','GPL1015 and GPL13607'] in disc_tab
    with zipfile.ZipFile(io.BytesIO(raw['disc-s1.docx'])) as f:
        b=f.read('word/media/image1.tiff')
    px=np.array(Image.open(io.BytesIO(b)).convert('RGB'),dtype=np.int16)
    um=(px[:,:,0]>120)&(px[:,:,2]>120)&(px[:,:,0]-px[:,:,1]>22)&(px[:,:,2]-px[:,:,1]>22)
    region={'A_low':[65,123,344,358],'A_high':[123,194,220,240],'B_normalized':[713,840,288,310]}
    ps={k:intervals(um,*v) for k,v in region.items()}
    assert [len(x) for x in ps.values()]==[12,15,27]
    pfig={'input_zip_member':'word/media/image1.tiff','dimensions_px':list(px.shape[:2][::-1]),
        'tiff_sha256':hashlib.sha256(b).hexdigest(),'readout_windows_xy':[list(v) for v in region.values()],
        'purple_box_counts':{k:len(v) for k,v in ps.items()},'inclusive_x_runs':ps}
    d=cma_xml(raw['pumc-rs.html'])
    tabs={t.get('id'):[[smooth(c) for c in row] for row in t.xpath('.//*[local-name()="tr"]')] for t in d.xpath('//table-wrap')}
    pick=lambda tb,start:next(row for row in tabs[tb] if row[0].startswith(start))
    mn=pick('T2','血浆MN升高');assert mn[2:]==['62/135（45.9）','25/83（30.1）','4.7','0.030']
    high=next(smooth(x) for x in d.xpath('//body//p') if 'Ki-67≥3%组患者血浆MN升高比例' in smooth(x))
    assert '24 h尿DA与参考范围高限的比值' in high and '更高。' in high
    pp=pick('T1','肾上腺PHEO');hn=pick('T1','头颈PGLs');mi=pick('T1','131I-MIBG显像阳性')
    assert pp[2:4]==['106/194（54.6）','54/108（50.0）'] and hn[2:4]==['12/194（6.2）','19/108（17.6）']
    assert mi[2:]==['115/127（90.6）','51/63（81.0）','2.7','0.100']
    assertd=ci([[62,73],[25,58]])
    cma={'MN_high_table2_original_fields_total_low_high_test_p':mn[1:],
         'MN_above_threshold_low_percent':round(100*62/135,6),'MN_above_threshold_high_percent':round(100*25/83,6),
         'MN_high_minus_low_percentage_points':round(100*(25/83-62/135),6),
         'MN_2x2':assertd,'MIBG_2x2_positive_control':ci([[115,12],[51,12]]),
         'head_neck_positive_control_high_total':[19,31],'adrenal_positive_control_high_total':[54,160],
         'head_neck_vs_adrenal_2x2':ci([[19,12],[54,106]])}
    bio=json.loads(raw['jl-image-archive.json'])
    fl=json.loads(raw['jl-list-1'])['items']
    adef=lambda section,key:next(a['value'] for a in section['attributes'] if a['name']==key)
    sec={q['type']:q for q in bio['section']['subsections'] if isinstance(q,dict)}
    species=adef(sec['Biosample'],'Organism');assert species=='Mus musculus (mouse)'
    sort_files=Counter(re.search(r' (CD56|CD8|KI67)_',o['Name'],re.I)[1].upper() for o in fl)
    assert sort_files=={'CD8':2,'CD56':2,'KI67':5}
    sd=list(csv.DictReader(io.StringIO(raw['jl-array-sdrf.tsv'].decode('utf-8-sig')),delimiter='\t'))
    w=openpyxl.load_workbook(io.BytesIO(raw['jl-data1.xlsx']),read_only=True,data_only=True).active
    sl=[r for r in list(w.values)[1:] if r[3] in ('C1','C2','C3')]
    d3,j3=publication(raw['jl-v3.pdf'])
    assert 'Representative immunohistochemistry images' in j3[6]
    assert 'Immunohistochemistry images showing the protein expression of ANGPT2, PCSK1N, and GPX3' in j3[10]
    assert any('S-BIAD2381' in t for t in j3[17:19])
    jl={'Archive_organism':species,'Archive_study_component':adef(sec['Study Component'],'Name'),'Archive_file_stain_token_counts':dict(sort_files),'Bulk_87_RNA_seq_libraries':len({r['Assay Name'] for r in sd}),'Bulk_87_individual_codes':len({r['Characteristics[individual]'] for r in sd}),'Bulk_fastq_metadata_rows':len(sd),'Figure_1_source_table_subtype_counts':dict(Counter(r[3] for r in sl))}
    return {'source_GEO':g,'Chen_expression_stated_GEO':{'tumors':108,'controls':9,'published_table':disc_tab,'main_pdf_pages_methods':[i+1 for i,t in enumerate(dt) if '108 PPGLs and 9 control samples' in t]},'Chen_GEO_expression_only_source_counts':{'tumors':96,'controls':9},'Chen_fig_S1_original_pixels':pfig,'Shi_2021_design_control':{'GSE19422_expression_tumor_normal':[84,5],'GSE60459_GPL13607_subset_tumor_normal':[3,3]},'CMA_Zhou':cma,'Jilin_BioImage':jl}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=ROOT/'cache');p.add_argument('--offline',action='store_true');p.add_argument('--out',type=Path)
    a=p.parse_args(); specs=json.loads((ROOT/'sources.json').read_text())['inputs']
    raw={s['file']:get(a.cache,s,a.offline) for s in specs}
    out=json.dumps(main(raw),ensure_ascii=False,sort_keys=True,indent=2)+'\n'
    if a.out:a.out.write_text(out)
    else:print(out,end='')
