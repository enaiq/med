#!/usr/bin/env python3
"""Verify DBT Fig. 1D against processed, public Affymetrix intensities.
Outputs aggregate counts, coverage and tests, not patient or array-level rows.
Python 3.11+, Pillow, PyMuPDF, numpy, scipy.
"""
import argparse, csv, gzip, hashlib, io, json, pathlib, re, urllib.request
import xml.etree.ElementTree as ET
import fitz
import numpy as np
from PIL import Image
from scipy.ndimage import maximum_filter
from scipy import stats
B='https://pmc-oa-opendata.s3.amazonaws.com/PMC10091108.1/'
G='https://ftp.ncbi.nlm.nih.gov/geo/'
urls={'PMC10091108__PMC10091108.1.pdf':B+'PMC10091108.1.pdf','PMC10091108__CAC2-43-480-g001.jpg':B+'CAC2-43-480-g001.jpg',
      'PMC10091108.xml':B+'PMC10091108.1.xml',
 'GSE6344_Dataframe.TXT':G+'series/GSE6nnn/GSE6344/suppl/GSE6344_Dataframe.TXT',
 'GSE6344_MethodsDetails.PDF':G+'series/GSE6nnn/GSE6344/suppl/GSE6344_MethodsDetails.PDF'}
for pl in (96,97):
    urls[f'GSE6344-GPL{pl}.txt.gz']=G+f'series/GSE6nnn/GSE6344/matrix/GSE6344-GPL{pl}_series_matrix.txt.gz'
    urls[f'GPL{pl}.annot.gz']=G+f'platforms/GPLnnn/GPL{pl}/annot/GPL{pl}.annot.gz'
p=argparse.ArgumentParser();p.add_argument('--cache',type=pathlib.Path,default=pathlib.Path('public-inputs'));a=p.parse_args()
a.cache.mkdir(exist_ok=True,parents=True)
def get(k,u):
    f=a.cache/k
    if not f.is_file():
        with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=35) as r:
            f.write_bytes(r.read())
    return f.read_bytes()
data={k:get(k,u) for k,u in urls.items()}; sha=lambda b:hashlib.sha256(b).hexdigest()
def decode(x):return gzip.decompress(data[x]).decode('utf-8',errors='replace').splitlines()
pdf=fitz.open(stream=data['PMC10091108__PMC10091108.1.pdf'],filetype='pdf')
assert any(e[0]==99 for e in pdf[7].get_images())
core=pdf.extract_image(99)['image']
sources={'pdf_figure_xref_99':core,'pmc_figure_jpg':data['PMC10091108__CAC2-43-480-g001.jpg']}
w,h=1898,2499
images={}
for label,b in sources.items():
    im=Image.open(io.BytesIO(b)).convert('RGB'); native=im.size
    img=np.asarray(im.resize((w,h),Image.Resampling.BICUBIC)).min(axis=2)
    # In the interior no marker, caption, plot frame, or significance bars enter the bounded vertical sweep.
    def sweep(th):
        rs=[]
        for x in range(1014,1098):
            y=np.where(img[558:826,x]<th)[0]
            runs=[v for v in np.split(y,np.flatnonzero(np.diff(y)>3)+1) if len(v)]
            rs.append((len(runs),x,[(int(min(v))+558,int(max(v))+558) for v in runs]))
        n,x,pos=max(rs,key=lambda z:(z[0],-z[1]))
        return dict(segments=n,x=x,y_spans=pos)
    axis=[]
    for y in [548,645,743,840]:
        yy=np.arange(y-5,y+6); q=np.sum(img[yy,950:958]<80,axis=1)
        axis.append(float(np.mean(yy[q==q.max()])))
    images[label]=(img,dict(source_sha256=sha(b),dimensions_native=native,dimensions_working=(w,h),tick_y_for_600_400_200_0=axis,
                           threshold_sweeps={str(th):sweep(th) for th in [70,100,135]}))
assert images['pdf_figure_xref_99'][1]['threshold_sweeps']['100']['segments']==14
assert images['pmc_figure_jpg'][1]['threshold_sweeps']['135']['segments']>=11
by_probe={}; sample_keys={}
for pl in (96,97):
    annot=decode(f'GPL{pl}.annot.gz')
    keys={l.split('\t')[0] for l in annot if len(l.split('\t'))>3 and l.split('\t')[2]=='DBT' and l.split('\t')[3]=='1629'}
    rows=decode(f'GSE6344-GPL{pl}.txt.gz')
    titles=next(csv.reader([next(k for k in rows if k.startswith('!Sample_title'))],delimiter='\t'))[1:]
    id_sets={}
    for i,txt in enumerate(titles):
        m=re.fullmatch(r'Stage\s*\d+,\s*PT#(\d+),\s*(Normal|Tumor) \([^)]*\)',txt)
        assert m,txt
        idx=int(m.group(1)); id_sets.setdefault(m.group(2),{})[idx]=i
    assert id_sets['Normal'].keys()==id_sets['Tumor'].keys()
    sample_keys[pl]=set(id_sets['Normal'])
    for row in rows:
        parts=row.strip().replace('"','').split('\t')
        if parts[0] not in keys:continue
        vals=np.asarray([float(q) for q in parts[1:]])
        pair=[sorted(id_sets[t].items()) for t in ('Normal','Tumor')]
        by_probe[parts[0]]=(pl,*[vals[[i for _,i in s]] for s in pair])
assert len(sample_keys[96])==len(sample_keys[97])==len(sample_keys[96]&sample_keys[97])==10
img=images['pdf_figure_xref_99'][0]
# Use the calibrated black axes and marker columns. A two-pixel allowance accounts for anti-aliasing.
near=maximum_filter((img<95).astype('uint8'),size=5).astype(bool)
xs=np.arange(1013,1095); proportion=(xs-1004)/(1105-1004)
def project(normal,tumor):
    return np.round(840-(291/600)*((1-proportion)*normal+proportion*tumor)).astype(int)
def cover(normal,tumor):
    y=project(normal,tumor)
    if y.min()>558 and y.max()<826:
        return float(np.mean(near[y,xs]))
    return 0.0
out={}
for key,(pl,n,t) in by_probe.items():
    matched=[cover(x,y) for x,y in zip(n,t,strict=True)]
    shift_results=[sum(cover(x,y)>=.93 for x,y in zip(n,np.roll(t,k),strict=True)) for k in range(1,10)]
    out[key]=dict(platform=pl,n_pairs=len(n),mean_normal=float(np.mean(n)),mean_tumor=float(np.mean(t)),
      raw_scale_paired_p=float(stats.ttest_rel(n,t).pvalue),log2_scale_paired_p=float(stats.ttest_rel(np.log2(n),np.log2(t)).pvalue),
      raw_scale_unpaired_equal_var_p=float(stats.ttest_ind(n,t).pvalue),lines_matching_at_93pct=sum(v>=.93 for v in matched),
      max_matches_over_9_circularly_shifted_tumor_label_controls=max(shift_results),
      count_of_nine_shift_controls_with_at_least_one_match=sum(v>0 for v in shift_results))
assert {k:v['lines_matching_at_93pct'] for k,v in out.items() if v['lines_matching_at_93pct']}=={'205369_x_at':9,'205371_s_at':7}
# Primary processed table is provided by the original GEO submitters.
frame=data['GSE6344_Dataframe.TXT'].decode('utf-8',errors='replace').splitlines()
start=next(i for i,l in enumerate(frame) if l.startswith('Probe_set'))
columns=frame[start].split('\t')[1:]
normal_ix=[i for i,o in enumerate(columns) if '-N-' in o]
tumor_ix=[columns.index(columns[i].replace('-N-','-C-')) for i in normal_ix]
assert len(normal_ix)==len(tumor_ix)==10
known=['205369_x_at','205371_s_at']
mat={}
for l in frame[start+1:]:
    v=l.split('\t')
    if v[0] in known:
        x=np.array([float(y) for y in v[1:]])
        mat[v[0]]=np.column_stack((x[normal_ix],x[tumor_ix]))
assert set(mat)==set(known)
corrected=(xs-1004.5)/(1105-1004.5)
def processed_cover(n,t,img):
    y=np.round(840-(291.5/600)*((1-corrected)*n+corrected*t)).astype(int)
    m=maximum_filter((img<100).astype('uint8'),size=5)>0
    return float(np.mean(m[y,xs]))
def pred_loc(n,t):
    return [int(round(840-(291.5/600)*v)) for v in [n,t]]
mem={}
for k in known:
    v=mat[k]
    cov=[processed_cover(n,t,images['pdf_figure_xref_99'][0]) for n,t in v]
    slope_control=[]
    for shifts in range(1,10):
        pairs=list(zip(v[:,0],np.roll(v[:,1],shifts),strict=True))
        slope_control.append(sum(processed_cover(n,t,images['pdf_figure_xref_99'][0])>=.93 for n,t in pairs))
    mem[k]={'at_least_93pct_covered':sum(c>=.93 for c in cov),'100pct_covered':sum(c==1 for c in cov),
            'n_decrease':int(np.sum(v[:,0]>v[:,1])),'min_coverage_among_decreasing_pairs':round(min(c for c,(n,t) in zip(cov,v,strict=True) if n>t),6),
            'best_circular_wrong_pair_count_at_93pct':max(slope_control),
            'processed_raw_paired_p':float(stats.ttest_rel(*v.T).pvalue)}
    for (n,t),c in zip(v,cov,strict=True):
        if n<t:
            left,right=pred_loc(n,t)
            lcounts={tag:int(np.sum(im[left-4:left+5,1000:1004]<125)) for tag,(im,_) in images.items()}
            mem[k]['rising_pair_observation']={'public_intensities':[n,t],'normal_marker_expected_y':left,'tumor_marker_expected_y':right,
                'black_pixels_in_small_normal_marker_region':lcounts,'projected_line_coverage':round(c,6),
                'normal_x_slice_half_open':[1000,1004],'normal_y_center_plus_minus_pixels':4}
assert mem['205369_x_at']['100pct_covered']==10 and mem['205371_s_at']['100pct_covered']==8
assert all(v==0 for v in mem['205371_s_at']['rising_pair_observation']['black_pixels_in_small_normal_marker_region'].values())
processed=np.vstack([mat[k] for k in known]); decreasing=processed[processed[:,0]>processed[:,1]]
stat_descriptive={'paired_raw_records_all_20':float(stats.ttest_rel(*processed.T).pvalue),
 'paired_raw_records_19_decreasing_only':float(stats.ttest_rel(*decreasing.T).pvalue),
 'one_average_log_ratio_per_patient_n10':float(stats.ttest_1samp(np.vstack([np.log2(mat[k][:,1]/mat[k][:,0]) for k in known]).mean(axis=0),0).pvalue)}
a1,a2=[by_probe[k] for k in ('205369_x_at','205371_s_at')]
combined=[np.concatenate([a1[i],a2[i]]) for i in (1,2)]
pooled=float(stats.ttest_rel(*combined).pvalue)
subject_delta=np.vstack([np.log2(t/n) for _,n,t in [a1,a2]]).mean(axis=0)
root=ET.fromstring(data['PMC10091108.xml'])
text=' '.join(' '.join(root.itertext()).split())
assert re.search('DBT was downregulated in ccRCC based on RNA.seq data from GEO',text)
assert 'GSE6344' in text
results=dict(sources={k:dict(url=u,sha256=sha(data[k]),bytes=len(data[k])) for k,u in urls.items()},
   subjects={'GPL96':len(sample_keys[96]),'GPL97':len(sample_keys[97]),'matched_patient_labels_across_platforms':len(sample_keys[96]&sample_keys[97])},
   figure={k:q[1] for k,q in images.items()},probe_overlay_series_matrix=out,processed_gse6344_dataframe_probes=mem,processed_gse6344_dataframe_illustrative_tests=stat_descriptive,
   illustrative_tests={'treat_raw_probe_pair_rows_as_separate_n20':pooled,
                       'one_average_log_ratio_per_patient_n10':float(stats.ttest_1samp(subject_delta,0).pvalue)})
print(json.dumps(results,indent=2,sort_keys=True))
