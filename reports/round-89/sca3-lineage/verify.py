#!/usr/bin/env python3
"""Reproduce aggregate-only checks from the publishers' frozen public sources."""
import argparse, hashlib, itertools, json, math, re, struct, subprocess, unicodedata
from pathlib import Path
import fitz
import numpy as np
from lxml import etree, html
from scipy.stats import chi2_contingency, t

HERE=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--cache',type=Path,required=True)
p.add_argument('--output',type=Path)
p.add_argument('--download',action='store_true')
args=p.parse_args()

def extract(name,num):
    return subprocess.check_output(['pdftotext','-layout','-f',str(num),'-l',str(num),str(args.cache/name),'-'],stderr=subprocess.DEVNULL,text=True)

def strip(s):
    return re.sub(r'\s+','',unicodedata.normalize('NFKC',s)).replace('−','-').replace('–','-')

def expect(s,*bits):
    for b in bits: assert strip(b) in strip(s), (b,s[:130])

def rows(e,path):
    return [[' '.join(''.join(c.itertext()).split()) for c in r] for r in e.xpath(path)]

def tau(n1,m1,s1,n2,m2,s2,pooled):
    a,b=s1*s1/n1,s2*s2/n2
    df=n1+n2-2 if pooled else (a+b)**2/(a*a/(n1-1)+b*b/(n2-1))
    se=math.sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2)/df*(1/n1+1/n2)) if pooled else math.sqrt(a+b)
    v=(m1-m2)/se
    return {'t':v,'df':df,'two_sided_p':2*t.sf(abs(v),df),'printed_t_two_sided_p':2*t.sf(5.430,df)}

def geti(s):
    return int(re.search(r'^\s*(\d+)',s).group(1))

def zeng():
    name='guang23.pdf'
    x,y,z=[extract(name,i) for i in (1,4,8)]
    expect(x,'85.7%，95.5% 和 10.15 mm','100% 和 98.3%','sym-SCA3）：59','pre-SCA3）：22')
    expect(y,'sym-SCA3（n=59）','pre-SCA3（n=22）','HCs（n=35）','39.9±10.8','29.0±8.2','38.6±12.1','年龄（t=5.430， P=0.449）','13/22')
    expect(z,'85.7%, 95.5% and 10.15','100%, 98.3% and 2.62 mm','90.9%, 86.4%','8.58 mm','Fig. 3')
    roc=[]
    for target,comp,pct,cut in (('pre-SCA3','HCs',(85.7,95.5),10.15),('sym-SCA3','HCs',(100.,98.3),2.62),('sym-SCA3','pre-SCA3',(90.9,86.4),8.58)):
        n={'pre-SCA3':22,'sym-SCA3':59,'HCs':35}
        mapping=[{g:[k for k in range(n[g]+1) if round(k/n[g]*100,1)==v] for g in [target,comp]} for v in pct]
        assert mapping[1][target] and mapping[0][comp] and not (mapping[0][target] and mapping[1][comp])
        roc.append(dict(contrast=[target,comp],n=[n[target],n[comp]],cutoff_mm=cut,printed=[*pct],compatible_numerators=mapping,
            target_positive={'sensitivity':[mapping[1][target][0],n[target]],'specificity':[mapping[0][comp][0],n[comp]]}))
    with fitz.open(args.cache/name) as d:
        im=[i for i in d[7].get_image_info(xrefs=True) if i['xref']==55]
        assert len(im)==1
        pix=fitz.Pixmap(d,55)
        assert (pix.width,pix.height)==(1540,480)
        fig=dict(pdf_page=8,xref=55,pixels=[pix.width,pix.height],pdf_pt_bbox=im[0]['bbox'],
            decoded_samples_sha256=hashlib.sha256(pix.samples).hexdigest())
    rounded={k:max(abs(tau(59,39.9+a,10.8+b,35,38.6+c,12.1+d,pool)['t']) for a,b,c,d in itertools.product([-.05,.05],repeat=4)) for k,pool in [('welch',False),('pooled',True)]}
    return {'native_figure3':fig,'figure3':roc,'table2_age':{'printed_t_p':[5.430,.449],
        'welch':tau(59,39.9,10.8,35,38.6,12.1,False),'pooled':tau(59,39.9,10.8,35,38.6,12.1,True),'max_abs_t_with_display_rounding':rounded}}

def qiu():
    ab=' '.join(html.parse(str(args.cache/'eur23.html')).xpath('//section[@data-title="Abstract"]//text()'))
    expect(ab,'in 52 SCA3 (15 pre-symptomatic)','Twenty SCA3 patients (5 pre- and 15 symptomatic) were followed')
    s=rows(html.parse(str(args.cache/'eur23-table1.html')),'//table//tr')
    expect(' '.join(s[0]),'Pre-SCA3(15)','Sym-SCA3(37)','Pre-SCA3 subgroup(5)','Sym-SCA3 subgroup(15)')
    def cell(total,sub,N,n):
        low,high=max(0,total-(N-n)),min(total,n)
        return dict(total=total,baseline_subset=sub,total_n=N,subset_n=n,complement_n=N-n,
            implied_positive_complement=total-sub,admissible_positive_subset=[low,high],subset_violation=max(low-sub,sub-high,0))
    r={}
    for lab in ['Hyperreflexia in lower limbs','Hyporeflexia in lower limbs','Extensor plantar','Parkinsonian symptoms','Hypertonia']:
        row=next(x for x in s if x[0].startswith(lab+','))
        r[lab]=cell(geti(row[3]),geti(row[6]),37,15)
    assert [r[x]['subset_violation'] for x in r]==[8,6,0,0,0]
    hyp=next(x for x in s if x[0].startswith('Hyperreflexia in lower limbs'))
    return dict(source_table='Table 1',symptoms=r,presymptomatic_hyperreflexia_control=cell(geti(hyp[2]),geti(hyp[4]),15,5),
       total_column_swap_sensitivity_check={'hyperreflexia':cell(28,12,37,15),'hyporeflexia':cell(4,0,37,15)},
       healthy_aggregate={'n':35,'sex_M_F':s[2][1],'age':s[3][1]})

def cohort():
    a,b,c=extract('cohort319.pdf',1),extract('cohort319.pdf',2),extract('cohort319-sup.pdf',2)
    for s,need in ((a,['319 individuals','284 distinct SCA3 families']),(b,['295 patients','24 pre-symptomatic carriers','hazard ratio = 1.092',
            '[1.013–1.156], P = 0.003','1.115, 95% CI [1.012–1.229]','one-year follow-up of 49 patients',
            'evaluated using the Mann–Whitney U test','2.73 ± 1.56','3.94 ± 2.23','U = 831.000','−2.675, P = 0.007']),
            (c,['Supplementary Table 2: Logistic regression','OR (95%)','1.092 (1.031–','1.156) 0.003','1.115 (1.012–','1.229) 0.027'])):
        expect(s,*need)
    integers=[[k for k in range(49*16+1) if round(k/49,2)==m] for m in (2.73,3.94)]
    assert integers==[[134],[193]]
    return dict(full_people=319,families=284,manifest_presym=[295,24],followed_people=49,
        extensor_plantar={'printed_main':{'label':'HR','estimate':1.092,'ci':[1.013,1.156],'p':.003},
        'printed_supplement':{'label':'OR','estimate':1.092,'ci':[1.031,1.156],'p':.003},
        'implied_lower_if_log_wald_at_printed_point_and_upper':1.092**2/1.156},
        dystonia={'printed_label_main':'HR','printed_label_supplement':'OR','point_ci_p':[1.115,1.012,1.229,.027]},
        repeated_1y={'printed_independent_U':831.,'z':-2.675,'p':.007,'means':[2.73,3.94],
            'unique_integer_sums_if_complete':integers,'paired_mean_increase_if_complete':(193-134)/49})

def natural():
    s=rows(etree.parse(str(args.cache/'natural22.xml')),'//table-wrap[@id="T1"]//tr')
    d={r[0]:r[1:] for r in s[1:]}
    expect(extract('natural22.pdf',4),'Subgroup with at least one follow-up','44.67 ± 11.29','44.42 ± 10.81','32,140.00','0.838','138 (52.5%)','131 (53.0%)')
    assert d['No.'][:2]==['263','247']
    n,m=[geti(x) for x in d['No.'][:2]]
    w,v=[geti(x) for x in d['Women (%)'][:2]]
    am,bm=[float(x.split()[0]) for x in d['Age at baseline (years)'][:2]]
    u=float(d['Age at baseline (years)'][2].replace(',',''))
    mean_u=n*m/2
    sd_u=math.sqrt(n*m*(n+m+1)/12)
    complement=(n*am-m*bm)/(n-m)
    delta=.005*(n+m)/(n-m)
    return dict(n_full=n,n_retained=m,n_overlap=m,n_disjoint_not_retained=n-m,reported_age_p=float(d['Age at baseline (years)'][3]),
       independent_no_ties_normal_p_from_U=math.erfc((abs(u-mean_u)-.5)/sd_u/math.sqrt(2)),u=u,
       baseline_age_means_full_retained=[am,bm],not_retained_mean_age_if_complete=complement,
       not_retained_mean_age_rounding_bounds_if_complete=[complement-delta,complement+delta],
       women_full_retained_complement=[w,v,w-v],printed_sex_p=float(d['Women (%)'][3]),
       independent_pearson_overlapping_groups_p=chi2_contingency([[w,n-w],[v,m-v]],correction=False).pvalue,
       independent_pearson_disjoint_groups_p=chi2_contingency([[v,m-v],[w-v,n-m-w+v]],correction=False).pvalue)

def peng_atlas():
    s=rows(etree.parse(str(args.cache/'gene19.xml')),'//table-wrap[@id="T3"]//tr')
    i=next(x for x in s if 'Left cerebellar culmen' in x[1]);j=next(x for x in s if 'Right cerebellar culmen' in x[1])
    a,b=[tuple(int(strip(v)) for v in x[-3:]) for x in (i,j)]
    assert (a,b)==((-5,62,-9),(25,-42,-22))
    expect(extract('gene19.pdf',6),'ICARS Left cerebellar culmen 246 4.64 −5 62 −9','CAG Right cerebellar culmen 215 2.89 25 −42 −22')
    f=(args.cache/'atlas.nii').read_bytes()
    assert struct.unpack_from('<i',f)[0]==348
    dim=struct.unpack_from('<8h',f,40)[1:4]
    assert struct.unpack_from('<h',f,70)[0]==2 and struct.unpack_from('<h',f,254)[0]>0
    offset=int(struct.unpack_from('<f',f,108)[0])
    mat=np.array(struct.unpack_from('<12f',f,280)).reshape(3,4)
    arr=np.frombuffer(f,dtype='u1',count=math.prod(dim),offset=offset).reshape(dim,order='F')
    pts=np.argwhere(arr>0)@mat[:,:3].T+mat[:,3]
    def point(q):
        idx=np.rint(np.linalg.solve(mat[:,:3],np.array(q)-mat[:,3])).astype(int)
        assert np.allclose(mat[:,:3]@idx+mat[:,3],q)
        in_grid=bool(np.all(idx>=0) and np.all(idx<dim))
        dist=np.linalg.norm(pts-q,axis=1); p0=int(dist.argmin())
        return {'mni':q,'in_grid':in_grid,'label_if_in_grid':int(arr[tuple(idx)]) if in_grid else None,
                'nearest_labeled_voxel_mm':float(dist[p0]),'nearest_labeled_mni':pts[p0].tolist()}
    return dict(nonzero_voxels=len(pts),mni_roi_bounds=[pts.min(axis=0).tolist(),pts.max(axis=0).tolist()],
       published_ICARS_left_culmen=point(a),illustrative_single_sign_change=point((a[0],-a[1],a[2])),
       published_CAG_right_culmen_positive_control=point(b))

def source_check():
    manifest=json.loads((HERE/'sources.json').read_text())
    for s in manifest['sources']:
        a=args.cache/s['file']
        if not a.exists() and args.download:
            a.parent.mkdir(parents=True,exist_ok=True)
            subprocess.run(['curl','-LfSs','--retry','2','--max-time','90',s['url'],'--output',str(a)],check=True)
        b=a.read_bytes()
        assert len(b)==s['bytes'] and hashlib.sha256(b).hexdigest()==s['sha256'], s['file']

source_check()
data={'zeng_structural_roc':zeng(),'qiu_nested_baseline':qiu(),'li_319':cohort(),'peng_longitudinal':natural(),'peng_mni':peng_atlas()}
out=json.dumps(data,ensure_ascii=False,indent=2,sort_keys=True)+'\n'
if args.output:args.output.write_text(out)
else:print(out,end='')
