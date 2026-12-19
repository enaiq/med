#!/usr/bin/env python3
"""Public clinical table and figure audit. Outputs aggregates, never patient records."""
from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, product
import io
import json
import math
from pathlib import Path
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor

import cv2
import fitz
from lxml import html
import numpy as np
from PIL import Image
from scipy.stats import chi2_contingency, ttest_ind_from_stats, t

HERE = Path(__file__).resolve().parent
SOURCES = json.loads((HERE / 'sources.json').read_text())


def fetch(key, cache, refresh):
    row = SOURCES['files'][key]
    p = cache / key
    if refresh or not p.exists():
        tmp = p.with_suffix(p.suffix + '.part')
        for url in [row['url'], *row.get('alternate_urls', [])]:
            cmd = ['curl','-fLsS','--retry','2','--retry-delay','1','--max-time','40',
                   '-A',SOURCES['user_agent'],'-o',str(tmp),url]
            ret = subprocess.run(cmd, capture_output=True)
            if ret.returncode: continue
            b = tmp.read_bytes()
            if (not row.get('dynamic_html')) and sha256(b).hexdigest() != row['sha256']: continue
            if row.get('dynamic_html') and any(s not in b for s in [q.encode() for q in row['markers']]): continue
            tmp.replace(p)
            break
        else:
            if tmp.exists(): tmp.unlink()
            raise ValueError('Evidence source failed validation: ' + key)
        if tmp.exists(): tmp.unlink()
    b = p.read_bytes()
    if row.get('dynamic_html'):
        assert all(s.encode() in b for s in row['markers']), key
    else:
        assert sha256(b).hexdigest() == row['sha256'], key
    return b


def ffh(a):
    """Two-sided Fisher–Freeman–Halton, sum fixed-margin table probabilities ≤ observed."""
    n = list(map(sum, zip(*a)))
    k = sum(a[1])
    def weight(b): return math.prod(math.comb(c,d) for c,d in zip(n,b))
    obs = weight(a[1])
    numer = sum(w for b in product(*(range(min(m,k)+1) for m in n)) if sum(b)==k
                and (w:=weight(b)) <= obs)
    return numer / math.comb(sum(n),k)


def tests(a):
    v={'Pearson':chi2_contingency(a,correction=False).pvalue,'Fisher_Freeman_Halton':ffh(a)}
    if len(a[0])==2: v['Yates']=chi2_contingency(a,correction=True).pvalue
    return v


def zhu(b):
    h = html.fromstring(b.decode('utf-8'))
    tbls={}
    for elt in h.xpath('//table'):
        rows=[[' '.join(c.text_content().split()) for c in r.xpath('./th|./td')] for r in elt.xpath('./tbody/tr|./tr|./thead/tr')]
        if not rows or not rows[0]:continue
        hdr=rows[0]
        if hdr[0]=='磁共振' and len(hdr)==6: key=1
        elif hdr[0]=='临床预后' and len(hdr)==6: key=2
        elif hdr[0]=='磁共振' and len(hdr)==4: key=3
        elif hdr[0]=='手术方式' and len(hdr)==4: key=4
        elif hdr[:2]==['','病理类型'] and len(hdr)==7: key=5
        else: continue
        if key in tbls: assert tbls[key]==rows
        tbls[key]=rows
    assert set(tbls)=={1,2,3,4,5}
    m = {k:[[int(v) for v in r[1:]] for r in tbls[k][1:]] for k in [1,2,3,4]}
    htext=' '.join(h.text_content().split())
    assert '进行了二次手术' in htext and re.search(r'预后Engel\s*3级或4级共10例', htext)
    reported={}
    for p,n in [('0.009','T1'),('0.239','T2'),('0.032','T3'),('0.854','T4')]:
        assert re.search(r'P\s*[=＝]\s*'+p.replace('.','\\.'),htext), (p,n)
        reported[n]=float(p)
    d = dict(sorted(Counter(r[1] for r in tbls[5][1:] if r[0].isdigit()).items()))
    assert m[1] == m[2] and sum(d.values())==6
    assert m[2][1][3] == 0 and d['FCDⅢ型'] == 3
    return {'same_body_cells_table1_and_table2':sum(u==v for a,b in zip(m[1][:2],m[2][:2]) for u,v in zip(a[:-1],b[:-1])),
            'table_matrices_with_margins':m,'printed_p':reported,
            'p_recalculated':{k:tests([r[:-1] for r in T[:2]]) for k,T in m.items()},
            'table5_reoperations_from_10_first_outcome_Engel_3_4_by_pathology':d,
            'type_III_Engel_3_4_minimum_from_table5':d['FCDⅢ型']}


def yu(b):
    p=fitz.open(stream=b,filetype='pdf')
    pages=[' '.join(z.get_text(sort=True).split()) for z in p]
    def nums(pattern, txt, casts):
        m=re.search(pattern,txt)
        if not m: raise ValueError(pattern)
        return [f(v) for f,v in zip(casts,m.groups())]
    ln=pages[3].split('Acute postoperative seizure (%)')[-1]
    apos=nums(r'0\.002\s+Yes\s+(\d+)\s+(\d+)\s+(\d+)\s+No\s+(\d+)\s+(\d+)\s+(\d+)',ln,[int]*6)
    n1,y1,k1,n0,y0,k0=apos
    assert (n1+n0,y1+y0,k1+k0)==(76,60,16)
    nI,nII=y1+y0,k1+k0
    fp=r'(\d+\.\d+)\s*±\s*(\d+\.\d+)\s+(\d+\.\d+)\s*±\s*(\d+\.\d+)\s+(\d+\.\d+)\s*±\s*(\d+\.\d+)\s+(\d+\.\d+)'
    means={}
    for label in ['Age at surgery (years) (SD)','Age at seizure onset (years) (SD)','Follow-up time (years) (SD)']:
        o,sd,m1,s1,m2,s2,q=nums(re.escape(label)+r'\s+'+fp,pages[3],[float]*7)
        mu=(nI*m1+nII*m2)/(nI+nII)
        d = np.array([s1,s2],dtype=float)-.005
        maxd=abs(m1-m2)+.01
        wp=ttest_ind_from_stats(m1,s1,nI,m2,s2,nII,equal_var=False).pvalue
        sp=ttest_ind_from_stats(m1,s1,nI,m2,s2,nII).pvalue
        w_z=maxd/np.sqrt(d[0]**2/nI+d[1]**2/nII)
        s_z=maxd/np.sqrt(((nI-1)*d[0]**2+(nII-1)*d[1]**2)/(nI+nII-2)*(1/nI+1/nII))
        conservative_min_welch=math.erfc(w_z/math.sqrt(2))
        means[label]={'overall_reported':o,'overall_sd_reported':sd,'groups_mean_sd':[[m1,s1],[m2,s2]],'p_printed':q,
            'weighted_mean':mu,'weighted_mean_rounding_interval':[mu-.005,mu+.005],
            'overall_rounding_interval':[o-.005,o+.005],'Student_p':sp,'Welch_p':wp,
            'Student_conservative_p_min_over_rounding':2*t.sf(s_z,nI+nII-2),
            'Welch_conservative_p_min_over_rounding':conservative_min_welch}
    follow=nums(r'Follow-up time \(years\)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+1\s+([\d.]+)\s+([\d.]+)', pages[5],[float]*5)
    beta=nums(r'APOS\s+([-−\d.]+)\s+([\d.]+)\s+([\d.]+)\s+1\s+([\d.]+)\s+([\d.]+)',pages[5],[lambda a:float(a.replace('−','-')),float,float,float,float])
    conclusion=' '.join(p[7].get_text(clip=fitz.Rect(0,0,p[7].rect.width/2,p[7].rect.height)).split())
    assert 'significant independent predictors of prognosis' in pages[0] and 'no independent prognostic factors' in conclusion
    assert re.search(r'FCD IIb\s+27\s+\(37.0\)\s+25\s+2', pages[4])
    discussion=' '.join(p[6].get_text(clip=fitz.Rect(p[6].rect.width/2,0,p[6].rect.width,p[6].rect.height)).split())
    assert 'All the patients with FCD IIb and FCD Ia' in discussion
    return {'Table1_APOS_rows_yes_no':[[y1,k1],[y0,k0]],'Table1_APOS_p_checks':tests([[y1,k1],[y0,k0]]),
            'Table1_Engel_group_sizes':[nI,nII],'Table1_mean_checks':means,
            'Table6_APOS_B_SE_Wald_P_OR':beta,'Table6_Followup_B_SE_Wald_P_OR':follow,
            'minimal_model_based_SE_binary_unweighted_with_intercept':2*math.sqrt(1/n1+1/n0),
            'minimal_model_based_SE_with_binary_outcome_group_score_equations':math.sqrt(1/(y1*k1/n1)+1/(y0*k0/n0)),
            'abstract_covariates':['pathology','APOS'],'Table6_covariates':['follow-up time','APOS'],
            'conclusion_claim':'no independent prognostic factors',
            'Table2_FCD_IIb_Engel_I_II_IV':[25,2]}


def shao_table(b):
    d=fitz.open(stream=b,filetype='pdf');all_cells=[]
    for i in range(9,15):
        p=d[i];cuts=sorted({round(z['rect'].y0,2) for z in p.get_drawings()
             if abs(z['rect'].x0-87.9)<.4 and z['rect'].x1>326 and z['rect'].height<.8})
        groups=defaultdict(list)
        for x,y,x1,y1,l,*_ in p.get_text('words'):
            groups[bisect_right(cuts,(y+y1)/2)].append((x,y,l))
        for words in groups.values():
            donor=[int(l) for x,y,l in words if x<118 and l.isdigit()]
            rr=defaultdict(list)
            for x,y,l in words:
                if x>232: rr[round(y,1)].append((x,l))
            for rr1 in rr.values():
                ts=[l for x,l in sorted(rr1)]
                if not(ts[-2:] in [['Yes','Yes'],['Yes','No'],['No','Yes'],['No','No']]):continue
                assert len(donor)==1 and len(ts)==6 and ts[0].isdigit() and ts[1].isdigit()
                assert ts[2] in ['PY','DN'] and ts[3] in ['upper','deeper']
                all_cells.append((donor[0],int(ts[0]),int(ts[1]),ts[2],ts[3],ts[4]=='Yes',ts[5]=='Yes'))
    assert len(set((v[0],v[1],v[2]) for v in all_cells))==len(all_cells)
    def sumup(ix):
        g=defaultdict(Counter)
        for v in all_cells:
            if v[ix]:g[('UL' if v[4]=='upper' else 'DL')+'-'+v[3]][v[0]]+=1
        return {k:{'cells':sum(vc.values()),'donors':len(vc),'largest_within_donor':max(vc.values())} for k,vc in sorted(g.items())}
    e=sumup(5); m=sumup(6)
    return {'table_S2_electrophysiology_yes':e,'table_S2_morphology_yes':m,'table_S2_cell_detail_rows':len(all_cells),
         'table_S2_distinct_aliased_donors_with_cell_records':len(set(v[0] for v in all_cells))}


# x0,y0,x1,y1; indices count top down in each row group. RGB Blue channel of DAPI.
FIXED={
 '4B-1':('fig4',(85,1241,349,1508)),'4B-2':('fig4',(85,1576,349,1845)),'4B-3':('fig4',(85,1911,349,2171)),
 'S3C-1':('supp3',(38,1078,200,1259)),'S3C-2':('supp3',(38,1302,200,1467)),'S3C-3':('supp3',(38,1508,200,1662)),
 '6A-1':('fig6',(160,38,461,349)),'6A-2':('fig6',(160,424,461,732)),'6A-3':('fig6',(160,810,461,1112)),
 '6B-1':('fig6',(152,1705,401,1959)),'6B-2':('fig6',(152,2032,401,2290)),'6B-3':('fig6',(152,2365,401,2611)),
 '7A-1':('fig7',(110,87,425,414)),'7A-2':('fig7',(110,566,425,893)),
 'S4A-1':('supp5a',(161,51,347,244)),'S4A-2':('supp5a',(161,292,347,481)),'S4A-3':('supp5a',(161,528,347,718)),
 'S4B-1':('supp5a',(161,1093,347,1218)),'S4B-2':('supp5b',(159,108,351,303)),'S4B-3':('supp5b',(159,349,351,539)),
}

def shao_fig(b):
    cv2.setNumThreads(1); cv2.setRNGSeed(53126)
    d=fitz.open(stream=b['shao-supp.pdf'],filetype='pdf')
    def ext(p,k):return d.extract_image(d[p].get_images(full=True)[k][0])['image']
    bs={**{'fig'+str(i):b['shao-fig'+str(i)+'.png'] for i in (4,6,7)},
        'supp3':ext(2,0),'supp5a':ext(4,0),'supp5b':ext(4,1)}
    arr={k:np.array(Image.open(io.BytesIO(v)).convert('RGB')) for k,v in bs.items()}
    sift=cv2.SIFT_create(nfeatures=350,nOctaveLayers=4,contrastThreshold=.012,edgeThreshold=12,sigma=1.4)
    feat={}
    for key,(src,(x,y,X,Y)) in FIXED.items():
        raw=arr[src][y:Y,x:X,2]
        f=cv2.createCLAHE(clipLimit=1.8,tileGridSize=(8,8)).apply(raw)
        feat[key]=(raw,{q:sift.detectAndCompute(z,None) for q,z in [('id',f),('mirror',cv2.flip(f,1))]})
    ret=[]; negative_peak=0; valid_geometry=0
    for (i,(a,fa)),(j,(b,fb)) in combinations(feat.items(),2):
        k1,d1=fa['id']
        for m,(k2,d2) in fb.items():
            if d1 is None or d2 is None or min(len(d1),len(d2))<2:continue
            good=[w for w,v in cv2.BFMatcher().knnMatch(d1,d2,k=2) if w.distance < .74*v.distance]
            if len(good)<5:continue
            p=np.float32([k1[w.queryIdx].pt for w in good]);q=np.float32([k2[w.trainIdx].pt for w in good]);
            M,inl=cv2.estimateAffinePartial2D(q,p,ransacReprojThreshold=3,maxIters=3500,confidence=.999)
            if inl is None or (n:=int(inl.sum())) < 5:continue
            v=b if m=='id' else cv2.flip(b,1)
            v1=cv2.warpAffine(v,M,(a.shape[1],a.shape[0]));mask=cv2.warpAffine(np.full(v.shape,255,np.uint8),M,(a.shape[1],a.shape[0]))==255
            frac=mask.mean()
            if frac==0 or a[mask].std()==0 or v1[mask].std()==0:continue
            r=float(np.corrcoef(a[mask],v1[mask])[0,1]);valid_geometry+=1
            if n>=7 and frac>=.20 and r>=.70:
                ret.append({'pair':[i,j],'orientation':m,'matches':len(good),'inliers':n,'overlap_fraction':round(float(frac),4),
                           'Blue_pixel_Pearson_r':round(r,5),'right_to_left_local_matrix':M.round(5).tolist()})
            elif frac>=.20: negative_peak=max(negative_peak,r)
    return {'panels':FIXED,'images_wh':{k:list(v.shape[-2::-1]) for k,v in arr.items()},'pair_count':len(FIXED)*(len(FIXED)-1)//2,
            'orientations_per_pair':2,'geometry_with_5_or_more_inliers':valid_geometry,
            'max_corr_other_pairs_with_min_overlap':round(negative_peak,5),'matching_pairs':ret}


def main():
    ap=ArgumentParser();ap.add_argument('--cache',type=Path,default=HERE/'download-cache');ap.add_argument('--out',type=Path,default=HERE/'reproduced.json');ap.add_argument('--refresh',action='store_true');a=ap.parse_args();a.cache.mkdir(parents=True,exist_ok=True)
    keys=list(SOURCES['files'])
    with ThreadPoolExecutor(max_workers=5) as e: bs=dict(zip(keys,e.map(lambda k:fetch(k,a.cache,a.refresh),keys)))
    rr={'Zhu':zhu(bs['zhu-full.html']),'Yu':yu(bs['yu.pdf']),'Shao':shao_table(bs['shao-supp.pdf'])}
    for figure,category,src in [('fig3C','electrophysiology','shao-f3.html'),('fig2B','morphology','shao-f2.html')]:
        body=' '.join(html.fromstring(bs[src]).text_content().split())
        hits=re.findall(r'(UL-DN|UL-PY|DL-DN|DL-PY)\s*[,()]?\s*n\s*=\s*(\d+)',body)
        groups={k:int(v) for k,v in hits}
        assert set(groups)=={'UL-DN','UL-PY','DL-DN','DL-PY'},hits
        rr['Shao']['printed_'+figure+'_'+category+'_groups']=groups
    for cat,figure in [('electrophysiology','fig3C'),('morphology','fig2B')]:
        rr['Shao'][cat+'_printed_minus_supplement']={k:v-rr['Shao']['table_S2_'+cat+'_yes'][k]['cells'] for k,v in rr['Shao']['printed_'+figure+'_'+cat+'_groups'].items()}
    rr['Shao_image_controls']=shao_fig(bs)
    a.out.write_text(json.dumps(rr,ensure_ascii=False,sort_keys=True,indent=2)+'\n')

if __name__=='__main__':main()
