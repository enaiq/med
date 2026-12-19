#!/usr/bin/env python3
"""Recompute aggregate table, plot, and source comparisons from frozen publisher files."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from math import comb, exp, prod
import json
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile
import fitz
import numpy as np
from lxml import etree
from openpyxl import load_workbook
from scipy.stats import chi2

HOME=Path(__file__).resolve().parent
frozen=json.loads((HOME/'sources.json').read_text())
def norm(s):
    return ' '.join(str(s).replace('\xa0',' ').split())
def ml(x):
    return norm(''.join(x.itertext()))
def dig(s):
    return [int(x) for x in re.findall(r'(?<![\d.])\d+(?![\d.])',s)]
def readpdf(path):
    return subprocess.check_output(['pdftotext','-layout',str(path),'-']).decode()
def fetch(cache, offline):
    cache.mkdir(parents=True,exist_ok=True)
    for entry in frozen['binary_sources']:
        k,u=entry['name'],entry['url']
        p=cache/k
        if not p.exists():
            if offline:
                raise FileNotFoundError(p)
            tmp=p.with_suffix(p.suffix+'.partial')
            subprocess.run(['curl','-fLsS','--retry','1','--max-time','40',u,'-o',str(tmp)],check=True)
            tmp.replace(p)
        assert p.stat().st_size==entry['bytes'] and sha256(p.read_bytes()).hexdigest()==entry['sha256'], (k,'source hash')
    return cache

def figure(path,page,params,times):
    out={}
    with fitz.open(path) as doc:
        pg=doc[page-1]; drawings=pg.get_drawings()
        for panel,(xi,xvals,yi,yvals,curves) in params.items():
            def lines(indices):
                p=[]
                for j in indices:
                    k,a,b=drawings[j]['items'][0]
                    assert k=='l'
                    p.append(((a.x+b.x)/2,(a.y+b.y)/2))
                return p
            xs=[a for a,b in lines(xi)]; ys=[b for a,b in lines(yi)]
            xstep,x0=np.polyfit(xvals,xs,1)
            ystep,y0=np.polyfit(yvals,ys,1)
            o={'axis_x_pt':list(zip(xvals,[round(x,3) for x in xs])),'axis_y_pt':list(zip(yvals,[round(y,3) for y in ys])),'linfit_max_residual_pt':[round(max(abs(np.array(xs)-xstep*np.array(xvals)-x0)),4),round(max(abs(np.array(ys)-ystep*np.array(yvals)-y0)),4)],'paths':{}}
            for label,j in curves.items():
                seg=[];drops=[]
                for it in drawings[j]['items']:
                    if it[0]!='l':
                        continue
                    _,p,q=it
                    xa,xb=sorted(((p.x-x0)/xstep,(q.x-x0)/xstep))
                    ya,yb=sorted(((p.y-y0)/ystep,(q.y-y0)/ystep))
                    if abs(p.y-q.y)<.25 and abs(p.x-q.x)>.25:
                        seg.append((xa,xb,(ya+yb)/2))
                    elif abs(p.x-q.x)<.3 and ya<.5<yb:
                        drops.append((xa+xb)/2)
                assert len(seg)>=2
                ps={}
                for t in times:
                    hit=[p for l,h,p in seg if l<=t<h]
                    ps[str(t)]=round(hit[0]*100,2) if hit else None
                o['paths'][label]={'path_index':j,'horizontal_segments':len(seg),'S_pct_at_month':ps,'visual_crossing_0_50_month':round(drops[0],2) if drops else None,'rendered_line_ends_month':round(max(s[1] for s in seg),2)}
            out[panel]=o
    return out

def table_integer(trans,row):
    ans=[]
    for line in trans.splitlines():
        m=re.match(r'^\s*'+row+r'\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*\(',line)
        if m:ans.append([int(x) for x in m.groups()])
    assert len(ans)==1,(row,ans)
    return ans[0]

def fixed_margins(ns,xs):
    assert len(ns) in (2,3) and len(ns)==len(xs)
    k=sum(xs)
    obs=prod(comb(n,i) for n,i in zip(ns,xs))
    weight=sum(prod(comb(n,i) for n,i in zip(ns,v)) for ini in product(*(range(n+1) for n in ns[:-1])) if 0<=k-sum(ini)<=ns[-1] for v in [(*ini,k-sum(ini))] if prod(comb(n,i) for n,i in zip(ns,v))<=obs)
    return weight/comb(sum(ns),k)

def historical(c):
    t=readpdf(c/'g2012b.pdf'); c11=readpdf(c/'g2011b.pdf')
    assert 'with the median survival time 84.0 mo' in t and 'among the patients with between different pathological' in t
    assert 'accompanied' in t and 'by MACAs of the appendix' in t
    assert 'added 52 new cases' in t and 'divided 40 cases' in t
    assert '54.3%, 23.8% and 13.6%' in c11
    iv={i:table_integer(t,p) for i,p in {'UR':'UR','UP':'UP','Appendicitis':'Appendicitis','LAMN':'LAMN','MACA':'MACA','Simple':'Simple','FP':'FP','EP':'EP','Carcinomatous':'Carcinomatous','Minimal':'Minimal','Moderate':'Moderate','Marked':'Marked','Rare':'Rare','Occasional':'Occasional','Abundant':'Abundant'}.items()}
    sx=[49,26,17]
    assert iv['MACA']==[10,10,9,29] and iv['Rare']==[48,13,1,52]
    visible2012=figure(c/'g2012b.pdf',5,{
        'Fig4A': (list(range(22,27)),[0,100,200,300,400],list(range(16,22)),[1,.8,.6,.4,.2,0],{'DPAM':27,'PMCA-I/D':47,'PMCA':70}),
        'Fig4B': (list(range(91,96)),[0,100,200,300,400],list(range(85,91)),[1,.8,.6,.4,.2,0],{'under40':98,'middle':97,'at_least60':96})
    },[36,60,120])
    visible2011=figure(c/'g2011b.pdf',5,{'Fig5':([36+4*k for k in range(15)],list(range(20,301,20)),list(range(16,36)),list(np.linspace(1,.05,20)),{'35 women':98})},[36,60,120])
    zh=frozen['rendered_source_observations']['pla2012']
    assert all(zh['table1_appendix'][i]==iv[i] for i in zh['table1_appendix'])
    stage_zh=zh['stage_S_pct_36_60_120']
    stage_w={'DPAM':[97.,80.,65.], 'PMCA-I/D':[80.,67.,28.], 'PMCA':[67.,50.,14.]}
    assert 'PMCAI/D and PMCA was 97.0%, 80.0% and 67.0%' in t
    assert '28.0% and 14.0%, respectively' in t
    cn_count=zh['other_table2_count_strata']
    return {'figures':dict(wjg2011=visible2011,wjg2012=visible2012),'clinical_and_pathology_aggregate_matches':{'histologic_group_n':sx,'histologic_group_deaths':[8,6,8],'reported_median_months':[312.9,84.,31.7],'appendix_table_rows':{i:iv[i] for i in ['UR','UP','Appendicitis','LAMN','MACA']},'published_max_age':{'table1_both':79,'results_both':76},'sex':[45,47],'death_status_counts':[22,56,14]},
            'stage_survival_pct_36_60_120':dict(chinese=stage_zh,wjg=stage_w),'PMCA_count_without_recorded_MACA':sx[2]-iv['MACA'][2],
            'PMCA_latest_followup_CN_text_and_footnote_months':[108,96],
            'PMCA_chinese_last_pct':14,
            'whole_sample_body_S120_pct':{'Chinese':49.,'WJG':49.1},'both_reported_whole_median_months':124,
            'CN_table2_strata_sums':{k:sum(v) for k,v in cn_count.items()},
            'appendix_log_rank_printed_chi2_p':[9.633,.008],'appendix_log_rank_p_df1_df2':[float(chi2.sf(9.633,i)) for i in [1,2]],
            'architecture_bookkeeping_count_by_stage':[sum(iv[l][i] for l in ['Simple','FP','EP','Carcinomatous']) for i in range(3)],
            'atypia_bookkeeping_count_by_stage':[sum(iv[l][i] for l in ['Minimal','Moderate','Marked']) for i in range(3)],
            'rare_mitosis_sum_and_printed':[sum(iv['Rare'][:3]),iv['Rare'][3]],
            'earlier_disclosed_cases':40,'new_cases':52}

def ma(c):
    e=etree.parse(c/'nlm.xml')
    en=ml(e.xpath("//PubmedArticle[MedlineCitation/PMID='32306005']//AbstractText[@Label='RESULTS']")[0])
    zh=ml(e.xpath("//PubmedArticle[MedlineCitation/PMID='32306005']//AbstractText[@Label='结果']")[0])
    hits=re.search(r'median overall survival \(OS\) was ([\d.]+) months \(95%CI: ([\d.]+)-([\d.]+)',en)
    assert hits and '12.7个月(95%CI:10.4~11.5个月)' in zh
    groups=frozen['rendered_source_observations']['ma2020']['table2_positive_by_TSR']
    n=[19,11]
    vals=[float(x) for x in hits.groups()]
    return {'cohort_n':30,'reported_estimate_months':vals[0],'reported_interval_95_months':vals[1:],
            'estimate_minus_interval_upper_months':round(vals[0]-vals[2],3),
            'TSR_low_high_n':n,'table2_comparisons':{k:{'stratum_yes':v,'fisher_two_sided':fixed_margins(n,v)} for k,v in groups.items()},
            'printed_TSR_log_rank_p_from_chi_square':float(chi2.sf(3.996,1))}

def x2026(c):
    d=etree.parse(c/'xiang2.xml')
    fig1=ml(d.xpath("//fig[label='FIGURE 1']/caption")[0])
    assert 'reused from Figure 1C, Figure 1F, Figure S3A, and Figure 7E' in fig1
    assert 'Wilcoxon rank‐sum test' in fig1
    g=[]; compare=[]
    for fname in ('xiang2.xlsx','xiang2026.xlsx'):
        sheets=[]
        for s in load_workbook(c/fname, read_only=True,data_only=True):
            records=list(s.values)
            ss=[r[:9] for r in records[2:] if r[0] and r[1]]
            assert records[1][0]=='Sample ID' and records[1][1]=='Patient ID'
            sheets.append(ss)
        compare.append(sheets)
    assert compare[0]==compare[1]
    for rr in compare[0]:
        groups=defaultdict(Counter); names={'Non-neoplastic appendix':'NNA','Appendiceal mucinous neoplasm':'PT'}
        for r in rr: groups[r[1]][names.get(r[6],'MT')]+=1
        group_labels=['NNA','PT','MT']
        g.append({'specimens':len(rr),'donor_codes':len(groups),'specimen_tissues':{t:sum(v[t] for v in groups.values()) for t in group_labels},
                  'donors_with_tissue':{t:sum(v[t]>0 for v in groups.values()) for t in group_labels},
                  'donors_with_both_PT_MT':sum(v['PT']>0 and v['MT']>0 for v in groups.values()),
                  'max_specimens_from_one_donor_by_tissue':{t:max(v[t] for v in groups.values()) for t in group_labels}})
    return {'S1':g[0],'S2':g[1],'release_sheets_identical_rows':True,
            'matched_S1_four_donor_exact_sign_flip_min_2sided':2/2**g[0]['donors_with_both_PT_MT'],
            'disclosed_reuse':{'Fig1A':['Fig1C','Fig1F','FigS3A','Fig7E']}}

def w2025(c):
    with ZipFile(c/'w2025sup.docx') as ff: w=etree.fromstring(ff.read('word/document.xml'))
    tables=[]
    for t in w.xpath('//*[local-name()="tbl"]'):
        tables.append([[''.join(c.xpath('.//*[local-name()="t"]/text()')).strip() for c in r.xpath('./*[local-name()="tc"]')] for r in t.xpath('./*[local-name()="tr"]')])
    nums=[51,23,7];out={}
    for row in tables[2][1:]:
        if row[0] in ['KRAS','TP53','SMAD4','ATM']:
            y=[int(re.match(r'\d+',v).group()) for v in row[2:5]]
            out[row[0]]={'positive_by_grade':y,'published':float(re.match(r'[\d.]+',row[5]).group()),'fisher':fixed_margins(nums,y)}
    assert all(round(x['fisher'],3)==x['published'] for x in out.values())
    return out

def ov2020(c):
    d=etree.parse(c/'ov2020.xml')
    table=d.xpath("//table-wrap[label='Table 2']")[0]; rows=table.xpath('.//tbody/tr')
    vals=[int(re.fullmatch(r'(\d+)%',ml(r.xpath('./td')[-1])).group(1)) for r in rows]
    tt=' '.join(ml(x) for x in d.xpath('//body//p[not(ancestor::table-wrap)]')).replace('−','–')
    assert '10–60%' in tt and len(vals)==8
    return {'table_min_max_pct':[min(vals),max(vals)],'results_min_max_pct':[10,60],'entries_above_results_max':sum(x>60 for x in vals)}

def image_panel_check(c):
    import cv2 as cv
    import io
    from PIL import Image
    cv.setNumThreads(1)
    def src(path,o=None):
        if o is None:
            return np.asarray(Image.open(path).convert('RGB'))
        with fitz.open(path) as dd:
            return np.asarray(Image.open(io.BytesIO(dd.extract_image(o)['image'])).convert('RGB'))
    def region(a,b):
        x,y,X,Y=b
        return a[y:Y,x:X].copy()
    paper_a=src(c/'WJG-17-3531-g004.jpg')
    paper_b=src(c/'g2011b.pdf',26)
    old_he=src(c/'WJG-17-3531-g002.jpg'); new_he=src(c/'WJG-18-3081-g001.jpg')
    old_hp=src(c/'g2011b.pdf',8);new_hp=src(c/'g2012b.pdf',8)
    blocks={
      'JPG_fig4A':(paper_a,(25,90,690,563)),'JPG_fig4B':(paper_a,(717,90,1377,563)),'JPG_fig4C':(paper_a,(1400,90,2066,563)),
      'PDF_fig4A':(paper_b,(8,18,660,520)),'PDF_fig4B':(paper_b,(676,18,1331,520)),'PDF_fig4C':(paper_b,(1346,18,1997,520)),
      'JPG_2011_fig2':(old_he,(14,14,807,574)),'JPG_2012_fig1A':(new_he,(66,23,532,663)),'JPG_2012_fig1B':(new_he,(616,23,1090,665)),
      'PDF_2011_fig2':(old_hp,(10,10,823,580)),'PDF_2012_fig1A':(new_hp,(10,10,310,387)),'PDF_2012_fig1B':(new_hp,(336,10,631,387))
    }
    ims={k:region(*v) for k,v in blocks.items()}
    old=ims['JPG_fig4C']
    ims['synthetic_C_crop']=cv.resize(old[35:-50,120:-35],None,fx=.76,fy=.76,interpolation=cv.INTER_CUBIC)
    imgray={k:cv.cvtColor(v,cv.COLOR_RGB2GRAY) for k,v in ims.items()}
    sift=cv.SIFT_create(nfeatures=3000,contrastThreshold=.016)
    kd={k:sift.detectAndCompute(v,None) for k,v in imgray.items()}
    matcher=cv.BFMatcher()
    def analyze(k,l):
        a,ad=kd[k];b,bd=kd[l]
        rr=[m for m,n in matcher.knnMatch(ad,bd,k=2) if m.distance<.72*n.distance]
        A=np.float32([a[m.queryIdx].pt for m in rr])
        B=np.float32([b[m.trainIdx].pt for m in rr])
        out={'proposed_ratio_matches':len(rr)}
        if len(rr)<4:
            return out
        cv.setRNGSeed(1502)
        M,F=cv.estimateAffinePartial2D(A,B,ransacReprojThreshold=2.8,maxIters=3000,refineIters=15)
        if M is None:
            return out
        v=F.ravel().astype(bool)
        vbc=B[v]
        # Reject collapsed geometry and triangles confined to a tiny corner.
        scale=float(np.linalg.norm(M[0,:2]))
        hull=cv.convexHull(vbc)
        support=cv.contourArea(hull) if len(hull)>=3 else 0
        out.update({'ransac_inliers':int(v.sum()),'preliminary_scale':round(scale,5),'target_hull_px2':round(support,2)})
        if v.sum()<20 or support<1000 or not .15<scale<3:
            return out
        XY=np.column_stack([A[v],np.ones(v.sum())])
        fit=np.linalg.lstsq(XY,B[v],rcond=None)[0].T
        e=np.linalg.norm(XY@fit.T-B[v],axis=1)
        y,x=imgray[l].shape
        aw=cv.warpAffine(imgray[k],fit,(x,y),flags=cv.INTER_AREA)
        valid=cv.warpAffine(np.ones(imgray[k].shape,dtype=np.uint8),fit,(x,y),flags=cv.INTER_NEAREST)
        mask=cv.erode(valid,np.ones((11,11),np.uint8)).astype(bool)
        bw=imgray[l]
        def corr(p,q): return round(float(np.corrcoef(p.flatten(),q.flatten())[0,1]),6)
        ay,ax=np.where(mask)
        srcx,srcy=blocks.get(k,(None,(0,0,0,0)))[1][:2]
        dstx,dsty=blocks.get(l,(None,(0,0,0,0)))[1][:2]
        grad=lambda p:p.astype(np.float32)-cv.GaussianBlur(p.astype(np.float32),(0,0),3)
        out.update({'fit_scale_xy': [round(float(x),6) for x in np.linalg.norm(fit[:,:2],axis=0)],
                    'rot_deg':round(float(np.degrees(np.arctan2(fit[1,0],fit[0,0]))),5),
                    'fitted_affine_cropped_coordinates':fit.round(6).tolist(),
                    'inlier_RMSE_target_px':round(float(np.sqrt(np.mean(e**2))),4),
                    'compared_overlap_pixels':int(mask.sum()),
                    'target_bbox_original_xyxy_inclusive':[int(ax.min()+dstx),int(ay.min()+dsty),int(ax.max()+dstx),int(ay.max()+dsty)],
                    'pixel_pearson_luminance':corr(aw[mask],bw[mask]),
                    'pixel_pearson_highpass':corr(grad(aw)[mask],grad(bw)[mask])})
        return out
    pairs=[
      ('JPG_fig4A','JPG_fig4B'),('PDF_fig4A','PDF_fig4B'),('JPG_fig4A','JPG_fig4C'),('JPG_fig4B','JPG_fig4C'),
      ('PDF_fig4A','PDF_fig4C'),('PDF_fig4B','PDF_fig4C'),
      ('JPG_fig4C','synthetic_C_crop'),('JPG_2011_fig2','JPG_2012_fig1A'),('PDF_2011_fig2','PDF_2012_fig1A'),
      ('JPG_2011_fig2','JPG_2012_fig1B'),('PDF_2011_fig2','PDF_2012_fig1B')
    ]
    out={a+' to '+b:analyze(a,b) for a,b in pairs}
    assert all(out[q]['ransac_inliers']>=50 and out[q]['pixel_pearson_luminance']>.9 for q in ('JPG_fig4A to JPG_fig4B','PDF_fig4A to PDF_fig4B','JPG_2011_fig2 to JPG_2012_fig1A','PDF_2011_fig2 to PDF_2012_fig1A'))
    return {'crops_original_xyxy_half_open':{k:v[1] for k,v in blocks.items()},'comparisons':out}

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--cache-dir',type=Path,default=Path('cache'))
    ap.add_argument('--offline',action='store_true')
    ap.add_argument('--out',type=Path,default=Path('results.json'))
    args=ap.parse_args();c=fetch(args.cache_dir,args.offline)
    data={'historical':historical(c),'ma2020':ma(c),'xiang2026':x2026(c),'modern_Fisher_positive':w2025(c),'ovarian_table_range':ov2020(c),'images':image_panel_check(c)}
    args.out.write_text(json.dumps(data,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
