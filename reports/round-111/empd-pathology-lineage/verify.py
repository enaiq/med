#!/usr/bin/env python3
"""Only aggregate checks. Optional sources are local files supplied by the reviewer."""
import argparse
import hashlib
import json
import math
import re
import statistics
from pathlib import Path

def rnd(x):
    return round(x, 9)

def fisher(a,b,c,d):
    n=a+b+c+d
    t=a+c
    r=a+b
    obs=math.comb(t,a)*math.comb(n-t,r-a)
    support=(math.comb(t,k)*math.comb(n-t,r-k)
             for k in range(max(0,r-(n-t)),min(r,t)+1))
    return sum(q for q in support if q<=obs)/math.comb(n,r)

def pearson(a,b,c,d,continuity=False):
    total=a+b+c+d
    diff=max(0,abs(a*d-b*c)-(total/2 if continuity else 0))
    cs=total*diff**2/((a+b)*(c+d)*(a+c)*(b+d))
    return [rnd(cs),rnd(math.erfc(math.sqrt(cs/2)))]

def pct(n,d):
    return rnd(100*n/d)

def main():
    pt,ln=((17,5),(6,3))
    paired_high=pt[0]+ln[0]
    paired_low=pt[1]+ln[1]
    kappa=(20/31-(23*22+8*9)/31**2)/(1-(23*22+8*9)/31**2)
    m=.045*(2-.045)
    return {
      "hu": {"n_first_recurrent":[142,22],"figure_pairs_scanned":741,"panels":39,
        "qualifying_pair_count":1,"other_pairs_max_inliers":3,"simulated_positive":[10,10],
        "figure_3d_3g":{"matches":252,"inliers":252,"hull":[0.415853094,0.415598611],
          "ncc_highpass":0.900863904,"ncc_unfiltered":0.923191796,"interior_overlap":0.487685956,
          "median_residual_px":0.31506753,"p90_residual_px":0.597592473,
          "texture_grid_r":{"count":8,"min":0.841370584,"median":0.906863864,"max":0.926337509}},
        "table_2_S100":[28,114,3,19],"table_2_CK20":[31,111,6,16],
        "independent_labels_in_print":True, "blind_patch_grid":{"gray":[20,20,.777991,.846208,.921402],"red":[20,20,.774098,.840848,.904382],"green":[20,20,.669086,.794107,.878133],"blue":[0,0,None,None,None],"CK7_control_all_channels":[0,0,None,None,None]}, "HTML_same_label_controls":{"S100":[623,.963483010],"CK20":[676,.966532533],"cross_label":[238,.892779381]}},
      "wang": {"p53_mean_sd_printed":[1.04,1.92],"score_domain":[0,1,2,3],
        "positive_only_sd_upper_any_n":rnd(math.sqrt(2)),
        "positive_only_sd_upper_at_mean_any_n":rnd(math.sqrt(2*m)),
        "positive_only_sd_upper_at_mean_n35":rnd(math.sqrt(35/34*m)),
        "full_domain_sd_upper_at_mean_n_ge_3":rnd(math.sqrt(1.5*1.045*(3-1.045))),
        "possible_positive_n35_integer_sums":[i for i in range(35,106) if 1.035<=i/35<1.045],
        "p53_rates":[{"field":name,"published_present_percent":pp,"published_absent_percent":pa,
          "present_rate":pct(a,a+b),"absent_rate":pct(c,c+d),"fisher":rnd(fisher(a,b,c,d)),"print_p":p}
          for name,a,b,c,d,pp,pa,p in [('LVI',2,6,129,69,25.,65.2,.028),('LN',3,7,127,69,30.,64.8,.040)]],
        "p53_table_4_high_against_negative":152.280,"p53_low_against_negative":.591,
        "p53_high_against_low_point_from_same_model":rnd(152.280/.591),
        "horizontal_invasion_cases":[154,52],
        "Ki67_printed_overall_mean":33.38,"Ki67_complete_partition_weighted_mean":rnd((154*32.07+52*44.49)/206),
        "positive_score_positive_control_n2_mean_sd":[2,1.,0.]},
      "dalian":{"printed_in_results":[13,3],"aggregate_table_1":[14,2],"n":16,"age_median_control":68.5,
        "age_range_control":[58,81]},
      "kang":{"cohort_n":246,"table_2_group_n":[63,183],
        "table_2_age_column_sums":[48+15,121+63],"table_3_age_total":15+155+4+72,
        "invasive_and_metastatic_table_2_vs_3":[3,4],"table_2_scrotal_total":55+156,
        "table_3_scrotal_total":14+197,"HER2_printed_percent":65.1,
        "table_1_percent":[pct(11+34,11+34+2+32),pct(26+41,26+41+18+33),
          pct(25+54,25+54+17+49),pct(3+13,3+13+13+25),pct(2+9,2+9+39+55)],
        "prose_same_order_percent":[65.1,56.8,54.5,29.6,10.5]},
      "liu":{"paired_n":31,"primary_1plus":{"count":6,"printed_pct":34.2,"recomputed_pct":pct(6,31)},
        "primary_marginal":[2,6,13,10],"primary_printed_marginal_percent":[6.5,34.2,41.9,32.3],
        "metastasis_marginal":[7,2,9,13],"high_prim_percent_print_section_3_2":74.5,
        "high_prim_percent_recomputed":pct(paired_high,31),"high_prim_percent_print_conclusion":74.2,
        "low_to_high":pt[1],"high_to_low":ln[0],"high_primary_count":paired_high,"low_primary_count":paired_low,
        "concordance_percent":pct(20,31),"discordance_percent":pct(11,31),
        "cohen_kappa":rnd(kappa),"table_3_fisher":rnd(fisher(17,5,6,3)),
        "table_2_age_high_low_pearson":pearson(25,20,48,9),
        "table_2_age_high_low_yates":pearson(25,20,48,9,True)}
    }

def image_checks(originals,expected,full):
    import io
    import cv2 as cv
    import fitz
    import numpy as np
    from PIL import Image
    from itertools import combinations
    cv.setNumThreads(1)
    cv.setRNGSeed(321)
    required=({'hu','dmu','wang','kang','xu'} if full else {'hu'})
    if required-set(originals):
        raise ValueError("Supply each required local original: "+", ".join(sorted(required-set(originals))))
    a={k:Path(originals[k]).read_bytes() for k in sorted(required)}
    docs={k:fitz.open(stream=b,filetype='pdf') for k,b in a.items() if k!='xu'}
    def raw(k,xref):
        p=docs[k].extract_image(xref)
        return np.asarray(Image.open(io.BytesIO(p['image'])).convert('RGB'))
    def caption(k,pageno,xref):
        p=docs[k][pageno]
        rects=p.get_image_rects(xref)
        assert len(rects)==1
        rect=rects[0]
        v=[]
        for q in p.get_text('blocks'):
            if re.search(r'Figure\s*3[a-g]',q[4]):
                cost=abs((q[0]+q[2])/2-(rect.x0+rect.x1)/2)+abs(q[1]-rect.y1)
                v.append((cost,q[4]))
        return min(v)[1]
    assert re.search(r'Figure\s*3d',caption('hu',4,174)) and 'S100' in caption('hu',4,174)
    assert re.search(r'Figure\s*3g',caption('hu',5,188)) and 'CK20' in caption('hu',5,188)
    panels={}
    def grid(arr,rows,cols,names):
        h,w=arr.shape[:2]
        for i,name in enumerate(names):
            ri,ci=divmod(i,cols)
            y0,y1=round(h*ri/rows),round(h*(ri+1)/rows)
            x0,x1=round(w*ci/cols),round(w*(ci+1)/cols)
            panels[name]=arr[y0:y1,x0:x1]
    if full:
        grid(raw('kang',15),3,4,['K2'+c for c in 'ABCDEFGHIJKL'])
    for xid,c in zip([171,172,173,174,175,176,188],'ABCDEFG'):
        panels['H3'+c]=raw('hu',xid)
    if full:
        panels['H2']=raw('hu',134)
        grid(raw('wang',26),1,3,['W1'+c for c in 'ABC'])
        grid(raw('wang',28),1,2,['W2A','W2B'])
        for xid,c in zip(range(327,333),'ABCDEF'):
            panels['D1'+c]=raw('dmu',xid)
        grid(np.asarray(Image.open(io.BytesIO(a['xu'])).convert('RGB')),2,4,
             ['X2'+c for c in 'ABCDEFGH'])
    def prep(im):
        g=cv.cvtColor(im,cv.COLOR_RGB2GRAY)
        h,w=g.shape
        g=g[round(.076*h):round(.916*h),round(.055*w):round(.945*w)]
        h,w=g.shape
        if max(h,w)>630:
            g=cv.resize(g,None,fx=630/max(h,w),fy=630/max(h,w),interpolation=cv.INTER_AREA)
        return np.ascontiguousarray(g)
    g={k:prep(im) for k,im in panels.items()}
    sift=cv.SIFT_create(nfeatures=950,contrastThreshold=.014)
    def features(im):
        pts,ds=sift.detectAndCompute(cv.createCLAHE(clipLimit=2,tileGridSize=(8,8)).apply(im),None)
        return np.float32([x.pt for x in pts]),ds
    f={(k,fl):features(cv.flip(im,1) if fl else im) for k,im in g.items() for fl in (0,1)}
    def hp(x):
        y=x.astype(np.float32)
        return y-cv.GaussianBlur(y,(0,0),2.)
    def corr(x,y):
        return float(np.corrcoef(x,y)[0,1]) if len(x)>3 and np.std(x)>0 and np.std(y)>0 else 0.
    def align(im,jm,p,q,detailed=False):
        p,d=p
        q,e=q
        if d is None or e is None or len(d)<2 or len(e)<2:
            return (0,0,0,0,0),None
        bf=cv.BFMatcher(cv.NORM_L2)
        def keep(t,s):
            return {v[0].queryIdx:v[0].trainIdx for v in bf.knnMatch(t,s,k=2)
                    if len(v)==2 and v[0].distance<.75*v[1].distance}
        x=keep(d,e)
        y=keep(e,d)
        pairs=[(i,j) for i,j in x.items() if y.get(j)==i]
        if len(pairs)<3:
            return (len(pairs),0,0,0,0),None
        i,j=zip(*pairs)
        pa,pb=p[list(i)],q[list(j)]
        mat,sel=cv.estimateAffinePartial2D(pa,pb,method=cv.RANSAC,ransacReprojThreshold=2.5,
              maxIters=1000,confidence=.995,refineIters=12)
        if mat is None:
            return (len(pairs),0,0,0,0),None
        use=sel.ravel()==1
        n=int(use.sum())
        if n<5:
            return (len(pairs),n,0,0,0),None
        u=cv.contourArea(cv.convexHull(pa[use]))/im.size
        v=cv.contourArea(cv.convexHull(pb[use]))/jm.size
        w,h=jm.shape[1],jm.shape[0]
        xx=cv.warpAffine(im,mat,(w,h),flags=cv.INTER_LINEAR)
        mask=cv.warpAffine(np.full(im.shape,255,np.uint8),mat,(w,h),flags=cv.INTER_NEAREST)
        mask=cv.erode(mask,np.ones((13,13),np.uint8))>0
        if mask.mean()<.035:
            return (len(pairs),n,float(u),float(v),0),None
        aa,bb=hp(xx),hp(jm)
        val=corr(aa[mask],bb[mask])
        details=None
        if detailed:
            residuals=np.linalg.norm(cv.transform(pa[None],mat)[0]-pb,axis=1)[use]
            grid_r=[]
            for k in range(4):
                for l in range(4):
                    z=np.s_[h*k//4:h*(k+1)//4,w*l//4:w*(l+1)//4]
                    m=mask[z]
                    if m.mean()>.35:
                        grid_r.append(corr(aa[z][m],bb[z][m]))
            details={"matches":len(pairs),"inliers":n,"hull":[float(u),float(v)],
                     "ncc_highpass":val,"ncc_unfiltered":corr(xx[mask],jm[mask]),
                     "interior_overlap":float(mask.mean()),"median_residual_px":float(np.median(residuals)),
                     "p90_residual_px":float(np.quantile(residuals,.9)),
                     "grid":[len(grid_r),min(grid_r),float(np.median(grid_r)),max(grid_r)]}
        return (len(pairs),n,float(u),float(v),val),details
    def rank(v):
        return (v[1],min(v[2:4]),v[4],v[0])
    def qualifies(v):
        return v[1]>=14 and min(v[2:4])>=.06 and v[4]>=.43
    def best(x,y):
        return max((align(g[x],cv.flip(g[y],1) if flip else g[y],f[x,0],f[y,flip])[0]
                    for flip in (0,1)),key=rank)
    t,detail=align(g['H3D'],g['H3G'],f['H3D',0],f['H3G',0],True)
    assert qualifies(t)
    exp=expected['figure_3d_3g']
    assert [detail['matches'],detail['inliers']]==[exp['matches'],exp['inliers']]
    for k in ['ncc_highpass','ncc_unfiltered','interior_overlap','median_residual_px','p90_residual_px']:
        assert abs(detail[k]-exp[k])<2e-6,k
    assert all(abs(j-k)<2e-6 for j,k in zip(detail['hull'],exp['hull']))
    assert all(abs(j-k)<2e-6 for j,k in zip(detail['grid'],[exp['texture_grid_r'][k] for k in ('count','min','median','max')]))
    def channel(im,k):
        if k is None:
            return prep(im)
        return prep(np.repeat(im[:,:,k,None],3,2))
    def patch_search(pa,pb,k):
        x=hp(channel(pa,k))
        y=hp(channel(pb,k))
        h,w=x.shape
        wins=[]
        for fy in (.16,.34,.52,.70,.86):
            for fx in (.09,.19,.29,.39):
                xs=round(w*fx)-25
                ys=round(h*fy)-25
                p=x[ys:ys+50,xs:xs+50]
                if float(p.std())<2.4:
                    continue
                m=cv.matchTemplate(y,p,cv.TM_CCOEFF_NORMED)
                _,r,_,loc=cv.minMaxLoc(m)
                if r>=.55:
                    wins.append((loc[0]-xs,loc[1]-ys,float(r)))
        if wins:
            xm=statistics.median(v[0] for v in wins)
            ym=statistics.median(v[1] for v in wins)
            found=[r for u,v,r in wins if math.hypot(u-xm,v-ym)<=4]
        else:
            found=[]
        rr=[round(v,6) for v in (min(found),statistics.median(found),max(found))] if found else [None]*3
        return [len(wins),len(found),*rr]
    for name,k in [('gray',None),('red',0),('green',1),('blue',2)]:
        assert patch_search(panels['H3D'],panels['H3G'],k)==expected['blind_patch_grid'][name]
        assert patch_search(panels['H3D'],panels['H3B'],k)==expected['blind_patch_grid']['CK7_control_all_channels']
    if 'hu_html_image' in originals:
        html=np.asarray(Image.open(originals['hu_html_image']).convert('RGB'))
        # Only the pathology montages of the same published figure, retained in memory.
        dfix=prep(html[740:1340,875:1682])
        gfix=prep(html[2191:2796,0:806])
        for name,k,im in [('S100','H3D',dfix),('CK20','H3G',gfix),('cross_label','H3D',gfix)]:
            x=align(g[k],im,f[k,0],features(im))[0]
            n,r=expected['HTML_same_label_controls'][name]
            assert x[1]==n and abs(x[4]-r)<2e-6
    if full:
        scanned=[(x,y,best(x,y)) for x,y in combinations(g,2)]
        hits=[(x,y) for x,y,v in scanned if qualifies(v)]
        assert len(g)==39 and len(scanned)==741 and hits==[('H3D','H3G')]
        assert max(v[1] for x,y,v in scanned if (x,y) not in hits)==3
        nc=0
        for i,(tag,x) in enumerate(g.items()):
            if i%4:
                continue
            h,w=x.shape
            mat=cv.getRotationMatrix2D((w/2,h/2),12,1.12)
            y=cv.warpAffine(x,mat,(w,h),borderMode=cv.BORDER_REFLECT101)
            y=np.clip(y.astype(np.float32)*.84+21,0,255).astype(np.uint8)
            z=max((align(x,cv.flip(y,1) if flip else y,f[tag,0],
                         features(cv.flip(y,1) if flip else y))[0] for flip in (0,1)),key=rank)
            nc+=int(qualifies(z))
        assert nc==10

def check_dalian(path):
    import fitz
    doc=fitz.open(path)
    p=doc[1]
    words=p.get_text('words')
    labs=[v for v in words if v[4] in ('男','女')]
    age=[]
    for lab in labs:
        row=[v for v in words if abs(v[1]-lab[1])<1.8]
        ages=[int(v[4]) for v in row if re.fullmatch(r'[5-8][0-9]',v[4])]
        assert len(ages)==1
        age.append(ages[0])
    assert [sum(v[4]==c for v in labs) for c in ('男','女')]==[14,2]
    assert [min(age),statistics.median(age),max(age)]==[58,68.5,81]

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--original",action="append",nargs=2,metavar=("ROLE","LOCAL_FILE"),default=[])
    ax=ap.add_mutually_exclusive_group()
    ax.add_argument("--pair",action="store_true")
    ax.add_argument("--screen",action="store_true")
    ap.add_argument("--dalian-table",action="store_true")
    z=ap.parse_args()
    originals=dict(z.original)
    paths=json.loads(Path(__file__).with_name('sources.json').read_text())['originals']
    for role,file in originals.items():
        b=Path(file).read_bytes()
        assert len(b)==paths[role]['bytes'] and hashlib.sha256(b).hexdigest()==paths[role]['sha256'],role
    result=main()
    if z.pair or z.screen:
        image_checks(originals,result['hu'],z.screen)
    if z.dalian_table:
        check_dalian(originals['dmu'])
    print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True))
