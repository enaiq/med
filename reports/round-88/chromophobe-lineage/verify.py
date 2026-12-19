#!/usr/bin/env python3
"""Original-journal and public aggregate-array audit. No patient- or array-wise output."""
import argparse, collections, csv, gzip, hashlib, io, json, math, re, subprocess
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
import cv2
import fitz
import numpy as np
from PIL import Image, ImageOps, ImageEnhance

def sha(b):
    return hashlib.sha256(b).hexdigest()

def tx(xml):
    return ' '.join(' '.join(xml.itertext()).split()) if xml is not None else ''

def get(p,n):
    return ET.parse(p/(n+'.xml')).getroot()

def contains(s,*keys):
    for k in keys:
        assert k in s,k

def page(p,n,i):
    with fitz.open(p/(n+'.pdf')) as d:
        return ' '.join(d[i-1].get_text().split())

def rows(d,n):
    return [[tx(e) for e in tr if e.tag in ('td','th')] for tr in d.findall('.//table-wrap[@id="'+n+'"]//tr')]

def segment(t,name):
    j=next(i for i,x in enumerate(t) if x[0]==name)+1
    return t[j:]

def raw_photo(p,name,xref):
    with fitz.open(p/(name+'.pdf')) as d:
        r=d.extract_image(xref)
        assert r
        return Image.open(io.BytesIO(r['image'])).convert('RGB')

def z_test(a,c,n=20,m=25):
    b,d,N,s=n-a,m-c,n+m,a+c
    chi=N*(a*d-b*c)**2/(n*m*s*(N-s))
    def f(z):
        return math.comb(n,z)*math.comb(m,s-z)/math.comb(N,s)
    return {'Pearson_chisq':round(chi,9),'Pearson_p':round(math.erfc(math.sqrt(chi/2)),10),
            'fisher_two_sided_p':round(sum(f(z) for z in range(max(0,s-m),min(n,s)+1) if f(z)<=f(a)+1e-14),10),
            'smallest_expected_cell':round(min(n,m)*min(s,N-s)/N,6)}

def tianjin(p):
    km=str.maketrans('棸棻棽棾棿椀椂椃椄椆棷暎棳','0123456789/。；')
    def native(pg,left=False):
        return subprocess.check_output(['pdftotext','-f',str(pg),'-l',str(pg),'-layout',*(['-x','0','-y','0','-W','300','-H','850'] if left else []),str(p/'cn16.pdf'),'-']).decode().translate(km)
    s1=re.sub(r'\s+','',native(1))
    s3=re.sub(r'\s+','',native(3,True))
    contains(s1,'2例术后1年出现转移灶后死亡')
    contains(s3,'1例于术后15个月复发死亡','1例合并肾错构瘤；于术后1年死亡')
    lines=[]
    for l in native(3).splitlines():
        z=re.findall(r'(\d+/\d+)',l)
        if len(z)==8:
            lines.append([list(map(int,v.split('/'))) for v in z])
    assert len(lines)==2,lines
    assert all(sum(j)==20 for j in lines[0]) and all(sum(j)==25 for j in lines[1])
    labels=['EMA','Vimentin','CD10','CK7','CD117','Claudin-7','stellate_scar','necrosis_calcification']
    tests={k:{'RO_pos_neg':a,'chRCC_pos_neg':v,**z_test(a[0],v[0])} for k,a,v in zip(labels,*lines)}
    return {'n_chRCC_RO':[25,20],'abstract_deaths_described_after_metastasis':2,
            'main_text_deaths_reported_with_recurrence_and_with_separate_comorbidity':[1,1],
            'table1':tests}

def xie(p):
    d=get(p,'zhang17'); u=tx(d.find('./body')); v=rows(d,'T1')
    contains(u,'presence of frank anaplasia or sarcomatoid change','close correlation with chromophobe tumor grade by definition')
    contains(page(p,'zhang17',2),'presence of frank anaplasia or sarcomatoid')
    contains(page(p,'zhang17',3),'13 (6)','149 (71)','60 (39)')
    contains(page(p,'zhang17',4),'5.56 (1.54-20.01)','0.009')
    a=segment(v,'Grade')[:3]
    b=segment(v,'Sarcomatoid differentiation')[:2]
    counts=lambda x:[int(re.match(r'\d+',z).group()) for z in x[1:]]
    grade=[counts(z) for z in a]
    sarc=[counts(z) for z in b]
    assert grade[-1]==sarc[1] and [sum(z) for z in zip(*grade[:2])]==sarc[0],(grade,sarc)
    p0=(p/'zhang17.pdf').read_bytes(); p1=(p/'zhang17-pub.pdf').read_bytes()
    assert p0==p1
    g=sarc[1][0]; n=sum(z[0] for z in grade)
    return {'n':n,'group_summary_columns':['n','local_recurrence','distant_metastasis','disease_events'],
            'grades_1_2_3':grade,'sarc_absent_present':sarc,
            'grade3_without_sarc_possible_count_under_printed_rule':grade[-1][0]-g,
            'binary_grade3_vs_lower_and_sarc_adjusted_HR_CI_P_under_same_model':[5.56,[1.54,20.01],.009],
            'table1_symptoms_yes_count_pct_printed_and_recomputed':[60,39,round(6000/n,4)],
            'publisher_pdf_and_NLM_file_sha256':sha(p0),'native_grade_KM_xref':17}

def ocr_axes(p,k,xx,y0,y1):
    im=raw_photo(p,'cftr',k)
    parts=[]
    for x in xx:
        c=im.crop((x-8,y0,x+8,y1)).rotate(-90,expand=True).convert('L')
        parts.append(c.resize((c.width*4,c.height*4),Image.Resampling.LANCZOS))
    canvas=Image.new('L',(parts[0].width+58,(parts[0].height+8)*len(parts)+32),255)
    for i,a in enumerate(parts):canvas.paste(a,(28,16+i*(a.height+8)))
    f=io.BytesIO();canvas.save(f,'PNG')
    o=subprocess.run(['tesseract','stdin','stdout','-l','eng','--psm','6','-c','tessedit_char_whitelist=GSM0123456789'],
                     input=f.getvalue(),stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
    val=re.findall(r'GSM\d+',o.stdout.decode())
    assert len(val)==7 and len(set(val))==7,(k,o.stdout)
    return val,{'pdf_page':3,'image_xref':k,'image_wh':list(im.size),'image_sha256_RGB':sha(im.tobytes()),
                'axes_labels_ocr_count':len(val)}

def samples(p,f,probes=()):
    dat={}; values={}; nr=0; active=False
    with gzip.open(p/(f+'.matrix'),'rt') as g:
        for l in g:
            if l.startswith('!series_matrix_table_end'):break
            if l.startswith('!series_matrix_table_begin'):active=True;continue
            if not active:
                if l.startswith(('!Sample_title','!Sample_geo_accession','!Sample_platform_id','!Sample_source_name_ch1',
                                 '!Sample_characteristics_ch1','!Sample_supplementary_file','!Sample_data_processing')):
                    k,*v=next(csv.reader([l],delimiter='\t'));dat.setdefault(k,v)
            elif not l.startswith('"ID_REF"'):
                nr+=1
                k=l.split('\t',1)[0].strip('"')
                if k in probes:values[k]=[float(a) for a in l.rstrip().split('\t')[1:]]
    return dat,values,nr

def basic_counts(M,mode):
    t=M['!Sample_title']; s=M['!Sample_source_name_ch1']; c=M['!Sample_characteristics_ch1']
    out=collections.Counter()
    for a,b,k in zip(t,s,c):
        t0=a.lower(); b0=b.lower()
        if 'chromophobe' in t0 or 'chromophobe' in b0: z='chRCC_pool' if 'pooled' in t0 else 'chRCC'
        elif 'oncocytoma' in t0 or 'oncocytoma' in b0: z='RO'
        elif 'fetal normal kidney' in t0 or ('normal' in t0 and 'fetus' in t0):z='fetal_normal'
        elif 'normal' in t0 and 'adult' in t0:z='adult_pool' if ('pooled' in t0 or 'pooled' in k.lower()) else 'adult_normal'
        elif 'normal kidney' in t0 or 'normal kidney' in b0 or 'normal human kidney' in b0:z='other_normal'
        else:z='other'
        out[z]+=1
    return dict(sorted(out.items()))

def array_evidence(p):
    d=get(p,'cftr'); orig=get(p,'yusenko09')
    contains(tx(d.find('./body')),'32 matched normal tissues','1 in GSE6280','3 in GSE11151')
    contains(tx(orig.find('./body')),'four chromophobe RCCs and three ROs','pooled normal adult kidney samples')
    A,afig=ocr_axes(p,85,[74,112,144,179,214,250,286],386,454)
    B,bfig=ocr_axes(p,84,[67,106,145,183,220,258,297],390,460)
    f=['GSE6280-GPL96','GSE11151','GSE15641','GSE12090','GSE19982','GSE8271-GPL4866']
    probes=[]
    with gzip.open(p/'GPL96.annot.gz','rt') as h:
        for l in h:
            c=l.rstrip('\n').split('\t')
            if len(c)>2 and c[2]=='CFTR':
                probes.append(c[0])
    assert len(probes)==4,probes
    all_data={}
    for x in f:
        M,V,n=samples(p,x,probes if x==f[0] else ())
        all_data[x]=(M,V,n)
    A0,V,_=all_data[f[0]]; B0,_,_=all_data[f[1]]
    Aidx=[A0['!Sample_geo_accession'].index(z) for z in A]
    Bidx=[B0['!Sample_geo_accession'].index(z) for z in B]
    subset=lambda m,idx:{k:[r[i] for i in idx] for k,r in m.items()}
    AM,BM=subset(A0,Aidx),subset(B0,Bidx)
    AC,BC=basic_counts(AM,'A'),basic_counts(BM,'B')
    assert AC=={'adult_pool':2,'chRCC_pool':1,'fetal_normal':4} and BC=={'adult_normal':3,'chRCC':4},(AC,BC)
    fet=[int(re.search(r'(\d+) weeks',t).group(1)) for t in AM['!Sample_title'] if 'fetus' in t]
    alias=collections.Counter(t.rsplit('_',1)[-1] for t in BM['!Sample_title'] if 'adult normal' in t)
    assert sorted(alias.values())==[1,2]
    G={x:{'deposited_arrays':len(a['!Sample_geo_accession']),'matrix_data_rows':n,'groups':basic_counts(a,x)} for x,(a,v,n) in all_data.items()}
    lut=AM['!Sample_title']
    ci=next(i for i,a in enumerate(lut) if 'Chromophobe' in a)
    ai=[i for i,a in enumerate(lut) if 'Normal' in a and 'adult' in a.lower()]
    ni=[i for i,a in enumerate(lut) if 'Normal' in a]
    ratios={}
    for k in probes:
        mm=[V[k][i] for i in Aidx]
        ratios[k]={'tumor_pool_to_mean_all_6_controls':round(mm[ci]*len(ni)/sum(mm[i] for i in ni),6),
                   'tumor_pool_to_mean_2_adult_arrays':round(mm[ci]*len(ai)/sum(mm[i] for i in ai),6)}
    return {'GEO':G,'figure2A':{**afig,'plotted_groups':AC,'fetal_gestation_weeks':sorted(fet),
               'biological_tumors_in_one_pool_as_reported_by_original_depositors':4},
            'figure2B':{**bfig,'plotted_groups':BC,'normal_source_alias_multiplicities':sorted(alias.values(),reverse=True)},
            'matrix_counterfactual_CFTR_probe_ratio_only':ratios}

def cox(p):
    r=get(p,'jinan20')
    a=rows(r,'tab1')
    out={}
    for k in ('Stage','T','M','N'):
        label,uu,uci,up,h,ci,pp=next(z for z in a if z[0]==k)
        lo,hi=map(float,ci.replace('−','–').split('–'))
        a0=float(h)
        w=math.erfc(abs(math.log(a0))*1.96/(math.sqrt(2)*math.log(hi/lo)/2))
        out[k]={'adjusted_HR_CI':[a0,lo,hi],'printed_P':float(pp.split()[0]),'log_CI_geometric_center':round(math.sqrt(lo*hi),8),'Wald_P_implied_by_printed_HR_CI':round(w,8)}
    return out

def patches(p):
    design={
        ('cn16',20):([0,146,292],[0,117,235]),
        ('cn16',27):([0,146,292],[0,114]),
        ('korea17',66):([0,566,1133,1700],[0,497]),
        ('korea17',67):([0,566,1133,1700],[0,597]),
        ('korea17',84):([0,566,1133,1700],[0,516]),
        ('korea17',85):([0,566,1132,1698],[0,546]),
        ('korea17',86):([0,566,1133,1700],[0,558]),
    }
    sel={}
    for (name,ref),(X,Y) in design.items():
        v=raw_photo(p,name,ref)
        for j,(y,u) in enumerate(zip(Y,Y[1:])):
            for i,(x,t) in enumerate(zip(X,X[1:])):
                sel[(name,ref,j,i)]=v.crop((x+int((t-x)*.09),y+int((u-y)*.13),t-int((t-x)*.09),u-int((u-y)*.17)))
    org=next(iter(sel.values()))
    control=ImageEnhance.Brightness(org.crop((9,8,org.width-5,org.height-7)).rotate(-9,expand=True,resample=Image.Resampling.BICUBIC)).enhance(.82)
    sel[('control',0,0,0)]=control
    feature={}
    for k,v in sel.items():
        a=np.asarray(v.convert('L')); h,w=a.shape
        a=cv2.resize(a,(round(w*210/min(h,w)),round(h*210/min(h,w))),interpolation=cv2.INTER_CUBIC)
        a=cv2.createCLAHE(2.,(8,8)).apply(a)
        feature[k]=cv2.SIFT_create(nfeatures=420).detectAndCompute(a,None)
    def same(a,b):
        A,x=feature[a];B,y=feature[b]
        if x is None or y is None or min(len(x),len(y))<3:return 0
        match=cv2.BFMatcher(cv2.NORM_L2)
        good={(m.queryIdx,m.trainIdx) for m,n in match.knnMatch(x,y,k=2) if m.distance<.72*n.distance}
        back={(m.trainIdx,m.queryIdx) for m,n in match.knnMatch(y,x,k=2) if m.distance<.72*n.distance}
        pairs=sorted(good&back)
        if len(pairs)<3:return 0
        U=np.float32([A[i].pt for i,j in pairs]); V=np.float32([B[j].pt for i,j in pairs]);cv2.setRNGSeed(888)
        M,s=cv2.estimateAffinePartial2D(U,V,method=cv2.RANSAC,ransacReprojThreshold=2.5,maxIters=2000)
        return int(s.sum()) if M is not None else 0
    items=list(sel)
    pairs=[(a,b,same(a,b)) for a,b in combinations(items[:-1],2)]
    return {'fields':len(items)-1,'pairs':len(pairs),'threshold':12,'max_pair_inliers':max(x[-1] for x in pairs),
        'pairs_reaching_threshold':[[list(a),list(b),s] for a,b,s in pairs if s>=12],
        'crop_rotate_intensity_positive_inliers':same(items[0],items[-1])}

def raw_equal(p,cel,offline):
    names=['GSE8271-GPL4866','GSE19982','GSE12090','GSE11024']
    records=[]
    for f in names:
        m={}
        with gzip.open(p/(f+'.matrix'),'rt') as h:
            for l in h:
                if l.startswith('!series_matrix_table_begin'):break
                if l.startswith(('!Sample_geo_accession','!Sample_supplementary_file','!Sample_title','!Sample_source_name_ch1')):
                    k,*v=next(csv.reader([l],delimiter='\t'));m.setdefault(k,v)
        for i,t,u,source in zip(m['!Sample_geo_accession'],m['!Sample_title'],m['!Sample_supplementary_file'],m['!Sample_source_name_ch1']):
            if f=='GSE11024' and not re.match(r'(CHR|ON)_KIDNEY_',t):continue
            label='chRCC' if ('chromophobe' in (t+' '+source).lower() or t.startswith('CHR_KIDNEY_')) else 'RO'
            assert 'oncocytoma' in (t+' '+source).lower() or label=='chRCC' or t.startswith('ON_KIDNEY_')
            records.append((f,i,u.replace('ftp://','https://',1),label))
    def one(a):
        f,i,u,g=a
        q=cel/(i+'.CEL.gz')
        if q.exists():b=gzip.decompress(q.read_bytes())
        elif offline:raise FileNotFoundError(q)
        else:
            with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=60) as h:
                z=h.read()
            b=gzip.decompress(z)
            q.write_bytes(z)
        return f,i,g,sha(b),len(b)
    cel.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=8) as T:
        obs=list(T.map(one,records))
    D={}; A={}
    for f in names:
        rr=[r for r in obs if r[0]==f]
        assert len({r[1] for r in rr})==len(rr)
        dd=collections.defaultdict(list)
        for z in rr:dd[z[3]].append((z[1],z[2]))
        D[f]=dd
        A[f]={'arrays':len(rr),'unique_CEL':len(dd),'group_counts':dict(collections.Counter(z[2] for z in rr)),
              'inventory_hash_sorted_decompressed_sha256':sha(('\n'.join(sorted(r[3] for r in rr))+'\n').encode())}
    overlaps={}
    for a,b in combinations(names,2):
        dh=set(D[a])&set(D[b])
        groups=collections.Counter(D[a][x][0][1] for x in dh)
        overlaps[a+' | '+b]={'identical_original_CELs':len(dh),'paired_labels':dict(groups),
            'same_GSM':len({v[0] for rr in D[a].values() for v in rr}&{v[0] for rr in D[b].values() for v in rr}),
            'mixed_labels':sum(D[a][x][0][1]!=D[b][x][0][1] for x in dh)}
    combined={}
    for lab,subset in [('Jinan3',names[:3]),('COGS3_subset',names[:2]+names[3:])]:
        pat=[r for r in obs if r[0] in subset]
        g={r[3]:r[2] for r in pat}
        combined[lab]={'retrieved_arrays':len(pat),'unique_blobs':len(g),
                'group_arrays':dict(collections.Counter(r[2] for r in pat)),
                'unique_group_blobs':dict(collections.Counter(g.values()))}
    assert combined['Jinan3']['unique_blobs']==48 and A[names[0]]['arrays']==20
    assert combined['COGS3_subset']['unique_blobs']==30 and combined['COGS3_subset']['retrieved_arrays']==63
    r=get(p,'cogs22'); t=tx(r.find('./body'))
    contains(t,'106 arrays','53','36')
    bounds={'discovery_cols_original':106,'known_min_repeated_cols':33,'distinct_CELs_upper_bound_all_discovery_rows':73,
            'discovery_original_chRCC_RO':[53,36],'discovery_upper_bound_unique_chRCC_RO_after_known_shared_rows':[37,19]}
    combined['COGS_full_discovery_count_upper_bound']=bounds
    return {'per_dataset':A,'overlap':overlaps,'counts_by_downstream_input':combined,
            'total_raw_decompressed_input_bytes':sum(r[-1] for r in obs),
            'ordered_inventory_sha256_all_sources':sha(('\n'.join(sorted(v[3] for v in obs))+'\n').encode())}

def get_files(p,offline):
    p.mkdir(parents=True,exist_ok=True)
    for obj in json.loads(Path(__file__).with_name('sources.json').read_text())['sources']:
        dest=p/obj['file']
        if not dest.exists():
            if offline: raise FileNotFoundError(dest)
            with urlopen(Request(obj['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=55) as h:
                v=h.read()
            if sha(v)!=obj['sha256']: raise RuntimeError('Changed version: '+str(dest))
            dest.write_bytes(v)
        assert sha(dest.read_bytes())==obj['sha256'],dest

def main():
    ag=argparse.ArgumentParser(description=__doc__)
    ag.add_argument('--cache',type=Path,default=Path('cache'))
    ag.add_argument('--out',type=Path,default=Path('recomputed.json'))
    ag.add_argument('--offline',action='store_true')
    ag.add_argument('--cel-dir',type=Path,default=Path('raw-cel'))
    a=ag.parse_args(); p=a.cache;get_files(p,a.offline);cv2.setNumThreads(1)
    result={'tianjin_45':tianjin(p),'PLA_Xie_209':xie(p),'Hangzhou_CFTR_and_GEO':array_evidence(p),
            'Jinan_adjusted_Cox_check':cox(p),'raw_CEL_provenance':raw_equal(p,a.cel_dir,a.offline),'limited_histology_geometry':patches(p)}
    a.out.write_text(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':main()
