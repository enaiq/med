#!/usr/bin/env python3
"""Compare public IRCAD DICOM to LiTS/Task03 NIfTI and derive geometry-only sensitivities."""
from urllib.request import Request,urlopen
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from collections import Counter,defaultdict
from scipy import ndimage
import csv, gzip, io, json, re, struct, zipfile, sys
import numpy as np

D0='https://cloud.ircad.fr/index.php/s/JN3z7EynBiwYyjy/download?path=%2F3Dircadb1.'
M0='https://huggingface.co/datasets/MedOtter/msd-liver/resolve/main/'
CADS='https://huggingface.co/datasets/huggingface/CADS-dataset/resolve/main/0004_lits/images/'
TS={'1.2.840.10008.1.2','1.2.840.10008.1.2.1','1.2.840.10008.1.2.1.99'}
LONG={b'OB',b'OW',b'OF',b'OD',b'OL',b'OV',b'SQ',b'UT',b'UN',b'UR',b'SV',b'UV',b'UC'}

def fetch(url,sig=None):
    for _ in range(3):
        try:
            with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 replication'}),timeout=27) as r:
                b=r.read()
            if sig is not None and not b.startswith(sig):
                raise OSError(f"Unexpected file format: {url}")
            return b,{'url':url,'bytes':len(b),'sha256':sha256(b).hexdigest()}
        except OSError as e: error=e
    raise RuntimeError(url) from error

def field(d,group,tag,vr,implicit=False):
    # All examined fields have fixed primitive value types in these public images.
    k=d.find(struct.pack('<HH',group,tag),132,min(len(d),65536))
    while k!=-1:
        q=d[k+4:k+6]
        if q in vr:
            if q in LONG: n=struct.unpack_from('<I',d,k+8)[0];p=k+12
            else: n=struct.unpack_from('<H',d,k+6)[0];p=k+8
        elif implicit:
            n=struct.unpack_from('<I',d,k+4)[0];p=k+8
        else:
            n=0;p=0
        if n and p+n<=len(d):
            return d[p:p+n]
        k=d.find(struct.pack('<HH',group,tag),k+1,min(len(d),65536))
    return None

def dicom(d,treat_as_mask=False):
    assert d[128:132]==b'DICM'
    ts=field(d,2,16,{b'UI'}).rstrip(b'\0 ').decode()
    assert ts in TS and ts!='1.2.840.10008.1.2.1.99', ts
    imp=ts=='1.2.840.10008.1.2'
    def get(g,e,*vr):return field(d,g,e,set(vr),imp)
    def number(g,e,x=0):
        b=get(g,e,b'US',b'SS')
        return struct.unpack_from('<H',b)[0] if b else x
    def dec(g,e,x=[]):
        b=get(g,e,b'DS',b'IS')
        return [float(a) for a in b.decode().rstrip('\0 ').split('\\')] if b else x
    rr,cc=number(0x28,0x10),number(0x28,0x11)
    bits,stored,sign=number(0x28,0x100),number(0x28,0x101),number(0x28,0x103)
    out=get(0x7fe0,0x10,b'OW',b'OB')
    assert bits in (8,16) and out is not None and len(out)>=rr*cc*(bits//8),(rr,cc,bits)
    a=np.frombuffer(out,dtype='<u'+str(bits//8),count=rr*cc).reshape(rr,cc).astype(np.int32)
    if sign:
        limit=2**(stored if stored else bits)
        a=(a&(limit-1));a=np.where(a>=limit//2,a-limit,a)
    slope=dec(0x28,0x1053,[1.])[0]; intercept=dec(0x28,0x1052,[0.])[0]
    loc=dec(0x20,0x32)
    vals=(a!=0) if treat_as_mask else (a*slope+intercept if slope!=1 or intercept!=0 else a).astype(np.int16)
    return (vals,dec(0x28,0x30),
            loc[2] if len(loc)==3 else dec(0x20,0x1041,[float('nan')])[0],
            dec(0x18,0x50,[float('nan')])[0],dec(0x20,0x13,[float('nan')])[0],slope,intercept)

def splitzip_bytes(b):
    return zipfile.ZipFile(io.BytesIO(b))

def natural(s):
    return tuple(int(x) if x.isdigit() else x for x in re.split(r'(\d+)',s.lower()))

def series(zipb,only_images=False):
    with splitzip_bytes(zipb) as z:
        n=[p for p in z.namelist() if not p.endswith('/') and not p.split('/')[-1].startswith('.')]
        q=defaultdict(list)
        for p in sorted(n,key=natural):
            key=p.rsplit('/',1)[0].split('/')[-1].lower() if '/' in p else 'root'
            if not only_images and not (key=='liver' or 'tumor' in key):continue
            b=z.read(p)
            if b[128:132]!=b'DICM':continue
            item=dicom(b,not only_images)
            q[key].append((p,item))
    out={}
    for k,records in q.items():
        a=[v for _,v in records]
        # Position sorting fixes physical z order; IRCAD source z is axial.
        if all(np.isfinite(v[2]) for v in a) and len({v[2] for v in a})==len(a):
            a=sorted(a,key=lambda v:v[2])
        elif all(np.isfinite(v[4]) for v in a) and len({v[4] for v in a})==len(a):
            a=sorted(a,key=lambda v:v[4])
        if only_images:
            out[k]=a
        else:
            # Mask series represent membership in each individual object.
            out[k]=a
    return out

def nii(b):
    d=gzip.decompress(b)
    le='<' if struct.unpack_from('<i',d,0)[0]==348 else '>'
    assert struct.unpack_from(le+'i',d,0)[0]==348
    dims=struct.unpack_from(le+'8h',d,40)
    assert dims[0] in (3,4) and dims[4] in (0,1)
    typ=struct.unpack_from(le+'h',d,70)[0]
    px=struct.unpack_from(le+'8f',d,76); offset,scale,off=struct.unpack_from(le+'fff',d,108)
    arr=np.frombuffer(d,dtype=le+{2:'u1',4:'i2',8:'i4',16:'f4',64:'f8',256:'i1',512:'u2',768:'u4'}[typ],offset=int(offset),count=int(np.prod(dims[1:4])))
    if scale not in (0.0,1.0) or off:
        arr=arr*(scale or 1.0)+off
    s=struct.unpack_from(le+'hh',d,252)
    return arr.reshape(tuple(reversed(dims[1:4]))),list(px[1:4]),list(s),list(struct.unpack_from(le+'f',d,280))

def sym(a, tr, z, y, x):
    b=a.transpose(0,2,1) if tr else a
    return b[::(-1 if z else 1),::(-1 if y else 1),::(-1 if x else 1)]

def qc_views(A,B):
    # Choose a single orthogonal axis registration from a fixed voxel grid,
    # then check the full volume without interpolation or value fitting.
    idx=(slice(None,None,7),slice(None,None,13),slice(None,None,17))
    candidates=[]
    for tr in (0,1):
        for z in (0,1):
            for y in (0,1):
                for x in (0,1):
                    b=sym(B,tr,z,y,x)
                    if A.shape!=b.shape: continue
                    candidates.append(((tr,z,y,x),float(np.mean(A[idx]==b[idx]))))
    if not candidates:return {'shape_mismatch':True,'a':A.shape,'b':B.shape}
    (tr,z,y,x),value=max(candidates,key=lambda c:c[1]); other=max(v for k,v in candidates if k!=(tr,z,y,x))
    eq=0;junk=0;dn=0.;n=A.size
    view=sym(B,tr,z,y,x)
    for aa,bb in zip(A,view):
        eq+=int(np.count_nonzero(aa==bb))
        dn+=float(np.abs(aa.astype(np.float64)-bb).sum())
    return {'axis_transform_transpose_zflip_yflip_xflip':[tr,z,y,x],'n_voxels':int(n),
            'exactly_equal_HU_voxels':eq,'absolute_voxel_error_average_HU':dn/n,
            'grid_best_exact_fraction':value,'grid_second_fraction':other}

def stack(a):
    return np.stack([v[0] for v in a],axis=0)

def counts_sizes(mask,mm3):
    af=ndimage.generate_binary_structure(3,3)
    if mask.any():
        spans=[np.flatnonzero(mask.any(axis=tuple(a for a in range(3) if a!=k))) for k in range(3)]
        region=mask[tuple(slice(v[0],v[-1]+1) for v in spans)]
    else:
        region=mask[:1,:1,:1]
    cc,n=ndimage.label(region,structure=af)
    vox=np.bincount(cc.ravel())[1:]
    kind=lambda v:np.where(v<5000,0,np.where(v<=20000,1,2))
    uu=kind(vox);aa=kind(vox*mm3)
    d=Counter((int(a),int(b)) for a,b in zip(uu,aa))
    return {'lesion_voxels':int(mask.sum()),'n_components':int(n),
            'small_medium_large_transitions':[[d[i,j] for j in range(3)] for i in range(3)],
            'n_changed':sum(v for (i,j),v in d.items() if i!=j),
            'largest_component_voxels':int(vox.max()) if n else 0}

def run_case(i):
    j=i+27;url=D0+str(i)
    b,h=fetch(url,b'PK')
    with splitzip_bytes(b) as z:
        p=z.read(next(k for k in z.namelist() if k.lower().endswith('patient_dicom.zip')))
        m=z.read(next(k for k in z.namelist() if k.lower().endswith('masks_dicom.zip')))
    inner={'patient_DICOM_zip_sha256':sha256(p).hexdigest(),'masks_DICOM_zip_sha256':sha256(m).hexdigest()}
    q=series(p,True)
    assert len(q)==1, q.keys()
    zz=list(q.values())[0]
    D=stack(zz)
    sp=np.asarray([r[1] for r in zz]); assert sp.shape==(len(zz),2)
    z=np.asarray([r[2] for r in zz]);dz=float(np.median(np.abs(np.diff(z)))) if len(set(z))>1 and np.isfinite(z).all() else float(np.nanmedian([r[3] for r in zz]))
    sp=[float(np.median(sp[:,0])),float(np.median(sp[:,1])),dz]
    del b,p,q,zz
    iz,imap=fetch(CADS+f'LITS_volume-{j}_0000.nii.gz',b'\x1f\x8b')
    nz,nmap=fetch(M0+f'labelsTr/liver_{j}.nii.gz',b'\x1f\x8b')
    X,pix,forms,firstrow=nii(iz);Y,yp,_,_=nii(nz)
    del iz,nz
    f=qc_views(D,X)
    del D,X
    t=f.get('axis_transform_transpose_zflip_yflip_xflip')
    if not t:raise RuntimeError(f)
    Y=sym(Y,*t)
    c=series(m)
    tumors={k:rows for k,rows in c.items() if 'tumor' in k.lower()}
    hs=c.get('liver')
    shape=Y.shape
    L=(Y>0);T=Y==2
    truevox=float(np.prod(sp))
    def mask_union(rows):
        M=np.zeros(shape,dtype=bool)
        for a in rows:
            if len(a)!=shape[0]:raise ValueError((len(a),shape))
            for k,g in enumerate(a):M[k]|=g[0]>0
        return M
    def dice(x,y):
        if x is None or y is None:return None
        z=int(x.sum())+int(y.sum())
        return 2*int(np.count_nonzero(x&y))/z if z else 1.
    # DICOM masks use the stored mask value (not tissue HU).
    DM=mask_union(tumors.values()); DL=mask_union([hs])|DM if hs else None
    # Mask archives may have a different stored axis convention than the CT payload.
    mask_transform=None;best=None
    if DL is not None and L.any() and DL.any():
        candidates=[]
        for tr in (0,1):
            for zf in (0,1):
                for yf in (0,1):
                    for xf in (0,1):
                        perm=(tr,zf,yf,xf)
                        ss=sym(DL,*perm)
                        slopes=(slice(None,None,7),slice(None,None,9),slice(None,None,11))
                        sc=dice(L[slopes],ss[slopes]);candidates.append((sc,perm))
        best,mask_transform=max(candidates)
        DL=sym(DL,*mask_transform);DM=sym(DM,*mask_transform)
    g=counts_sizes(T,truevox)
    return {'IRCADb_public_case_number':i,'MSD_LiTS_public_training_volume_number':j,
            'shape_zyx':list(shape),'ircad_pixel_spacing_row_col_z_mm':sp,
            'cads_lits_image_nifti_spacing_x_y_z_mm':pix,'msd_label_nifti_spacing_x_y_z_mm':yp,
            'nifti_forms':forms,'nifti_first_srow_component':firstrow,
            'true_source_voxel_mm3':truevox,'spacing_recovered_from_slice_position':bool(len(set(z))>1 and np.isfinite(z).all()),
            'raw_image_agreement':f,
            'DICOM_mask_axis_transform_transpose_zflip_yflip_xflip':list(mask_transform) if mask_transform is not None else None,
            'segmentation_tumor_union_Dice':dice(T,DM),'segmentation_liver_and_tumor_foreground_Dice':dice(L,DL),
            'tumor_geometry_sensitivity':g,
            'lits_nonempty_liver_slices':int(np.any(L,axis=(1,2)).sum()),
            'ircad_nonempty_liver_slices':int(np.any(DL,axis=(1,2)).sum()) if DL is not None else None,
            'sources':{'IRCAD_dynamic_outer_zip_snapshot':h,'IRCAD_exact_nested_zips':inner,'CADS_LiTS_image':imap,'MSD_label':nmap}}

def one(i):
    try:return run_case(i)
    except Exception as e:
        return {'case':i,'error_type':type(e).__name__}

if __name__=='__main__':
    keys=[int(a) for a in sys.argv[1:]] if len(sys.argv)>1 else list(range(1,21))
    with ThreadPoolExecutor(2) as executor:
        rows=list(executor.map(one,keys))
    good=[x for x in rows if 'raw_image_agreement' in x]
    transitions=np.sum([x['tumor_geometry_sensitivity']['small_medium_large_transitions'] for x in good],axis=0)
    summary={'compared':len(good),'identical_voxel_volumes':sum(x['raw_image_agreement']['exactly_equal_HU_voxels']==x['raw_image_agreement']['n_voxels'] for x in good),
             'exact_equal_HU_voxels':sum(x['raw_image_agreement']['exactly_equal_HU_voxels'] for x in good),
             'n_HU_voxels':sum(x['raw_image_agreement']['n_voxels'] for x in good),
             'volumes_with_MSD_label_spacing_1_mm_each':sum(x['msd_label_nifti_spacing_x_y_z_mm']==[1,1,1] for x in good),
             'n_tumor_mask_nonempty':sum(x['tumor_geometry_sensitivity']['n_components']>0 for x in good),
             'lesion_component_n':sum(x['tumor_geometry_sensitivity']['n_components'] for x in good),
             'lesion_component_size_bin_transitions_unit_to_physical_mm3':transitions.tolist(),
             'categories_by_number':['small<5cm3','medium5_to_20cm3','large>20cm3'],
             'n_components_changing_bin':sum(x['tumor_geometry_sensitivity']['n_changed'] for x in good),
             'tumor_union_Dice_range_nonempty':[min([x['segmentation_tumor_union_Dice'] for x in good if x['tumor_geometry_sensitivity']['n_components']>0],default=None),max([x['segmentation_tumor_union_Dice'] for x in good if x['tumor_geometry_sensitivity']['n_components']>0],default=None)],
             'liver_foreground_Dice_range':[min([x['segmentation_liver_and_tumor_foreground_Dice'] for x in good if x['segmentation_liver_and_tumor_foreground_Dice'] is not None],default=None),max([x['segmentation_liver_and_tumor_foreground_Dice'] for x in good if x['segmentation_liver_and_tumor_foreground_Dice'] is not None],default=None)],
             'MSD_LiTS_assigned_patients':sorted(x['MSD_LiTS_public_training_volume_number'] for x in good),
             'total_original_source_LiTS_masks_liver_slices':sum(x['lits_nonempty_liver_slices'] for x in good)}
    print(json.dumps({'summary':summary,'source_case_pairs':rows},ensure_ascii=False))
