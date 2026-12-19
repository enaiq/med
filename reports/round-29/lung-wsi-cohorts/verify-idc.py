#!/usr/bin/env python3
"""Audit official IDC v26 WSI denominators and conditional image-split bounds."""
import argparse, hashlib, json, math, sys
from collections import Counter
from contextlib import nullcontext

GROUPS=('cptac_luad','cptac_lscc','tcga_luad','tcga_lusc')
REQUESTED={'cptac_luad':437,'cptac_lscc':419,'tcga_luad':413,'tcga_lusc':405}

def sha(path):
    with open(path,'rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def extrema(capacities, allowed, weights):
    """Exact dynamic programming over patient slice capacities, using chosen count as state."""
    lo=[0.]+[math.inf]*allowed
    hi=[0.]+[-math.inf]*allowed
    seen=0
    for cap in capacities:
        ll=[math.inf]*(allowed+1)
        hh=[-math.inf]*(allowed+1)
        for used in range(min(seen,allowed)+1):
            if not math.isfinite(lo[used]): continue
            for g in range(min(cap,allowed-used)+1):
                k=used+g
                ll[k]=min(ll[k],lo[used]+weights[g])
                hh[k]=max(hh[k],hi[used]+weights[g])
        seen+=cap
        lo,hi=ll,hh
    assert math.isfinite(lo[allowed])
    return lo[allowed],hi[allowed]

def split_bounds(capacities, slides, combined_size, combined_training):
    """Expected fraction among test images, conditional on uniform choice of training slides."""
    c=max(capacities)
    first_nontrain=(combined_size-1)-combined_training
    prob=[1.]
    for x in range(c):
        prob.append(prob[-1]*max(0,first_nontrain-x)/(combined_size-1-x))
    expected=[x*(1-prob[x-1]) if x>=2 else 0. for x in range(c+1)]
    repeat_pat=[float(x>=2) for x in range(c+1)]
    repeat_img=[float(x) if x>=2 else 0. for x in range(c+1)]
    b=extrema(capacities,slides,expected)
    p=extrema(capacities,slides,repeat_pat)
    i=extrema(capacities,slides,repeat_img)
    return {'source_slide_capacity':sum(capacities),'source_patient_keys':len(capacities),
            'reported_required_slides':slides,'candidate_capacity_histogram':dict(sorted(Counter(capacities).items())),
            'max_capacity_any_one_patient':c,'repeat_patients_min_max':[int(x) for x in p],
            'images_from_repeated_patients_min_max':[int(x) for x in i],
            'expected_test_overlap_fraction_min_max':[round(x/slides,9) for x in b],
            'expected_test_overlap_weight_sum_min_max':[round(x,10) for x in b]}

def calculate(db,indexfile):
    G="('cptac_luad','cptac_lscc','tcga_luad','tcga_lusc')"
    location="'"+indexfile.replace("'","''")+"'"
    db.execute(f'CREATE TEMP VIEW source_index AS SELECT * FROM read_parquet({location})')
    db.execute(f"CREATE TEMP TABLE w AS SELECT collection_id, PatientID, StudyInstanceUID, SeriesInstanceUID, SeriesDescription, source_DOI, instanceCount FROM source_index WHERE Modality='SM' AND collection_id IN {G}")
    data={}
    for g in GROUPS:
        n,p,t,s,wsi_sops=db.execute("SELECT count(*),count(DISTINCT PatientID),count(DISTINCT StudyInstanceUID),count(DISTINCT SeriesInstanceUID),sum(instanceCount) FROM w WHERE collection_id=?", [g]).fetchone()
        kinds=db.execute("SELECT SeriesDescription,count(*),count(DISTINCT PatientID) FROM w WHERE collection_id=? GROUP BY 1",[g]).fetchall()
        assert n==s and p==t
        data[g]={'slides_as_derived_SM_series':s,'patients':p,'studies':t,'sop_instance_count_sum':wsi_sops,
                 'classes_of_source_description':{'tumor_explicit' if k=='HE tumor' else 'normal_explicit' if k=='HE normal' else 'he_unspecified':v
                                                   for k,*v in kinds} if g.startswith('cptac') else
                    {'ffpe_dx':[sum(v[0] for k,*v in kinds if k.startswith('FFPE HE') and 'DX' in k),db.execute("SELECT count(DISTINCT PatientID) FROM w WHERE collection_id=? AND SeriesDescription LIKE 'FFPE HE%DX%'",[g]).fetchone()[0]],
                     'frozen_or_other':[sum(v[0] for k,*v in kinds if not (k.startswith('FFPE HE') and 'DX' in k))]},
                 'source_dois':[a[0] for a in db.execute("SELECT DISTINCT source_DOI FROM w WHERE collection_id=? ORDER BY 1",[g]).fetchall()]}
    cross=[]
    for j,a in enumerate(GROUPS):
        for b in GROUPS[j+1:]:
            detail={'a':a,'b':b}
            for field in ('PatientID','StudyInstanceUID','SeriesInstanceUID'):
                n=db.execute(f"SELECT count(*) FROM (SELECT {field} FROM w WHERE collection_id=? INTERSECT SELECT {field} FROM w WHERE collection_id=?)", [a,b]).fetchone()[0]
                detail[field+'_exact_intersection']=n
            cross.append(detail)
    bounds={}
    n=856;m=684
    for name,cond in {'all_inc_normal_and_unspecified':'true','explicit_HE_tumor_only':"SeriesDescription='HE tumor'"}.items():
        groups={}
        for g in GROUPS[:2]:
            c=[x[0] for x in db.execute(f"SELECT COUNT(*) FROM w WHERE collection_id=? AND {cond} GROUP BY PatientID",[g]).fetchall()]
            groups[g]=split_bounds(c,REQUESTED[g],n,m)
        bounds[name]={'by_collection':groups,'combined_expected_test_overlap_fraction_min_max': [
            round(sum(v['expected_test_overlap_weight_sum_min_max'][i] for v in groups.values())/n,9) for i in (0,1)]}
    return {'idc_index_parquet_sha256':sha(indexfile),'modality':'SM','source_collections':data,
            'cross_collections':cross,'article_reported_slide_counts':REQUESTED,
            'cptac_case_multiplier_limits':{'slide_total':n,'any_candidate_whole_slide_patient_keys_ceiling':sum(data[g]['patients'] for g in GROUPS[:2]),'train_if_floor_80_percent':m,
              'conditional_bounds':bounds}}

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--index',help='Path to official IDC v26 idc_index.parquet')
    args=a.parse_args()
    path=args.index
    if not path:
        from idc_index_data import IDC_INDEX_PARQUET_FILEPATH
        path=str(IDC_INDEX_PARQUET_FILEPATH)
    import duckdb
    with duckdb.connect(':memory:') as db:
        print(json.dumps(calculate(db,path),indent=2,sort_keys=True))
if __name__=='__main__': main()
