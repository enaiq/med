#!/usr/bin/env python3
"""Exact registered slide/container vs series check on paired official IDC v26 parquet indices."""
import argparse,hashlib,json
from pathlib import Path
SM_SOURCE='https://idc-index-data-artifacts.storage.googleapis.com/26.0.0/release_artifacts/sm_index.parquet'
SCOPE=('cptac_luad','cptac_lscc','tcga_luad','tcga_lusc')
def verify(db,base_path,micro_path):
    def literal(x):
        return "'"+str(x).replace("'","''")+"'"
    def sha(p):
        with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
    db.execute(f'CREATE TEMP VIEW idx AS SELECT * FROM read_parquet({literal(base_path)})')
    db.execute(f'CREATE TEMP VIEW smx AS SELECT * FROM read_parquet({literal(micro_path)})')
    db.execute("CREATE TEMP TABLE audit AS SELECT i.collection_id,i.PatientID,i.SeriesInstanceUID,s.ContainerIdentifier FROM idx i LEFT JOIN smx s USING(SeriesInstanceUID) WHERE i.Modality='SM' AND i.collection_id IN ('cptac_luad','cptac_lscc','tcga_luad','tcga_lusc')")
    sums={}
    for c in SCOPE:
        row=db.execute('SELECT count(*),count(DISTINCT PatientID),count(DISTINCT SeriesInstanceUID),count(ContainerIdentifier),count(DISTINCT ContainerIdentifier),count(DISTINCT (PatientID,ContainerIdentifier)) FROM audit WHERE collection_id=?',[c]).fetchone()
        mx=db.execute('SELECT max(n) FROM (SELECT count(*) AS n FROM audit WHERE collection_id=? AND ContainerIdentifier IS NOT NULL GROUP BY ContainerIdentifier)',[c]).fetchone()[0]
        assert row[0]==row[2]==row[3]==row[4]==row[5]
        sums[c]=dict(zip(('rows','patients','matched_series','rows_with_container','unique_container_identifiers','unique_patient_and_container'),row))
        sums[c]['max_series_per_container']=mx
    pairs=[]
    for i,c in enumerate(SCOPE):
        for d in SCOPE[i+1:]:
            n=db.execute('SELECT count(*) FROM (SELECT ContainerIdentifier FROM audit WHERE collection_id=? INTERSECT SELECT ContainerIdentifier FROM audit WHERE collection_id=?)',[c,d]).fetchone()[0]
            pairs.append({'a':c,'b':d,'same_container_identifier_n':n})
    return {'idc_index_sha256':sha(base_path),'sm_index_sha256':sha(micro_path),'sm_index_source':SM_SOURCE,
            'source_modality':'SM','counts':sums,'collection_pair_counts':pairs}
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--index',help='Official IDC v26 idc_index.parquet')
    a.add_argument('--sm-index',required=True,help='Official v26 sm_index.parquet from '+SM_SOURCE)
    opt=a.parse_args()
    b=opt.index
    if b is None:
        from idc_index_data import IDC_INDEX_PARQUET_FILEPATH
        b=IDC_INDEX_PARQUET_FILEPATH
    import duckdb
    with duckdb.connect(':memory:') as db:print(json.dumps(verify(db,b,opt.sm_index),indent=2,sort_keys=True))
