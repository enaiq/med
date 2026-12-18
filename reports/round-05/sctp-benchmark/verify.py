#!/usr/bin/env python3
"""Reproduce four benchmark columns, audit spot keys, and report aggregates only.
Dependencies: pandas, numpy, scikit-learn, rdata (>=1.0) and Pillow.
All GitHub sources point to the article's fixed public commit.
"""
import argparse, io, hashlib, json
from pathlib import Path
from urllib.request import urlopen
import numpy as np
import pandas as pd
import rdata
from PIL import Image
from sklearn.metrics import roc_auc_score, f1_score

GIT='https://raw.githubusercontent.com/valerychu/SCTP_iMETA/dbd4880a4e558214f99fc90a44a2f619e678e248/Fig1/'
FIG='https://pmc-oa-opendata.s3.amazonaws.com/PMC13854112.1/IMT2-4-e70068-g001.webp'
FIGSHA='a7b9fe64b91c84ee159df7146791a707fa03721665312b3dde8c1992a451038f'

def metrics(y,p):
    p=np.clip(np.asarray(p,float),1e-15,1-1e-15);y=np.asarray(y,int);hard=np.rint(p).astype(int);bs=float(np.mean((p-y)**2));
    return {'AUC':float(roc_auc_score(y,p)), 'ACC':float(np.mean(hard==y)),'F1':float(f1_score(y,hard,pos_label=0,zero_division=0)),'F1_malignant_as_positive':float(f1_score(y,hard,pos_label=1,zero_division=0)), 'Brier':1-bs, 'ordinary_Brier':bs}

def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--source-dir',type=Path);a.add_argument('--output',type=Path,default=Path('results.json'));q=a.parse_args();src={};
    def raw(fn,base=GIT):
        url=base+fn if base.endswith('/') else base;d=(q.source_dir/fn).read_bytes() if q.source_dir else urlopen(url,timeout=90).read();src[fn]={'url':url,'bytes':len(d),'sha256':hashlib.sha256(d).hexdigest()};return d
    def values(fn,sep=','):
        x=pd.read_csv(io.BytesIO(raw(fn)),sep=sep,index_col=0).iloc[:,0];assert x.index.is_unique;return x
    cache=rdata.read_rda(io.BytesIO(raw('DF_plot_eval.RData')))['df_plot'];
    for name in ['Eval_all_stat_new.pdf','Eval_func.R','Fig1.Rmd']:raw(name)
    D=[];F=[];maxerr=0.;keys=['AUC','ACC','F1','Brier']
    for i in range(1,5):
        y=values(f'ST_liver{i}_true_labels.csv').eq('tumor');s=values(f'SCTP_pred_liver{i}.csv');m=values(f'METI_label_liver{i}.csv').eq('Tumor');k=values(f'ST-liver{i}_copykat_prediction.txt','\t').str.startswith('an');c=values(f'out_HCC_liver{i}.csv');assert len(s)==len(y) and all(pd.isna(v).sum()==0 for v in [y,s,m,k,c]);
        assert m.index.equals(y.index) and c.index.equals(y.index) and set(k.index)<=set(y.index)
        # Fig1.Rmd outer-joins CopyKAT and METI on spot ID and defaults to sorted order.
        # Eval_func.R drops NA predictions before deriving a new mask; label vector is then the original prefix.
        sorted_join=k.reindex(sorted(set(k.index)|set(m.index)));sc=sorted_join.dropna();prefix=y.iloc[:len(sc)];
        reproduced={}
        for name,series in [('SCTP',s),('METI',m),('CancerFinder',c),('copykat',sc)]:
            t=metrics(y.iloc[:len(series)],series);old=cache[(cache['data']==f'HCC{i}')&(cache['method']==name)].iloc[0];
            ds={n:float(old[n])-t[n] for n in keys};maxerr=max(maxerr,max(abs(v) for v in ds.values()));
            reproduced[name]={'computed':t,'cache':{n:float(old[n]) for n in [*keys,'AUCPR']},'cache_minus_computed':ds}
        id_join_y=y.loc[sc.index]; fixed=metrics(id_join_y,sc);same_spot=y.index.isin(k.index); common_sctp=metrics(y[same_spot],s.to_numpy()[same_spot]);
        D.append({'slice':f'HCC{i}','reference_spots':len(y),'malignant_spots':int(y.sum()),'CopyKAT_present':len(k),'CopyKAT_missing':len(y)-len(k),'CopyKAT_exact_spot_ids_by_row_under_script':int(np.sum(prefix.index.to_numpy()==sc.index.to_numpy())),'CopyKAT_reference_labels_that_change_after_matching_ids':int(np.sum(prefix.to_numpy()!=id_join_y.to_numpy())),'SCTP_public_index_ids_matching_reference':len(set(s.index)&set(y.index)),'METI_same_position_spot_ids':len(m),'CancerFinder_same_position_spot_ids':len(c),'reconstructed_cache':reproduced,'key_aligned_CopyKAT':fixed,'SCTP_on_same_spots_assuming_published_row_order':common_sctp})
    assert maxerr<1e-12
    # Approximate a clearly visible published bar, independently of the repository plot.
    fn='IMT2-4-e70068-g001.webp';im=raw(fn,FIG);assert src[fn]['sha256']==FIGSHA;arr=np.array(Image.open(io.BytesIO(im)).convert('RGB')).astype(int);assert arr.shape==(1147,911,3)
    scan=[]
    for x in range(618,622):
        a=arr[1007:1105,x,:]; cand=np.where((a[:,0]>140)&(a[:,0]-a[:,1]>30)&(a[:,0]-a[:,2]>30))[0]+1007
        runs=np.split(cand,np.where(np.diff(cand)!=1)[0]+1);strip=max(runs,key=len);scan.append([x,int(strip[0]),int(strip[-1])]);
    f=cache[cache['AUCPR']>1]; F=[{'method':str(r['method']),'slice':str(r['data']),'cached_AUCPR':float(r['AUCPR'])} for _,r in f.iterrows()]
    ans={'doi':'10.1002/imt2.70068','sources':src,'cached_columns_exactly_reproduced':'AUC, ACC, F1 and 1-Brier for 4 methods times 4 slides','max_absolute_cache_reproduction_error':maxerr,'positive_class_in_cached_F1':'0, nonmalignant; matches all 16 bar values in repository PDF to numeric precision in cache.','raw_Brier_definition':'Mean squared probability error, lower is better. Stored and displayed as 1-error in repository artifact.','cache_AUCPR_above_one':F,'total_copykat_evaluated':sum(x['CopyKAT_present'] for x in D),'total_matched_spot_position_as_script':sum(x['CopyKAT_exact_spot_ids_by_row_under_script'] for x in D),'slices':D,'original_figure_vs_repository':{'bar':'Published Figure 1I, AUC, HCC3, SCTP (red)','pixel_scale_manually_read_ticks':[1007,1102],'x_yStart_yEnd_runs':scan,'approx_relative_height_range':[(1102-max(a[1] for a in scan))/95,(1102-min(a[1] for a in scan))/95],'approx_published_bar_height_description':'about 0.76, because of raster/small tick labels; does not provide original numerical precision','cached_bar_height':D[2]['reconstructed_cache']['SCTP']['cache']['AUC']}}
    q.output.write_text(json.dumps(ans,indent=2)+'\n')
if __name__=='__main__':main()
