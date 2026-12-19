#!/usr/bin/env python3
"""Published LGGC-Net Table 2 overlap lower bound; reads the authors' notebook as text only."""
import argparse,collections,concurrent.futures,csv,decimal,hashlib,io,json
from pathlib import Path
from urllib.request import Request,urlopen
I="https://isic-archive.s3.amazonaws.com/challenges/2019/"
HAM="https://raw.githubusercontent.com/kakumarabhishek/Corrected-Skin-Image-Datasets/ac655ac5a5b93264c57d69d6d520778d915bfc89/DermaMNIST/DermaMNIST_Analysis/"
SRC="https://raw.githubusercontent.com/aminur-sarker6232/Skin-Lesion-Analysis-Using-CNNs/94ff81a7d6251ad69d2de672a1dd7e37af0cd4fb/"
FILES={
 'isic19-truth.csv':I+'ISIC_2019_Training_GroundTruth.csv',
 'isic19-test-truth.csv':I+'ISIC_2019_Test_GroundTruth.csv',
 'ham10000-meta.csv':HAM+'HAM10000_metadata.csv',
 'sarker-multi.ipynb':SRC+'Skin%20lesion%20classification%20using%20ISIC2019%20dataset.ipynb',
}
D="https://www.nature.com/articles/s41598-026-48724-8"
TABLE2={
 'AK':(607,130,130,327),'BCC':(2327,497,499,514),'BKL':(1838,392,394,1099),
 'DF':(167,36,36,115),'MEL':(3167,677,678,1113),'NV':(9018,1926,1931,6705),
 'VASC':(177,38,38,142),
}
def fetch(n,src_dir):
 if src_dir:return (Path(src_dir)/n).read_bytes()
 with urlopen(Request(FILES[n],headers={'User-Agent':'Mozilla/5.0'}),timeout=35) as f:return f.read()
def sig(v):return dict(bytes=len(v),sha256=hashlib.sha256(v).hexdigest())
def read(raw):return list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))))
def classmap(r):
 a=[k for k in (*TABLE2,'SCC','UNK') if float(r[k])==1]
 assert len(a)==1, [r['image'],a]
 return a[0]
def min_groups(lesion_ids, k):
 for ix,size in enumerate(sorted(collections.Counter(lesion_ids).values(),reverse=True)):
  if k<=0:return ix
  k-=size
 assert k<=0
 return ix+1 if lesion_ids else 0
def fmtline(cells,c,pat):
 return [i for i,x in enumerate(''.join(cells[c-1]['source']).splitlines(),1) if pat in x]
def main():
 p=argparse.ArgumentParser();p.add_argument('--source-dir',type=Path);a=p.parse_args()
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as e:
  r=dict(zip(FILES,e.map(lambda k:fetch(k,a.source_dir),FILES)))
 t={x['image']:classmap(x) for x in read(r['isic19-truth.csv'])}
 test_ids={x['image'] for x in read(r['isic19-test-truth.csv'])}
 ham={x['image_id']:x for x in read(r['ham10000-meta.csv'])}
 rawmap=collections.defaultdict(collections.Counter)
 by_class=collections.defaultdict(list)
 h_dx={k:sum(1 for x in ham.values() if ('AK' if x["dx"]=="akiec" else x["dx"].upper())==k) for k in TABLE2}
 for k in sorted(set(t)&set(ham)):
  cl=t[k];rawmap[ham[k]['dx']][cl]+=1
  by_class[cl].append(ham[k]['lesion_id'])
 m={};bound_groups_valid=sum(len(set(by_class[k])) for k in TABLE2)==len(set().union(*(set(by_class[k]) for k in TABLE2)))
 assert bound_groups_valid
 for k,(train,valid,internal_test,hext) in TABLE2.items():
  n=sum(v==k for v in t.values()); h=len(by_class[k])
  assert train+valid+internal_test==n and hext==h_dx[k]
  only_train=max(0,train+h-n);trainval=max(0,train+valid+h-n)
  m[k]={'paper_train_val_int_test_ext':(train,valid,internal_test,hext),
        'official_isic19_full_class_size':n,'same_image_ids_under_ISIC19_label':h,
        'min_shared_HAM_evaluation_images_in_LGGC_training':only_train,
        'min_shared_HAM_evaluation_images_in_LGGC_training_or_validation':trainval,
        'min_distinct_HAM_parent_lesions_in_LGGC_training_of_external_image_overlap':min_groups(by_class[k],only_train),
        'min_distinct_HAM_parent_lesions_in_LGGC_training_or_validation_of_external_image_overlap':min_groups(by_class[k],trainval)}
 cols=[len(ham),sum(q['same_image_ids_under_ISIC19_label'] for q in m.values())]
 combined={k:sum(z[k] for z in m.values()) for k in list(m['AK'])[1:]}
 nb=json.loads(r['sarker-multi.ipynb'])['cells']
 output={'published_article':D,'artifact_sources':{k:{'url':FILES[k],**sig(b)} for k,b in r.items()},
         'counts':m,'totals':combined,'full_HAM_size':cols[0],
         'rate_training_overlap_lower_bound_of_full_HAM':combined['min_shared_HAM_evaluation_images_in_LGGC_training']/cols[0],
         'rate_training_or_validation_overlap_lower_bound_of_full_HAM':combined['min_shared_HAM_evaluation_images_in_LGGC_training_or_validation']/cols[0],
         'known_label_crosswalk':rawmap,
         'negative_control_official_ISIC2019_test':{'test_image_count':len(test_ids),'HAM_source_ID_overlap':len(test_ids&set(ham)),
              'ISIC2019_official_train_ID_overlap':len(test_ids&set(t))},
         'public_notebook_miscellaneous_observations':{'cell4_train_directory_lines':fmtline(nb,4,'flow_from_directory'),
            'cell4_fixed_seed_lines':fmtline(nb,4,'seed=42'),
            'cell11_default_ISIC_test_path_line':fmtline(nb,11,'test_path = "/kaggle/input/isic2019-data/'),
            'cell11_commented_HAM_test_path_line':fmtline(nb,11,'#test_path = "/kaggle/input/ham-multiclass/'),
            'cell15_default_ISIC_test_path_line':fmtline(nb,15,'test_path = "/kaggle/input/isic2019-data/'),
            'cell15_commented_HAM_test_path_line':fmtline(nb,15,'#test_path = "/kaggle/input/ham-multiclass/'),
            'n_cells_with_saved_outputs':sum(bool(c.get('outputs',[])) for c in nb)}}
 print(json.dumps(output,ensure_ascii=False,indent=2,sort_keys=True))
if __name__=='__main__':main()
