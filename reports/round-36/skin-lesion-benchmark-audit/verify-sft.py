#!/usr/bin/env python3
"""Recompute Bai et al. SFTNet tables and public DermaMNIST/ISIC lineage. Output aggregation only."""
import argparse,collections,concurrent.futures,csv,hashlib,io,json,math
from pathlib import Path
from urllib.request import Request,urlopen

JOURNAL="https://castjournals.cast.org.cn/joweb/wxdtxjs/CN/"
REV="ac655ac5a5b93264c57d69d6d520778d915bfc89"
DERMA=f"https://raw.githubusercontent.com/kakumarabhishek/Corrected-Skin-Image-Datasets/{REV}/DermaMNIST/DermaMNIST_Analysis/"
ISIC="https://isic-archive.s3.amazonaws.com/challenges/2019/"
SOURCES={
 "sft-source.pdf":JOURNAL+"PDF/1251893510224425537",
 "derma-original-meta.csv":DERMA+"CSV_files/combined_metadata_original.csv",
 "derma-corrected-meta.csv":DERMA+"CSV_files/combined_metadata_corrected.csv",
 "derma-split.csv":DERMA+"dermamnist_split_info.csv",
 "derma-original-source.npz":DERMA+"NPZ_files/dermamnist_original.npz",
 "isic19-truth.csv":ISIC+"ISIC_2019_Training_GroundTruth.csv",
 "isic19-test-truth.csv":ISIC+"ISIC_2019_Test_GroundTruth.csv",
}
KNOWN_PDF="4deed11d559e19e2100eff0f666ec4435425ea3514f64458b7547d02017cdd98"
KNOWN_FIG="949e21355d7676db094385f64ed9640fa9d098c183b14a8fed10b11dcc4434dd"
CLASSES=("akiec","bcc","bkl","df","mel","nv","vasc")
FIG_ROWS=(
 (44,7,5,0,1,9,0),
 (1,75,6,0,4,16,1),
 (6,3,129,0,11,71,0),
 (2,2,0,10,0,9,0),
 (2,2,15,1,114,88,1),
 (1,6,6,0,13,1315,0),
 (0,1,2,0,2,3,21),
)
TABLE_2=[
 ("ResNet18",1444,28,561,.7241,.7202,.8373,.0209),
 ("ResNet34",1493,28,512,.7482,.7446,.8536,.0205),
 ("ResNet50",1341,0,664,.6688,.6688,.8016,.0275),
 ("WTCB-R18",1495,19,510,.7480,.7456,.8540,.0190),
 ("WTCB-R34",1506,29,499,.7547,.7511,.8580,.0200),
 ("WTCB-R50",1341,0,664,.6688,.6688,.8020,.0210),
 ("SFTNet-R18",1651,36,354,.8266,.8234,.9032,.0517),
 ("SFTNet-R34",1708,44,297,.8551,.8519,.9200,.0212),
 ("SFTNet-R50",1683,47,322,.8431,.8394,.9127,.0199),
 ("SFTNet-R101",1617,42,388,.8105,.8065,.8929,.0211),
]
def sig(b):return {'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def load(n,root):
 if root:return Path(root,n).read_bytes()
 with urlopen(Request(SOURCES[n],headers={'User-Agent':'Mozilla/5.0'}),timeout=38) as f:
  return f.read()
def data(b):return list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
def almost(a,b,d):return abs(a-b)<.5*10**(-d)+1e-14
def avg(xs):return sum(xs)/len(xs)
def table2():
 n=2005;out=[]
 for g,tp,tn,fp,a,p,f,ap in TABLE_2:
  acc=(tp+tn)/(tp+tn+fp)
  F=2*tp/(2*tp+fp)
  out.append({"model":g,"paper_count_fields":{"TP":tp,"TN":tn,"FP":fp},
              "paper_metrics":{"accuracy":a,"precision":p,"F1":f,"AP":ap},
              "internal_sums":{"TP_plus_FP":tp+fp,"TP_plus_TN_plus_FP":tp+tn+fp},
              "reconstructed":{"accuracy_if_FN_0":acc,"precision":tp/(tp+fp),"F1_if_FN_0":F,
               "strict_single_label_correct_count_over_2005_if_TP_is_diagonal_count":tp/n,
               "FN_values_compatible_with_displayed_accuracy_4d":[k for k in range(n+1)
                                 if almost((tp+tn)/(tp+tn+fp+k),a,4)],
               "FN_values_compatible_with_displayed_F1_4d":[k for k in range(n+1)
                                 if almost(2*tp/(2*tp+fp+k),f,4)]}})
 return {'rows':out,'n_matches_to_4d':{k:sum(almost(x['paper_metrics'][k],x['reconstructed'][a],4) for x in out)
                         for k,a in [('accuracy','accuracy_if_FN_0'),('precision','precision'),('F1','F1_if_FN_0')]}}
def fig11():
 nrow=[sum(r) for r in FIG_ROWS];ncol=list(map(sum,zip(*FIG_ROWS)))
 correct=[r[i] for i,r in enumerate(FIG_ROWS)]
 row=[a/n for a,n in zip(correct,nrow)];col=[a/n for a,n in zip(correct,ncol)]
 f=[2*a*b/(a+b) for a,b in zip(row,col)]
 rawp=[.6667,.7282,.586,.4348,.5112,.9806,.7241]
 def score(x,n):return sum(a*b for a,b in zip(x,n))/sum(n)
 return {"classes_in_paper_order":CLASSES,"transcribed_rows_top_to_bottom":FIG_ROWS,
         "x_axis_in_figure":"true class","y_axis_in_figure":"predicted class",
         "article_section_4_4_states_true_axis":"rows",
         "total":sum(nrow),"diagonal_total":sum(correct),"standard_top1_accuracy":sum(correct)/sum(nrow),
         "row_marginals":nrow,"col_marginals":ncol,"row_diagonal_fractions":row,"col_diagonal_fractions":col,
         "published_per_class":rawp,"printed_class_fits_row_counts":sum(almost(x,y,3 if j==2 else 4)
                                                               for j,(x,y) in enumerate(zip(rawp,row))),
         "micro_F1_under_either_axis":sum(correct)/sum(nrow),
         "macro_F1_under_either_axis":avg(f),
         "metric_sensitivity_to_axis":{"rows_as_true":{"macro_precision":avg(col),"macro_recall":avg(row),
                                                      "weighted_precision":score(col,nrow),"weighted_F1":score(f,nrow)},
                                       "cols_as_true":{"macro_precision":avg(row),"macro_recall":avg(col),
                                                      "weighted_precision":score(row,ncol),"weighted_F1":score(f,ncol)}}}
def by_class(records):return [sum(r['dx']==k for r in records) for k in CLASSES]
def group_split_control(records,nval,ntest):
 """Construct identical class margins with closed lesion groups; illustrative negative control."""
 groups=collections.defaultdict(list)
 for r in records:groups[r['lesion_id']].append(r)
 assert all(len({r['dx'] for r in g})==1 for g in groups.values())
 assignments={}
 for ix,label in enumerate(CLASSES):
  available=sorted((k for k,g in groups.items() if g[0]['dx']==label),key=lambda k:(-len(groups[k]),k))
  for split,k in (('test',ntest[ix]),('val',nval[ix])):
   rest=[]
   for g in available:
    if len(groups[g])<=k:
     assignments[g]=split
     k-=len(groups[g])
    else:rest.append(g)
   assert k==0
   available=rest
 return [{**r,'split':assignments.get(r['lesion_id'],'train')} for r in records]
def group_summary(a):
 src={k:[r for r in a if r['split']==k] for k in ('train','val','test')}
 gc={k:set(r['lesion_id'] for r in l) for k,l in src.items()}
 assert set().union(*(set(r['image_id'] for r in x) for x in src.values()))==set(r['image_id'] for r in a)
 def exposure(b,ref):
  out=[r for r in src[b] if r['lesion_id'] in set.union(*(gc[k] for k in ref))]
  return {'images':len(out),'lesions':len({r['lesion_id'] for r in out}),'by_class':by_class(out)}
 exposures={f"{x}_against_{'_'.join(y)}":exposure(x,y) for x,y in
            [('val',('train',)),('test',('train',)),('test',('train','val')),('test',('val',))]}
 dy=collections.defaultdict(collections.Counter)
 for r in src['train']:dy[r['lesion_id']].update([r['dx']])
 fallback=collections.Counter(r['dx'] for r in src['train']).most_common(1)[0][0]
 cm=collections.Counter((r['dx'],dy[r['lesion_id']].most_common(1)[0][0] if r['lesion_id'] in dy else fallback)
                        for r in src['test'])
 return {'split_image_count':{k:len(v) for k,v in src.items()},'split_TRAIN_order_class_counts':{k:by_class(v) for k,v in src.items()},
         'unique_lesion_count_per_split':{k:len(v) for k,v in gc.items()},
         'original_source_lesions_total':len(set.union(*gc.values())),
         'pair_lesion_intersections':{f"{x}__{y}":len(gc[x]&gc[y]) for x,y in [('train','val'),('train','test'),('val','test')]},
         'exposure':exposures,
         'nonimage_oracle':{'fallback_most_frequent_training_class':fallback,
                            'correct_lesion_lookup_plus_majority':sum(cm[c,c] for c in CLASSES),
                            'correct_train_majority_only':sum(r['dx']==fallback for r in src['test']),
                            'accuracy_lesion_lookup_plus_majority':sum(cm[c,c] for c in CLASSES)/len(src['test']),
                            'accuracy_train_majority_only':sum(r['dx']==fallback for r in src['test'])/len(src['test'])}}
def removed_bounds(ex,tab):
 q=[]
 for j,label in enumerate(CLASSES):
  n=tab['row_marginals'][j]; c=FIG_ROWS[j][j]; k=ex[j]; out=n-k
  q.append({'class':label,'remaining_images':out,'remaining_correct_ranges':[max(0,c-k),min(c,out)]})
 total=sum(i['remaining_images'] for i in q)
 return {'total_remaining_images':total,'remaining_accuracy_bounds':[
          sum(i['remaining_correct_ranges'][j] for i in q)/total for j in (0,1)],
          'remaining_macro_recall_bounds':[
             avg([i['remaining_correct_ranges'][j]/i['remaining_images'] for i in q]) for j in (0,1)],
          'by_class':q}
def lineage(a,c,split,npz,ist,itst,fig):
 import numpy as np
 rows={r['image_id']:r for r in a}; ap=group_summary(a);cp=group_summary(c)
 with np.load(io.BytesIO(npz),allow_pickle=False) as z:
  verification={}
  for k in ('train','val','test'):
   t=[x for x in split if x['split']==k];t.sort(key=lambda x:int(x['index']))
   labels=z[k+'_labels'].reshape(-1); test=[CLASSES[j] for j in labels]
   verification[k]={'image_array_shape':z[k+'_images'].shape,'count_of_numpy_labels':len(labels),
                    'matched_label_and_split_by_order':sum(rows[r['image_id']]['dx']==lab and rows[r['image_id']]['split']==k
                                                           for r,lab in zip(t,test)),
                    'numpy_class_counts':np.bincount(labels,minlength=len(CLASSES)).tolist()}
 all_class=by_class(a); cutoff=[{'class':label,'total':n,'train_floor_70percent':7*n//10,
                           'val_floor80_minus_floor70':8*n//10-7*n//10,'test_residual':n-8*n//10}
                           for label,n in zip(CLASSES,all_class)]
 control=group_summary(group_split_control(a,ap['split_TRAIN_order_class_counts']['val'],ap['split_TRAIN_order_class_counts']['test']))
 isic_ids={r['image']:r for r in ist};test_ids={r['image'] for r in itst}
 bridge=set(rows)&set(isic_ids); tr_class_keys=[c.upper() if c!="akiec" else "AK" for c in CLASSES]
 cnt={k:sum(float(i[k])==1 for i in ist) for k in tr_class_keys+['SCC']}
 cnt_shared={k:sum(float(isic_ids[i][k])==1 for i in bridge) for k in tr_class_keys+['SCC']}
 return {'original_public_DermaMNIST':ap,'public_corrected_DermaMNIST_C':cp,
         'public_first_npz_rows_match_existing_officially_published_analysis_manifest':verification,
         'original_count_signature_matches_Bai_figure11_true_plausible_row_marginals':[
             n==fig['row_marginals'][j] for j,n in enumerate(ap['split_TRAIN_order_class_counts']['test'])],
         'explicit_simple_count_generator_floor_against_same_HAM_class_totals':cutoff,
         'independent_lesion_membership_constructive_counterexample_same_class_margins':control,
         'conditional_if_Bai_used_exact_same_public_DermaMNIST_split_and_predictions_frozen':{
             'strict_source_lesion_seen_in_train_only':removed_bounds(ap['exposure']['test_against_train']['by_class'],fig),
             'strict_source_lesion_seen_in_train_or_val':removed_bounds(ap['exposure']['test_against_train_val']['by_class'],fig)},
         'official_ISIC_2019_release_checks':{'train_image_id_count':len(isic_ids),'test_image_id_count':len(test_ids),
            'HAM_image_ids_in_ISIC19_official_train':len(bridge),'HAM_image_ids_in_ISIC19_official_test':len(set(rows)&test_ids),
            'official_ISIC19_train_and_test_id_intersection':len(set(isic_ids)&test_ids),
            'all_condition_labels':cnt,
            'common_HAM_rows_by_ISIC2019_class':cnt_shared,
            'HAM_dx_to_ISIC2019_label_agreement_including_AKIEC_to_AK':sum(
                float(isic_ids[i][tr_class_keys[CLASSES.index(rows[i]['dx'])]])==1 for i in bridge)}}
def main():
 parser=argparse.ArgumentParser()
 parser.add_argument('--source-dir',type=Path)
 parser.add_argument('--arithmetic-only',action='store_true',help='recalculate printed Figure 11 and Table 2 without downloading sources')
 args=parser.parse_args()
 f=fig11(); result={'table2':table2(),'figure11':f}
 if not args.arithmetic_only:
  with concurrent.futures.ThreadPoolExecutor(max_workers=len(SOURCES)) as e:
   raw=dict(zip(SOURCES,e.map(lambda n:load(n,args.source_dir),SOURCES)))
  import fitz
  p=fitz.open(stream=raw['sft-source.pdf'],filetype='pdf')
  imgs=[x for x in p[9].get_images() if x[2:4]==(1788,1496)]
  assert len(imgs)==1;img_bin=p.extract_image(imgs[0][0])['image']
  result['snapshots']={k:{'url':SOURCES[k],**sig(b)} for k,b in raw.items()}
  result['figure11_original_payload']={'pdf_matches_frozen':sig(raw['sft-source.pdf'])['sha256']==KNOWN_PDF,
     'publisher_pdf_1_based_page':10,'image_pixel_dimensions':[1788,1496],
     'source_figure_matches_frozen':sig(img_bin)['sha256']==KNOWN_FIG,**sig(img_bin)}
  result['lineage']=lineage(*(data(raw[n]) for n in ('derma-original-meta.csv','derma-corrected-meta.csv','derma-split.csv')),
                        raw['derma-original-source.npz'],data(raw['isic19-truth.csv']),data(raw['isic19-test-truth.csv']),f)
 result['table3_benchmark_rounding']={
    'average_ResNet_benchmarks':avg([.727,.719,.754,.731]),
    'average_auto_tuning_benchmarks':avg([.734,.756,.766,.719,.749,.768]),
    'ratio_to_equal_weight_rounded_subgroup_means_at_printed_claim':.855/avg([.733,.749])-1,
    'ratio_to_equal_weight_rounded_subgroup_means_at_matrix_accuracy':f['standard_top1_accuracy']/avg([.733,.749])-1}
 print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2))
if __name__=='__main__':main()
