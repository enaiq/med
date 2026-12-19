#!/usr/bin/env python3
"""Compare PLOS S1 fold intervals with CVC ClinicDB source group IDs; recompute paired fold statistics."""
import argparse,collections,csv,hashlib,io,itertools,json,math,re,statistics,zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
from scipy.stats import t

SOURCE={
 "msfa-s1.bin":"https://journals.plos.org/plosone/article/file?type=supplementary&id=info:doi/10.1371/journal.pone.0364095.s001",
 "clinic-map.md":"https://raw.githubusercontent.com/dataset-ninja/cvc-612/4c29c2410df314e1a767c737ba899bc0f72f1a94/ABSTRACT.md",
 "clinic-meta.csv":"https://huggingface.co/datasets/CristPasache/cvc-clinicdb/resolve/main/metadata.csv",
}
SECTIONS=("CVC-ClinicDB","ISIC 2017","TG3K","MICCAI Tooth")
W="http://schemas.openxmlformats.org/wordprocessingml/2006/main"
def sig(b):return {"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
def get(key,cache):
 if cache:return (Path(cache)/key).read_bytes()
 with urlopen(Request(SOURCE[key],headers={"User-Agent":"Mozilla/5.0"}),timeout=30) as f:return f.read()
def docx_lines(b):
 root=ET.fromstring(zipfile.ZipFile(io.BytesIO(b)).read("word/document.xml"))
 return ["".join(e.text or "" for e in p.iter(f"{{{W}}}t")) for p in root.iter(f"{{{W}}}p")]
def ranges_md(b):
 s=b.decode("utf-8-sig")
 return {int(k):list(range(int(a),int(z)+1)) for a,z,k in re.findall(r"(\d+)\s+to\s+(\d+)\s*\|\s*(\d+)",s)}
def map_groups(groups):
 f2g={f:g for g,fs in groups.items() for f in fs}
 assert len(f2g)==sum(map(len,groups.values()))
 return f2g
def fold_parse(doc):
 fold_groups={};meta={};a={}
 for line in doc:
  if m:=re.match(r"^- Fold (\d+) Test Sequences \((\d+) videos, (\d+) frames\):",line):
   fold,gnum,num=map(int,m.groups());parts=re.findall(r'Seq_(\d+)\s*\(frames\s+(\d+)\s*[-–]\s*(\d+)\)',line)
   blocks=[int(k) for k,l,r in parts];fold_groups[fold]=blocks;meta[fold]=(gnum,num)
   for k,l,r in parts:
    assert int(k) not in a
    a[int(k)]=list(range(int(l),int(r)+1))
 return fold_groups,a,meta
def major_fold_stats(fold_groups,a,meta,orig):
 f2a=map_groups(a);f2g=map_groups(orig);f2fold={f:i for i,gg in fold_groups.items() for j in gg for f in a[j]}
 assert set(f2fold)==set(f2a)==set(f2g)==set(range(1,613))
 af={j:{f2g[f] for f in frames} for j,frames in a.items()}
 split_counts=collections.Counter(len({f2fold[f] for f in ss}) for ss in orig.values())
 metadata_fold_counts={}
 external={}
 for fold,g in sorted(fold_groups.items()):
  test={j for k in g for j in a[k]}
  groups_in_test={f2g[j] for j in test}
  outside_groups=set(a)-set(g)
  others={j for k in outside_groups for j in a[k]};goutside={f2g[j] for j in others}
  exposure=[]
  for v in itertools.combinations(sorted(outside_groups),3):
   training=set(others).difference(*(a[j] for j in v))
   gr={f2g[j] for j in training}
   exposure.append((sum(f2g[j] in gr for j in test),len(gr&groups_in_test)))
  metadata_fold_counts[fold]={
       "paper_declared_video_and_frame_count":meta[fold],
       "range_counted_frames":len(test),
       "actual_source_sequences_in_this_test":len(groups_in_test),
       "source_sequences_with_any_counterpart_in_non_test_pool":len(groups_in_test&goutside),
       "test_frames_in_source_sequences_represented_anywhere_in_non_test_pool":sum(f2g[j] in goutside for j in test),
       "min_max_binary_frame_exposure_under_any_3_advertised_validation_groups":[min(x[0] for x in exposure),max(x[0] for x in exposure)],
       "min_max_source_sequence_exposure_under_any_3_advertised_validation_groups":[min(x[1] for x in exposure),max(x[1] for x in exposure)]}
 for o in orig:
  external[o]={i:sum(f2fold[f]==i for f in orig[o]) for i in fold_groups}
 # These keys are public release source sequence numbers; outputs are aggregate counts only.
 for o,m in list(external.items()):external[o]={i:k for i,k in m.items() if k}
 group2first={j:next(i for i,g in fold_groups.items() if j in g) for j in a}
 alternatives=list(itertools.combinations(sorted(set(a)-set(fold_groups[1])),3))
 counts=[sum(len(a[j]) for j in v) for v in alternatives]
 fold_n=[len(set(group2first[j] for j in v)) for v in alternatives]
 return {"official_release_numbered_video_sequences":len(orig),"declared_S1_numbered_groups":len(a),
         "covered_numeric_frame_identifiers":len(f2fold),"number_of_distinct_frames_checked":len(f2a),
         "source_sequence_fold_multiplicity_histogram":split_counts,
         "n_advertised_groups_with_multi_source_video_ids":sum(len(s)>1 for s in af.values()),
         "published_original_sequence_frame_counts_by_fold":external,
         "fold_level":metadata_fold_counts,
         "total_test_frame_count_with_source_sequence_exposed_to_non_test_amount":sum(
             f["test_frames_in_source_sequences_represented_anywhere_in_non_test_pool"] for f in metadata_fold_counts.values()),
         "total_minimum_test_frame_count_with_same_source_as_fit_training_under_all_advertised_validation_choices":sum(
             f["min_max_binary_frame_exposure_under_any_3_advertised_validation_groups"][0] for f in metadata_fold_counts.values()),
         "fold1_hyperparameter_tuning_supplement_3_validation_group_candidates":len(alternatives),
         "count_of_later_test_frames_in_fold1_hyperparameter_validation_frames_min_max":[min(counts),max(counts)],
         "affected_later_test_folds_min_max":[min(fold_n),max(fold_n)]}
def split_stats(tr):
 s=statistics.stdev(tr);m=statistics.mean(tr);n=len(tr)
 return (m,s,m-t.ppf(.975,n-1)*s/math.sqrt(n),m+t.ppf(.975,n-1)*s/math.sqrt(n),m/s)
def rounding_intervals(d,r):
 m=statistics.mean(d); n=len(d); bounds=[(v-r,v+r) for v in d]
 high=max(statistics.stdev(v) for v in itertools.product(*bounds))
 # Minimize sample SD over the entire box via average of the clipped mean.
 a=min(x[0] for x in bounds);b=max(x[1] for x in bounds)
 for _ in range(90):
  u=(a+b)/2
  q=[min(y,max(u,x)) for x,y in bounds]
  if statistics.mean(q)>u:a=u
  else:b=u
 low=statistics.stdev([min(y,max((a+b)/2,x)) for x,y in bounds])
 crit=t.ppf(.975,n-1)/math.sqrt(n)
 return {"allowed_each_difference_deviation_percentage_points":r,
         "mean_bounds":[m-r,m+r],
         "exact_sample_SD_bounds":[low,high],
         "conservative_Cohen_dz_outer_bounds":[(m-r)/high,(m+r)/low] if low else [(m-r)/high,None],
         "student_t_ci_halfwidth_bounds":[crit*low,crit*high]}
def paired_stats(p):
 out={}
 for s in SECTIONS:
  i=p.index("- "+s+":")
  nums=[[float(x) for x in re.findall(r"[-+]?\d+(?:\.\d+)?",r[r.find("["):r.find("]")+1])]
        for r in p[i+1:i+4]]
  assert all(len(z)==5 for z in nums)
  a,b,d_at_print=nums
  da=[round(x-y,8) for x,y in zip(a,b)]
  assert da==d_at_print
  summary=split_stats(da); tx=p[i+3];bs=re.findall(r"\[(.*?)\]",tx)[1]
  l,h=map(float,re.findall(r"[-+]?\d+(?:\.\d+)?",bs))
  dz=float(re.search(r"Cohen.s d\s*=\s*([.\d]+)",tx).group(1))
  out[s]={"paired_values":nums,"published_CI":[l,h],"published_paired_Cohen_d":dz,
          "sample_mean_SD_for_models":[[statistics.mean(x),statistics.stdev(x)] for x in (a,b)],
          "paired_t_mean_sd_ci_lower_ci_upper_and_dz":list(summary),
          "when_each_pair_component_score_rounded_to_.01pp":rounding_intervals(da,.01),
          "when_S1_direct_pair_difference_rounded_to_.01pp":rounding_intervals(da,.005),
          "exact_two_sided_fold_signed_rank_p_all_positive_no_zero":2**(1-len(da))}
 return out
def main():
 ap=argparse.ArgumentParser();ap.add_argument("--source-dir",type=Path);a=ap.parse_args()
 with ThreadPoolExecutor(max_workers=3) as e:
  raw=dict(zip(SOURCE,e.map(lambda x:get(x,a.source_dir),SOURCE)))
 p=docx_lines(raw["msfa-s1.bin"])
 orig=ranges_md(raw["clinic-map.md"]);fold,ad,m=fold_parse(p)
 srows=list(csv.DictReader(io.StringIO(raw["clinic-meta.csv"].decode("utf-8-sig"))))
 verify={int(x["frame_id"]):int(x["sequence_id"]) for x in srows}
 assert len(verify)==len(srows)==612 and len(orig)==29
 result={"sources":{k:{"url":SOURCE[k],**sig(b)} for k,b in raw.items()},
         "check_independent_metadata_csv_matches_archive_readme_for_all_source_frame_numbers":sum(
         verify[x]==g for x,g in map_groups(orig).items()),
         "frame_fold_audit":major_fold_stats(fold,ad,m,orig),
         "paired_stats":paired_stats(p)}
 print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True))
if __name__=="__main__":main()
