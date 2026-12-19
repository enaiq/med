#!/usr/bin/env python3
"""Reproduce the ADReSSo public metadata join and published-result checks.

Only aggregate results and original-file SHA-256 are printed. Published metadata
are fetched into memory by default; no recording, transcript, or row is written.
"""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from hashlib import sha256
import io
import json
from math import sqrt
from pathlib import Path, PurePosixPath
import re
from statistics import mean, stdev, pstdev, variance
import urllib.request

URL = {
    'adresso-train.csv': 'https://talkbank.org/dementia/ADReSSo-2021/demographics/dx-mmse.csv',
    'adresso-test.csv': 'https://talkbank.org/dementia/ADReSSo-2021/groundtruth/task1.csv',
}
AD, CN = 'ProbableAD', 'Control'
SPLIT = {'FALSE':'train','TRUE':'test'}

def read_csv(name, root):
    if root:
        raw = (root / name).read_bytes()
    else:
        req = urllib.request.Request(URL[name],headers={'User-Agent':'Mozilla/5.0'})
        with urllib.request.urlopen(req,timeout=45) as r:
            raw = r.read()
    return csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))), {
        'bytes':len(raw),'sha256':sha256(raw).hexdigest(),'url':URL[name]}

def pct(num,den):
    return float(Fraction(num*100,den))

def infer_pct(value,n,dp=2):
    lower,upper = Fraction(value)-Fraction(1,2*10**dp),Fraction(value)+Fraction(1,2*10**dp)
    return [i for i in range(n+1) if lower<=Fraction(100*i,n)<=upper]

def pct_multimetrics(pos,neg,n_pos,n_neg):
    return {'acc':pct(pos+neg,n_pos+n_neg),'recall_ad':pct(pos,n_pos),'recall_cn':pct(neg,n_neg)}

def metadata(root):
    all_reader, manifest_hash = read_csv('adresso-train.csv',root)
    ground_reader, ground_hash = read_csv('adresso-test.csv',root)
    required = ('dataset','sid','vis','filename','id','adressfname','dx','test','age','gender','weights')
    assert set(required)<=set(all_reader.fieldnames)
    assert {'ID','Dx'}<=set(ground_reader.fieldnames)
    by_split={}
    pit_subjects={s:defaultdict(set) for s in SPLIT.values()}
    pit_subjects_unstratified={s:set() for s in SPLIT.values()}
    pit_draws={s:set() for s in SPLIT.values()}
    pit_visits=defaultdict(dict)
    ctr=Counter()
    manifest_file_check=set()
    enrollment_labels=set()
    age_and_weights=defaultdict(list)
    double_key_verified=0
    for r in all_reader:
        s=SPLIT[r['test']]
        corpus, dx = r['dataset'], r['dx']
        assert dx in (AD,CN)
        ctr[(corpus,s,dx)]+=1
        manifest_file_check.add(r['filename'])
        enrollment_labels.add(r['adressfname'])
        age_and_weights[(s,dx)].append((int(r['age']),float(r['weights'])))
        if corpus!='Pitt':
            continue
        path=PurePosixPath(r['filename'])
        m=re.fullmatch(r'(\d+)-(\d+)',path.stem)
        assert m and path.stem==r['id']
        assert path.parts[-4]=='Pitt' and path.parts[-2].casefold()=='cookie'
        assert path.parts[-3]=={AD:'Dementia',CN:'Control'}[dx]
        key_path=(corpus,int(m[1]))
        key_cols=(corpus,int(r['sid']))
        visit=int(m[2])
        assert key_path==key_cols and visit==int(r['vis'])
        double_key_verified+=1
        key=(corpus,path.parts[-3],int(r['sid']))
        pit_subjects[s][dx].add(key)
        pit_subjects_unstratified[s].add(key_cols)
        assert (key,visit) not in pit_draws[s]
        pit_draws[s].add((key,visit))
        assert visit not in pit_visits[key]
        pit_visits[key][visit]=s
    records=sum(ctr.values())
    assert len(manifest_file_check)==len(enrollment_labels)==records
    truth_ids,truth_bins=set(),Counter()
    for row in ground_reader:
        truth_ids.add(row['ID'])
        truth_bins[row['Dx']]+=1
    assert sum(truth_bins.values())==len(truth_ids)
    assert truth_bins==Counter({d:sum(v for (c,s,y),v in ctr.items() if s=='test' and y==d) for d in (AD,CN)})
    assert len(truth_ids&enrollment_labels)==0
    for d in SPLIT.values():
        by_split[d]={dx:sum(v for (c,s,y),v in ctr.items() if s==d and y==dx) for dx in (AD,CN)}
    overlap={y:len(pit_subjects['train'][y]&pit_subjects['test'][y]) for y in (AD,CN)}
    distinct_test_rows=sum('train' in stats.values() and 'test' in stats.values() for stats in pit_visits.values())
    fixed_test_rows=sum(sum(s=='test' for s in stats.values()) for stats in pit_visits.values()
                        if {'train','test'}==set(stats.values()))
    assert len(pit_subjects_unstratified['train']&pit_subjects_unstratified['test'])==sum(overlap.values())==distinct_test_rows
    assert len(pit_draws['train']&pit_draws['test'])==0
    official_sources={c:{s:{dx:ctr[c,s,dx] for dx in (AD,CN)} for s in ('train','test')}
                      for c in sorted({v[0] for v in ctr})}
    unique={s:{dx:len(pit_subjects[s][dx]) for dx in (AD,CN)} for s in ('train','test')}
    test_cn=by_split['test'][CN]
    fixed_other_source_roc={}
    for s in ('train','test'):
        ad,cn=by_split[s][AD],by_split[s][CN]
        tp,tn=ctr['Pitt',s,AD],cn-ctr['Pitt',s,CN]
        tpr,tnr=Fraction(tp,ad),Fraction(tn,cn)
        fixed_other_source_roc[s]={'source_only_TP':tp,'source_only_TN':tn,
                                  'balanced_accuracy_equals_binary_score_AUC':float((tpr+tnr)/2)}
    smd_age = {}
    for s in ('full','train','test'):
        a,b = ((age_and_weights['train',dx]+age_and_weights['test',dx] if s=='full'
                else age_and_weights[s,dx]) for dx in (AD,CN))
        x_ages,y_ages = ([x for x,w in g] for g in (a,b))
        pooled=sqrt((variance(x_ages)+variance(y_ages))/2)
        mu_a,mu_b=(sum(x*w for x,w in g)/sum(w for x,w in g) for g in (a,b))
        smd_age[s]={'n':[len(a),len(b)],'age_unweighted_means':[mean(x_ages),mean(y_ages)],
                    'age_unweighted_sample_sd':[stdev(x_ages),stdev(y_ages)],
                    'age_unweighted_SMD_pooled_SD':(mean(x_ages)-mean(y_ages))/pooled,
                    'age_weighted_means_by_supplied_weights':[mu_a,mu_b],
                    'age_weighted_SMD_at_same_scale':(mu_a-mu_b)/pooled}
    return {'inputs':{'source_metadata':manifest_hash,'independent_blinded_test_truth':ground_hash},
        'diagnosis_age_aggregate_order_AD_then_CN':smd_age,
        'official_role_class_counts':by_split,'ground_truth_counts':dict(truth_bins),
        'source_by_record_role':official_sources,'distinct_metadata_files':len(manifest_file_check),
        'subject_key_verified_by_numeric_filename_tokens':double_key_verified,
        'Pitt_unique_speakers_by_role':unique,
        'Pitt_subject_overlap_by_class':overlap,'Pitt_visit_overlap_in_namespaced_keys':0,
        'Pitt_unique_speakers_both_roles_union':len(set(pit_visits)),
        'Pitt_test_rows_from_overlapping_speakers':fixed_test_rows,
        'max_total_unique_speakers_assuming_every_nonPitt_record_unique':len(pit_visits)+records-double_key_verified,
        'fixed_Pitt_vs_other_source_only_binary_signal':fixed_other_source_roc}

def partitions(total,k,lower,upper):
    if k==0:
        if total==0: yield ()
        return
    for x in range(max(lower,total-(k-1)*upper),min(total//k,upper)+1):
        for rem in partitions(total-x,k-1,x,upper):
            yield (x,*rem)

def fixed_support(paper, metadata):
    sc=paper['Shao_2026']
    n=metadata['ground_truth_counts']
    runs=sc['runs']
    checks={}
    for name,n_cn in [('official',n[CN]),('one_fewer_CN',n[CN]-1),
                      ('remove_both_confirmed_overlap_test_rows',n[CN]-metadata['Pitt_test_rows_from_overlapping_speakers'])]:
        n_ad=n[AD]
        result={}
        for row_name,row in sc['test_rows'].items():
            candidate_ad=infer_pct(row['AD_recall_pct'],n_ad*runs)
            candidate_cn=infer_pct(row['CN_recall_pct'],n_cn*runs)
            candidate_acc=infer_pct(row['accuracy_pct'],(n_ad+n_cn)*runs)
            result[row_name]={'correct_AD_candidates':candidate_ad,'correct_CN_candidates':candidate_cn,
                              'total_correct_candidates':candidate_acc,
                              'joint_matching_integer_pairs':[[a,b] for a in candidate_ad for b in candidate_cn if a+b in candidate_acc]}
        checks[name]={'per_run_true_ad':n_ad,'per_run_true_cn':n_cn,'candidate_counts_across_runs':result}
    b=checks['one_fewer_CN']
    hits=b['candidate_counts_across_runs']['full']['total_correct_candidates']
    total=b['per_run_true_ad']+b['per_run_true_cn']
    sd_reported=float(sc['table5_test_accuracy_sd_pct'])
    sds={}
    if len(hits)==1:
        # Enumerate all integer decompositions of total errors over equal-size runs.
        d=[tuple(pct(total-errors,total) for errors in q) for q in partitions(total*runs-hits[0],runs,0,total)]
        for key,fun in [('sample_SD',stdev),('population_SD',pstdev)]:
            vals=sorted(set(round(fun(a),10) for a in d))
            sds[key]={'smallest_at_or_above':min((x for x in vals if x>=sd_reported),default=None),
                      'largest_at_or_below':max((x for x in vals if x<=sd_reported),default=None),
                      'count_values_rounding_to_printed':sum(abs(x-sd_reported)<=.005 for x in vals)}
    a,w=map(Fraction,[sc['Pitt_accuracy_pct'],sc['Pitt_weighted_recall_pct']])
    return {'printed_five_runs':runs,'checks':checks,'SD_for_diagnostic_support_of_35_and_35':sds,
            'Pitt_accuracy_pct':float(a),'Pitt_weighted_recall_pct':float(w),
            'Pitt_difference_pp':float(w-a),'Pitt_smallest_difference_with_print_rounding_pp':float(w-a-Fraction(1,100)),
            'positive_control_paper_macro_f1_pct_matches_avg_class_F1':float(mean(map(Fraction,sc['class_F1_pct'])))}

def bounds(paper, meta):
    q=paper['Pitt_subject_cap']
    train=meta['Pitt_unique_speakers_by_role']['train']
    ext=paper['Agbavor_Liang_2023']['external_subjects']
    abc={}
    for label,s in [('AD',AD),('CN',CN)]:
        u,t,p=q[label],train[s],ext[label]
        abc[label]={'same_definition_pool_size':u,'ADReSSo_Pitt_train':t,'paper_external':p,
                    'intersection_min':max(0,t+p-u),'intersection_max':min(t,p)}
    lo=sum(v['intersection_min'] for v in abc.values())
    hi=sum(v['intersection_max'] for v in abc.values())
    n_ext=sum(ext.values())
    u=q['all_including_unknown']
    all_controls=meta['Pitt_unique_speakers_by_role']['train'][CN]+meta['Pitt_unique_speakers_by_role']['test'][CN]-meta['Pitt_subject_overlap_by_class'][CN]
    return {'Agbavor_Liang_reported_external_bounds_if_same_source_participants_and_labels':{
        'per_class':abc,'overlap_if_same_labels':[lo,hi],'external_share_pct_min':pct(lo,n_ext),
        'overlap_lower_if_only_total_subject_cap':max(0,sum(train.values())+n_ext-u)},
        'ADReSS20_vs_ADReSSo21_all_CN_overlap_min_if_same_source_definition':{
            'ADReSS_2020_control_speakers':paper['ADReSS20']['whole_control_speakers'],
            'ADReSSo_2021_Pitt_unique_control_speakers':all_controls,'Pitt_control_cap':q['CN'],
            'minimum':max(0,paper['ADReSS20']['whole_control_speakers']+all_controls-q['CN'])},
        'Shao_Pitt_table1_records_exceed_subject_cap':{
            'quoted_table1':paper['Shao_2026']['Pitt_table1_counts'],
            'mother_total_cap_including_unknown':u,
            'excess_of_reported_total_over_any_source_person_count':paper['Shao_2026']['Pitt_table1_counts']['total']-u}}

def controls(paper,meta):
    n_ad=meta['ground_truth_counts'][AD]
    n_cn=meta['ground_truth_counts'][CN]
    correct_ad=paper['ADReSSo2021']['figure2_correct_AD']
    correct_cn=paper['ADReSSo2021']['figure2_correct_CN']
    test_rows=meta['Pitt_test_rows_from_overlapping_speakers']
    assert meta['Pitt_subject_overlap_by_class'][AD]==0
    base_accuracy=pct(correct_ad+correct_cn,n_ad+n_cn)
    lo=pct(correct_ad+max(0,correct_cn-test_rows),n_ad+n_cn-test_rows)
    hi=pct(correct_ad+min(correct_cn,n_cn-test_rows),n_ad+n_cn-test_rows)
    n=paper['Niemela_2026']['ADReSS20_test_n']
    t={}
    for name,(explore,locked) in paper['Niemela_2026']['exploratory_best_vs_training_cutoff_test_accuracy_pct'].items():
        e,lc=infer_pct(explore,n,dp=1),infer_pct(locked,n,dp=1)
        assert len(e)==len(lc)==1
        t[name]={'exploratory_correct':e[0],'training_cutoff_correct':lc[0],
                 'exact_accuracy_delta_pp':pct(e[0]-lc[0],n)}
    return {'challenge_fig2_record_unit':{'AD_correct':correct_ad,'CN_correct':correct_cn,
                'accuracy_pct':base_accuracy,'accuracy_pct_deleting_known_overlap_rows_without_refitting_bounds':[lo,hi]},
            'domestic_ejournal_2024_n71_accuracy_controls':{name:infer_pct(number,n_ad+n_cn) for name,number
                   in paper['Chen_2024']['reported_accuracy_pct'].items()},
            'HEP_Niemela_2026_fixed_training_cutoff_against_exploratory_test_best':t}

def main():
    a=argparse.ArgumentParser()
    a.add_argument('--source-dir',type=Path,help='optional existing metadata directory; otherwise fetch official public CSVs in memory')
    c=a.parse_args()
    cfg=json.loads(Path(__file__).with_name('paper-inputs.json').read_text(encoding='utf-8'))
    src=metadata(c.source_dir)
    print(json.dumps({'challenge_metadata':src,'Shao2026_metrics':fixed_support(cfg,src),
                     'conditional_same_source_bounds':bounds(cfg,src),
                     'comparison_and_deletion_controls':controls(cfg,src)},ensure_ascii=False,indent=2,sort_keys=True))

if __name__=='__main__':
    main()
