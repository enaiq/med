#!/usr/bin/env python3
"""Offline published-size bounds on conventional empirical AUC variance."""
from fractions import Fraction as F
from json import dumps
from math import lcm, sqrt
from pathlib import Path
from statistics import NormalDist
from sys import argv

def R(x):
    return round(float(x), 12)

def candidate_deficits(m,n,label):
    pair2=2*m*n
    return [d for d in range(pair2+1)
            if (2*label-1)*pair2 <= 2000*(pair2-d) <= (2*label+1)*pair2]

def dp(m,n,maxd):
    """All weak orderings, retaining minimal weighted second moment for each deficit."""
    A=4*n*n*m*(m-1)
    B=4*m*m*n*(n-1)
    C=lcm(A,B)
    wa,wb=C//A,C//B
    states=[[{} for _ in range(n+1)] for _ in range(m+1)]
    states[0][0][0]=0
    for i in range(m+1):
        for j in range(n+1):
            src=states[i][j]
            if not src:
                continue
            lowest=min(src)
            for a in range(m-i+1):
                for b in range(n-j+1):
                    if (a==b==0) or (a==0 and b>1) or (b==0 and a>1):
                        # Splitting a single-label tied block changes neither placement.
                        continue
                    kp=2*(n-j)-b
                    kn=2*i+a
                    added=a*kp
                    if lowest+added>maxd:
                        continue
                    current=wa*a*kp*kp+wb*b*kn*kn
                    dest=states[i+a][j+b]
                    for d,v in src.items():
                        new=d+added
                        if new>maxd:
                            continue
                        want=v+current
                        old=dest.get(new)
                        if old is None or want<old:
                            dest[new]=want
    return {d:F(v,C)-F(d*d,m*A)-F(d*d,n*B)
            for d,v in states[m][n].items()}

def brute_tiny(m,n):
    """A different pairwise calculation of placements in wholly synthetic tiny sets."""
    best={}
    def search(p,nr,i,j,rank):
        if not i and not j:
            ap=[sum(2*(x<y)+(x==y) for y in nr) for x in p]
            an=[sum(2*(x<y)+(x==y) for x in p) for y in nr]
            D=sum(ap)
            assert D==sum(an)
            v=(
                (sum(x*x for x in ap)-F(D*D,m))/(4*n*n*m*(m-1))
                +(sum(x*x for x in an)-F(D*D,n))/(4*m*m*n*(n-1))
            )
            if D not in best or v<best[D]:
                best[D]=v
            return
        for a in range(i+1):
            for b in range(j+1):
                if a+b:
                    search(p+[rank]*a,nr+[rank]*b,i-a,j-b,rank+1)
    search([],[],m,n,0)
    return best

def lower_bound(N, label, lo, hi):
    minimum=None
    num_pairs=0
    for m in range(2,N//2+1):
        n=N-m
        candidates=candidate_deficits(m,n,label)
        if not candidates:
            continue
        res=dp(m,n,max(candidates))
        for d in candidates:
            if d in res:
                num_pairs+=1
                if minimum is None or res[d]<minimum:
                    minimum=res[d]
    assert minimum is not None and minimum>0
    z=NormalDist().inv_cdf(.975)
    se_min=sqrt(minimum)
    se_ci_max=float(F(hi)-F(lo)+F(".001"))/(2*z)
    maximum_auc=float(F(label,1000)+F(".0005"))
    max_lower_bound=maximum_auc-z*se_min
    assert se_min>se_ci_max and max_lower_bound<float(F(lo)-F(".0005"))
    return {
      "published_lesion_count": N,"printed_AUC":label/1000,
      "printed_CI":[lo,hi],
      "feasible_partition_and_auc_half_ranks_count_up_to_class_exchange":num_pairs,
      "exact_minimum_variance":str(minimum),
      "minimum_SE":R(se_min),
      "maximum_SE_from_CI_width_allow_rounding":R(se_ci_max),
      "maximum_lower_Wald_endpoint_from_minimum_SE_upper_AUC":R(max_lower_bound),
    }

def nearest(x,digits):
    v=F(x)*10**digits+F(1,2)
    return F(v.numerator//v.denominator,10**digits)

def main():
    tests={}
    for m,n in [(2,2),(2,3),(2,4),(3,3),(3,4)]:
        weak=brute_tiny(m,n)
        dynamic=dp(m,n,2*m*n)
        assert dynamic==weak
        tests[f"{m}+{n}"]=len(weak)
    test=lower_bound(37,909,".893",".923")
    train=lower_bound(86,989,".985",".993")
    assert abs(test["minimum_SE"]-.03409090909090909)<1e-11
    assert abs(train["minimum_SE"]-.005686427985239096)<1e-11
    acc=[k for k in range(38) if nearest(F(k,37),3)==F(".784")]
    assert acc==[29]
    ceus=r={"all_participants":115,"tumorous_lesions":86,"non_neoplastic":29,
      "malignant_neoplasms":44,"benign_neoplasms":42,
      "benign_proportion_among_neoplasms":R(F(42,86)),
      "benign_neoplasm_proportion_among_all":R(F(42,115)),
      "combined_non_malignant_proportion_among_all":R(F(42+29,115)),
      "MRI_study_negative_fraction_all_lesions":R(F(49,123))}
    native_blocks=[[71,7,15,22],[35,8,9,63]]
    assert [sum(b) for b in native_blocks]==[115,115]
    assert [b[0]+b[2] for b in native_blocks]==[86,44]
    r["Chinese_review_Isidori_published_outcome_distinct_positive_counts"]=[86,44]
    return {
      "Wang_T2_MRI_2025":{
        "patients_screened":424,"published_total_exclusions":[198,21,81,9],
        "patients_analyzed":115,"lesions":123,"partition":[86,37],
        "threshold_printed_accuracy":.784,"sole_compatible_correct_count_at_n37":acc,
        "ordinary_unweighted_empirical_DeLong_wald_bounds":{"testing":test,"training":train},
        "exact_DP_verified_against_pairwise_tiny_synthetic_sequences":tests,
      },
      "Zhang_superresolution_ultrasound_2025":{
         "published_patient_count":486,"published_lesion_count":489,
         "train_domestic_and_external_lesions":[338,92,59],
         "SE_and_nonSE_lesions":[321,168],
         "center_counts_train_domestic_and_international":[3,6,1],
         "native_resolution_AUCs":[.81,.72,.69],"superresolution_AUCs":[.90,.82,.91],
         "published_radiomics_comparison_P":["<.001",".031",".001"],
         "hybrid_domestic_and_international_AUCs":[.95,.97],
         "methods_all_3_sets_as_used_for_optimal_model_evaluation":True,
      },
      "Isidori_primary_CEUS_and_denominator_context":ceus,
      "Fan_same_hospital_prior_ADC_abstract":{
         "patients":97,"lesions":101,"malignant_benign":[70,31],
         "printed_training_AUC_CI":[.904,.832,.975],
         "printed_validation_AUC_CI":[.868,.728,1.0],
      },
    }

if __name__=="__main__":
    serial=dumps(main(),indent=2,sort_keys=True,ensure_ascii=False)+"\n"
    if "--check" in argv:
        if Path(__file__).with_name("results.json").read_bytes()!=serial.encode():
            raise SystemExit("results.json differs")
    else:
        print(serial,end="")

