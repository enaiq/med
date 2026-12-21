"""Offline reproduction from the four published aggregate texts only."""
import json
from fractions import Fraction as F
from math import comb,erfc,sqrt
from pathlib import Path

data=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def sign_two(a,b):
    return min(F(1),F(2*sum(comb(a+b,i) for i in range(min(a,b)+1)),2**(a+b)))

def margins(a):
    return [list(map(sum,a)),[sum(r[i] for r in a) for i in range(2)]]

def lou(a):
    m=a["chinese_body_matrix"]; o=a["english_abstract_literal_matrix"]
    assert margins(m)==margins(o)==[[11,6],[11,6]]
    n=a["morphology_visible_n"]
    assert sum(margins(m)[0])==n==a["n"]-1
    k=[x for x in range(n+1) if min(x,11-x,11-x,x-5)>=0]
    assert k==list(range(5,12))
    assert m[0][0]==7 and o[0][0]==11
    return {"same_row_and_column_margins":margins(m),"english_abstract_literal_matrix":o,
      "chinese_body_matrix":m,"off_diagonal_counts_in_body":[m[0][1],m[1][0]],
      "off_diagonal_sum":m[0][1]+m[1][0],
      "multiplicity_among_mass_body_fraction":str(F(m[0][0],sum(m[0]))),
      "multiplicity_among_nonmass_body_fraction":str(F(m[1][0],sum(m[1]))),
      "marginally_possible_multiple_and_mass":k,"multiple_percent_all":float(100*F(11,a["n"])),
      "multiple_percent_visible":float(100*F(11,n))}

def song(a):
    mr=a["MRI_multifocal"]+a["MRI_multicentric"]
    us=a["US_multifocal"]+a["US_multicentric"]
    assert mr==us+a["US_solitary"]==8
    dis=mr-us
    scenarios=[]
    for mr_any in (a["n_MRI_positive_any"]-1,a["n_MRI_positive_any"]):
        n=a["n_US_performed"]; u=a["n_US_positive_any"]
        for both in range(max(0,mr_any+u-n),min(mr_any,u)+1):
            scenarios.append({"common_exam_n":n,"MRI_any_count":mr_any,"US_any_count":u,
              "matched_test_positive":both,"p_exact":float(sign_two(mr_any-both,u-both))})
    assert all(s["p_exact"]==1 for s in scenarios)
    return {"assume_same_eight_and_multiple_as_binary":True,
      "MRI_positive_US_negative":dis,"MRI_negative_US_positive":0,
      "ordinary_McNemar_exact_two_sided":float(sign_two(dis,0)),
      "ordinary_McNemar_exact_one_sided":float(F(1,2**dis)),
      "ordinary_McNemar_asymptotic_uncorrected_two_sided":erfc(sqrt(dis/2)),
      "ordinary_McNemar_asymptotic_Yates_two_sided":erfc(sqrt((dis-1)**2/dis/2)),
      "printed_p":float(a["p_print"]),"any_detection_pair_options_different_endpoint":scenarios}

def hovis(a):
    out={}
    for h in a["modalities"]:
        d=F(h["signed_diff_mm_print"])
        if d>0:
            adverse=h["under5_mm"]
        else:
            adverse=h["over5_mm"]
        lo=abs(d)-F(1,20)+F(10*adverse,a["n"])
        out[h["label"]]={"signed_mean_print_mm":float(d),
            "MAE_lower_bound_mm":float(lo),"MAE_bound_fraction":str(lo),
            "within_modality_sign_test_5_mm":float(sign_two(h["over5_mm"],h["under5_mm"])),
            "within_modality_sign_test_25_pct":float(sign_two(h["over25_pct"],h["under25_pct"]))}
    assert out["MRI"]["MAE_lower_bound_mm"]>3.33 and out["conventional"]["MAE_lower_bound_mm"]>9.17
    return out

if __name__=="__main__":
    print(json.dumps({"lou":lou(data["lou"]),"song":song(data["song"]),"hovis":hovis(data["hovis"])},
      ensure_ascii=False,sort_keys=True,indent=2))
