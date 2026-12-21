"""R217 publication aggregates, no individual clinical data."""
import json
from fractions import Fraction as F
from pathlib import Path

d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def pair_auc(negative, positive):
    # Two ticks for strict dominance, one for a tie, zero otherwise.
    ticks=sum(z*(2*sum(negative[:i])+negative[i]) for i,z in enumerate(positive))
    return F(ticks,2*sum(negative)*sum(positive)),ticks

def at_or_above(neg,pos,level):
    tn=sum(neg[:level-1]); fp=sum(neg)-tn
    fn=sum(pos[:level-1]); tp=sum(pos)-fn
    return [tp,fn,tn,fp]

def performance(cm):
    tp,fn,tn,fp=cm
    se=F(tp,tp+fn); sp=F(tn,tn+fp)
    acc=F(tp+tn,sum(cm)); ba=(se+sp)/2
    return {
      "TP_FN_TN_FP":cm, "sensitivity":float(se), "specificity":float(sp),
      "accuracy":float(acc),"accuracy_fraction":str(acc),"binary_balanced_accuracy":float(ba)
    }

def kunming(x):
    out={}
    for i,key in enumerate(x["sequence_order"]):
        h=x["table1"][key]; neg,pos=h["negative"],h["positive"]
        assert sum(neg)==x["path_negative"] and sum(pos)==x["path_positive"]
        low=performance(at_or_above(neg,pos,3))
        high=performance(at_or_above(neg,pos,4))
        auc,ticks=pair_auc(neg,pos)
        assert round(float(auc),3)==float(x["ordinal_auc_results"][i])
        assert round(100*low["sensitivity"],1)==float(x["low_sensitivity_results_percent"])
        assert round(100*high["sensitivity"],1)==float(x["high_sensitivity_results_percent"][i])
        assert round(100*high["specificity"],1)==float(x["high_specificity_results_percent"][i])
        out[key]={"lower_working_point":low,"higher_working_point":high,
          "lower_working_point_specificity_results_print_percent":float(x["low_specificity_results_percent"][i]),
          "lower_working_point_specificity_reconstructed_percent":round(100*low["specificity"],1),
          "ordinal_auc":float(auc),"two_tick_rank_sum":ticks,"ordinal_auc_fraction":str(auc)}
    a=[z["lower_working_point_specificity_reconstructed_percent"] for z in out.values()]
    b=[float(v) for v in x["low_specificity_results_percent"]]
    assert a==[62.6,77.6,79.4,77.6] and b==[a[0],a[2],a[1],a[3]]
    assert round(100*out["VI-RADS"]["higher_working_point"]["accuracy"],2)==float(x["high_vi_rads_accuracy_abstract_percent"])
    return out

def meta(y, k):
    rows=y["table1_rows"]
    assert len(rows)==y["chinese_results_study_count"]==12
    p=sum(r[1] for r in rows); l=sum(r[2] for r in rows)
    assert p==y["patients_print"] and l==y["lesions_print"]
    tp,fp,fn,tn=y["Wang_Z_TP_FP_FN_TN"]
    assert [tp,fn,tn,fp]==k["VI-RADS"]["higher_working_point"]["TP_FN_TN_FP"]
    return {"table_rows":len(rows),"patients":p,"lesions":l,
      "difference_from_english_abstract_study_count":20-len(rows),
      "included_Kunming_TP_FP_FN_TN":[tp,fp,fn,tn],"SROC_print":float(y["summary_roc_area_print"])}

def citations(rs,k):
    a=k["VI-RADS"]; h=a["higher_working_point"]
    for x in rs:
        assert x["row_n"]==sum(h["TP_FN_TN_FP"])
        assert float(x["row_se_pct"])==round(100*h["sensitivity"],1)
        assert float(x["row_sp_pct"])==round(100*h["specificity"],1)
        assert float(x["row_AUC"])==round(h["accuracy"],2)==round(h["binary_balanced_accuracy"],2)
        assert float(x["row_AUC"])!=round(a["ordinal_auc"],2)
    return {"number_of_verified_table_rows":len(rs),
      "full_scale_auc":a["ordinal_auc"],"tabulated_downstream_auc":float(rs[0]["row_AUC"]),
      "higher_point_accuracy":h["accuracy"],"two_value_empirical_auc_at_higher_working_point":h["binary_balanced_accuracy"]}

if __name__=="__main__":
    k=kunming(d["kunming"])
    print(json.dumps({"kunming":k,"meta":meta(d["chinese_meta"],k),"downstream":citations(d["downstream_tables"],k)},
      ensure_ascii=False,sort_keys=True,indent=2))
