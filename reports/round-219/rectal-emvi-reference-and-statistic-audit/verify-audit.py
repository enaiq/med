"""R219: reproducibility from published aggregate material only."""
import json
from fractions import Fraction as F
from itertools import product
from math import sqrt
from pathlib import Path

D=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def kappa(mat):
    n=sum(sum(r) for r in mat)
    row=[sum(r) for r in mat]
    col=[sum(r[i] for r in mat) for i in range(len(mat))]
    po=F(sum(mat[i][i] for i in range(len(mat))),n)
    pe=F(sum(x*y for x,y in zip(row,col)),n*n)
    return po,(po-pe)/(1-pe)

def rates(mat,i):
    # One-vs-rest classification evaluation, row pathology, column MRI.
    n=sum(sum(r) for r in mat)
    tp=mat[i][i]
    fn=sum(mat[i])-tp
    fp=sum(r[i] for r in mat)-tp
    tn=n-tp-fn-fp
    return {"TP_FN_TN_FP":[tp,fn,tn,fp],"sensitivity":float(F(tp,tp+fn)),
            "specificity":float(F(tn,tn+fp)), "specificity_fraction":[tn,tn+fp],
            "accuracy":float(F(tp+tn,n))}

def li(x):
    m=x["table3_rows_pathology_columns_MRI"]
    assert sum(sum(r) for r in m)==x["EMVI_evaluated_n"]
    obs3,k3=kappa(m)
    # Collapse E1 and E2 in both margins without changing any evaluation units.
    m2=[[m[0][0],m[0][1]+m[0][2]],[m[1][0]+m[2][0],
       sum(m[i][j] for i in (1,2) for j in (1,2))]]
    obs2,k2=kappa(m2)
    assert obs3==F(*x["chinese_print_accuracy_fraction"])
    assert obs2==F(*x["english_print_accuracy_fraction"])
    assert round(float(k3),3)==float(x["print_kappa"])
    by_class={lab:rates(m,i) for i,lab in enumerate(x["labels"])}
    assert by_class["E0"]["specificity_fraction"]==x["class_specificity_E0_print_fraction"]
    assert round(100*by_class["E0"]["specificity"],1)==90.9
    assert float(x["class_specificity_E0_print_percent_text"])!=90.9
    for name,v in zip(x["labels"],x["class_accuracy_print_percent"]):
        assert round(100*by_class[name]["accuracy"],1)==float(v)
    return {"three_class_accuracy":float(obs3),"three_class_kappa":float(k3),
      "three_class_kappa_fraction":str(k3),"E0_vs_E1_E2_matrix":m2,"binary_accuracy":float(obs2),
      "binary_kappa":float(k2),"binary_kappa_fraction":str(k2),"one_vs_rest":by_class}

def ordinary_t(means,sd,n,pooled):
    na,nb=n
    if pooled:
        var=((na-1)*sd[0]**2+(nb-1)*sd[1]**2)/(na+nb-2)
        den=var*(F(1,na)+F(1,nb))
    else:
        den=sd[0]**2/na+sd[1]**2/nb
    return abs(float(means[0]-means[1]))/sqrt(float(den))

def duan(x):
    means=list(map(F,x["mean_diameter_cm"])); sd=list(map(F,x["diameter_SD_cm"]))
    n=x["n"]; e=F(1,200); point=float(x["t_diameter_print"])
    out={}
    for name, pooled in [("Welch",False),("equal_variance",True)]:
        low=ordinary_t([means[0]-e,means[1]+e],[u+e for u in sd],n,pooled)
        high=ordinary_t([means[0]+e,means[1]-e],[u-e for u in sd],n,pooled)
        center=ordinary_t(means,sd,n,pooled)
        out[name]={"center":center,"lower":low,"upper":high}
    assert out["Welch"]["upper"]<point<out["equal_variance"]["lower"]
    p=[float(100*F(v,k)) for v,k in zip(x["group_higher_T_counts"],n)]
    assert [round(v,2) for v in p]==list(map(float,x["group_higher_T_pct_print"]))
    out["published_t"]=point;out["stage_fractions_percent"]=p
    return out

def lv(x):
    p=x["n_path_positive"]; n=x["n_path_negative"]
    tp=x["n_joint_positive"]; fp=x["n_MRI_positive"]-tp
    m=[[tp,p-tp],[fp,n-fp]]
    _,k=kappa(m)
    assert round(float(k),3)==float(x["mri_pathology_kappa_print"])
    target=list(map(F,[x["joint_sensitivity_pct_print"],x["joint_specificity_pct_print"]]))
    tol=F(1,20)
    pts=[]
    for a,b in product(range(p+1),range(n+1)):
        if abs(100*F(a,p)-target[0])<=tol and abs(100*F(b,n)-target[1])<=tol:
            pts.append([a,p-a,b,n-b])
    assert pts==[[43,7,82,21]]
    acc=F(pts[0][0]+pts[0][2],x["n"])
    assert round(float(100*acc),1)==float(x["joint_accuracy_pct_print"])
    return {"mri_pathology_TP_FN_TN_FP":[tp,p-tp,n-fp,fp],"mri_pathology_kappa":float(k),
      "candidate_joint_TP_FN_TN_FP":pts,"joint_working_point_accuracy":float(acc)}

if __name__=="__main__":
    print(json.dumps({k:f(D[k]) for k,f in (("li",li),("duan",duan),("lv",lv))},indent=2,ensure_ascii=False,sort_keys=True))
