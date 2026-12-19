"""Verify Zhong (2025) published clinical classification margins and all possible paired tests."""
from pathlib import Path
from fractions import Fraction as F
import json
import math
import sys
import zipfile
import xml.etree.ElementTree as ET

data=json.loads(Path(__file__).with_name("cells.json").read_text(encoding="utf-8"))
fig=data["figure2"]; supp=data["published_supplements"]; cohorts=data["source_cohorts"]

def printed(a,b,disp):
    n=len(disp.split(".",1)[1]) if "." in disp else 0
    return b>0 and abs(F(a,b)-F(disp))<=F(1,2*10**n)

def nums(n,val):
    return [m for m in range(n+1) if printed(m,n,val)]

def unique(ls):
    assert len(ls)==1,ls
    return ls[0]

def rows(c):
    tp,fp,tn,fn=c
    return ([tp,tp+fn],[tn,tn+fp],[tp,tp+fp],[tn,tn+fn],[tp+tn,sum(c)])

def rate(a,b):
    return round(100*a/b,6)

def out(c,ps,ns):
    tp,fp,tn,fn=c
    assert tp+fn==ps and tn+fp==ns
    return {"cells_TP_FP_TN_FN":c,
            **{lab:rate(x,y) for lab,(x,y) in zip(("sensitivity","specificity","PPV","NPV","accuracy"),rows(c))},
            "meets_triage_point_minimum":tp*10>=ps*9 and tn*4>=ns*3,
            "meets_confirmatory_point_minimum":tp*10>=ps*9 and tn*10>=ns*9,
            "F1":round(2*tp/(2*tp+fp+fn),6),"geometric_mean":round(math.sqrt((tp/ps)*(tn/ns)),6)}

def pair(old,new,n):
    cases=[]
    for both in range(max(0,old+new-n),min(old,new)+1):
        improve,loss=new-both,old-both
        d=improve+loss
        p=min(1,F(2*sum(math.comb(d,k) for k in range(min(improve,loss)+1)),2**d))
        cases.append([improve,loss,round(float(p),9)])
    return {"N":n,"correct_before_after":[old,new],
            "all_consistent_discordant_pairs_and_two_sided_exact_McNemar_p":cases,
            "p_range":[min(k[-1] for k in cases),max(k[-1] for k in cases)]}

def from_metrics(se,sp,ppv,npv,opa,p,n):
    tp=unique(nums(p,se))
    tn=unique(nums(n,sp))
    c=[tp,n-tn,tn,p-tp]
    for (x,y),d in zip(rows(c),[se,sp,ppv,npv,opa]):
        assert printed(x,y,d), (c,x,y,d)
    return c

def by_supp(file):
    ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    def label(el):
        return " ".join("".join(t.text or "" for t in el.findall(".//w:t",ns)).split())
    with zipfile.ZipFile(file) as z:
        d=ET.fromstring(z.read("word/document.xml"))
    tables=d.findall("./w:body/w:tbl",ns)
    printouts={}
    for i,k in [(6,"SCABI1"),(7,"SCABI2"),(8,"RCP")]:
        p,n=(cohorts[k][x] for x in ("positive","negative"))
        rs=[]
        for tr in tables[i-1].findall("./w:tr",ns)[1:]:
            cs=[label(td).split(" ")[0] for td in tr.findall("./w:tc",ns)]
            assay,auc,se,sp,ppv,npv,opa,cut,vr=cs
            c=from_metrics(se,sp,ppv,npv,opa,p,n)
            rs.append([assay,c])
        printouts["S"+str(i)]=rs
    return printouts

r={"figure_2A_labels_integer_compatibility":{},"figure_2B":{},"RCP":{},"S6_to_S8":{}}
for a,z in fig["SCABI1_A_training_labels"].items():
    r["figure_2A_labels_integer_compatibility"][a]={"published":z,"sensitivity_numerators_at_76":nums(76,z["sensitivity"]),"specificity_numerators_at_106":nums(106,z["specificity"])}
for a,cc in fig["SCABI2_B_numeric_labels"].items():
    r["figure_2B"][a]={"printed_pct_sum":sum(cc),"actual_cell_percentages":[rate(x,sum(cc)) for x in cc],**out(cc,31,47)}
for idx,a in enumerate(("pTau217","pTau217_Aβ42")):
    cn=fig["RCP_C_fixed_labeled"][idx];dn=fig["RCP_D_covariate_labeled"][idx]
    r["RCP"][a]={
        "C_fixed":out(cn,49,51),"D_covariate":out(dn,49,51),
        "paired_sensitivity":pair(cn[0],dn[0],49),
        "paired_specificity":pair(cn[2],dn[2],51),
        "paired_accuracy":pair(cn[0]+cn[2],dn[0]+dn[2],100),
        "C_fixed_removing_4_pTau217_missing_ranges":{
          "sensitivity":[rate(max(0,cn[0]-2),47),rate(min(47,cn[0]),47)],
          "specificity":[rate(max(0,cn[2]-2),49),rate(min(49,cn[2]),49)]
        }
    }
for key in ("S6_SCABI1","S7_SCABI2","S8_RCP"):
    z=cohorts[key.split("_",1)[1]]
    p,n=z["positive"],z["negative"]
    r["S6_to_S8"][key]={}
    for a,u,se,sp,ppv,npv,opa,cut in supp[key]:
        c=from_metrics(se,sp,ppv,npv,opa,p,n)
        r["S6_to_S8"][key][a]={"cutoff":cut,"AUC_as_printed":u,**out(c,p,n)}
guide=data["national_guideline_p1086"]
for a,u in guide["RCP_CSF_reference_AUC_as_printed"].items():
    assert u==r["S6_to_S8"]["S8_RCP"][a]["AUC_as_printed"]
r["guideline_RCP_AUC_check"]=guide["RCP_CSF_reference_AUC_as_printed"]
if len(sys.argv)>1:
    r={"formatted_calculations":r,"all_rows_direct_DOCX":by_supp(sys.argv[1])}
print(json.dumps(r,ensure_ascii=False,indent=2))
