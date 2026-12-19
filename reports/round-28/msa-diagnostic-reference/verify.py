#!/usr/bin/env python3
"""Recreate MSA endpoint rates, subgroup counts, confidence intervals and paired tests."""
import json, math, sys
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent
D=json.loads((HERE/"inputs.json").read_text())
def rnd(x,digits):
    x=x*(10**digits)+F(1,2)
    return f"{(x.numerator//x.denominator)/(10**digits):.{digits}f}"
def pct(n,d): return rnd(F(100*n,d),1)
def nn(p,d):
    return [k for k in range(d+1) if pct(k,d)==p]
def mc(a,b):
    return min(F(1),F(2*sum(math.comb(a+b,k) for k in range(min(a,b)+1)),2**(a+b)))
def matched_marginals(a,b,n):
    return [(a-z,b-z) for z in range(max(0,a+b-n),min(a,b)+1)]
def wilsoncc(k,n):
    z=1.959963984540054; q=z*z
    def ends(p):
        m=p+q/(2*n)
        h=z*math.sqrt(p*(1-p)/n+q/(4*n*n))
        return (m-h)/(1+q/n),(m+h)/(1+q/n)
    return [0.0 if k==0 else 100*ends((k-.5)/n)[0],100.0 if k==n else 100*ends((k+.5)/n)[1]]
def paired_from_flow(c,cols,is_sens):
    n=[sum(row[i] for i in cols) for row in c]
    a,b=(n[0]+n[1],n[0]+n[2]) if is_sens else (n[2]+n[3],n[1]+n[3])
    dv=sum(n)
    return dict(n=dv,old_success=a,new_success=b,old_percent=pct(a,dv),new_percent=pct(b,dv),
                difference_pp=round(100*(b-a)/dv,9),discord_old_positive_new_negative=n[1],
                discord_old_negative_new_positive=n[2],p_exact=float(mc(n[1],n[2])),
                old_wilson_cc=wilsoncc(a,dv),new_wilson_cc=wilsoncc(b,dv))
def duration(part_key,tot,sums):
    a,b=("Disease duration <3 years","Disease duration ≥3 years")
    z=D["table2"]
    out=[]
    for n in range(1,tot):
        for k0 in nn(z[a][part_key]["2008"][0],n):
          for k1 in nn(z[a][part_key]["2022"][0],n):
            l0,l1=sums[0]-k0,sums[1]-k1
            if l0 in nn(z[b][part_key]["2008"][0],tot-n) and l1 in nn(z[b][part_key]["2022"][0],tot-n):
                out.append((n,tot-n,k0,k1,l0,l1))
    assert len(out)==1,out
    return out[0]
def subgroups(main):
    T=D["table2"]; G=D["table1"]; out={}
    for met,which,f in (("Sensitivity","positive","reference_probable"),("Specificity","negative","all_reference_nonprobable")):
      fn=main[f]
      ks=fn["old_success"],fn["new_success"]
      sizes={"Total patients":fn["n"],**G[which+"_group_sizes"]}
      d1,d2,k0,k1,l0,l1=duration(met,fn["n"],ks)
      sizes["Disease duration <3 years"]=d1; sizes["Disease duration ≥3 years"]=d2
      rates={}
      for label,n in sizes.items():
        row=T[label][met]
        a=nn(row["2008"][0],n)
        b=nn(row["2022"][0],n)
        remain=None
        if label=="MSA-P" and met=="Specificity":
          assert not a
          other=nn(T["MSA-C"][met]["2008"][0],sizes["MSA-C"])
          remain=ks[0]-other[0]
        assert len(b)==1 and (len(a)==1 or remain is not None)
        k=remain if remain is not None else a[0]; l=b[0]
        pshow=row["p"]
        dprob=lambda prob: prob<F(1,1000) if pshow.startswith("<") else rnd(prob,3)==pshow
        pairs=[pair for pair in matched_marginals(k,l,n) if dprob(mc(*pair))]
        rates[label]=dict(n=n,old_published_count_candidates=a,old_count_if_additive=k,new_count=l,
           old_recalculated_pct=pct(k,n),new_recalculated_pct=pct(l,n),published=row,
           old_wilson_cc=[round(x,6) for x in wilsoncc(k,n)],new_wilson_cc=[round(x,6) for x in wilsoncc(l,n)],
           paired_discordance_counts_matching_printed_p=pairs)
      # Complement strata must also be able to reproduce the actual pooled paired counts.
      admitted={}
      for a,b in (("MSA-P","MSA-C"),("Disease duration <3 years","Disease duration ≥3 years"),("Motor symptom onset","Autonomic symptom onset")):
        for key in ("old_count_if_additive","new_count"):
          assert rates[a][key]+rates[b][key]==rates["Total patients"][key]
        common=(fn["discord_old_positive_new_negative"],fn["discord_old_negative_new_positive"])
        if met=="Specificity": common=common[::-1] # subgroup pair functions count discordant TN, not positives
        joint=[]
        for i in rates[a]["paired_discordance_counts_matching_printed_p"]:
          for j in rates[b]["paired_discordance_counts_matching_printed_p"]:
            if tuple(x+y for x,y in zip(i,j))==common:
              joint.append([i,j])
        admitted[a+" | "+b]=joint
      out[met]=dict(by_subgroup=rates,compatible_joint_pairs=admitted)
    return out

def fanciulli():
    d=D["fanciulli"]
    z={}
    m,n=d["n_msa_p"],d["n_pd"]
    for key in ("oh20_10","oh30_15"):
      wanted=[str(t) for t in d[key]]
      solutions=[]
      for tp in range(m+1):
       for tn in range(n+1):
        fp,fn=n-tn,m-tp
        if not tp+fp or not tn+fn: continue
        measured=[rnd(100*F(a,b),0) for a,b in [(tp,m),(tn,n),(tp,tp+fp),(tn,tn+fn)]]
        if measured==wanted: solutions.append([tp,fn,tn,fp])
      assert len(solutions)==1
      z[key]=dict(tp_fn_tn_fp=solutions[0],rounded_percent=d[key])
    z["published_and_counterfactual_20_10_spec"]={}
    tp,fn,_,_=z["oh20_10"]["tp_fn_tn_fp"]
    for s in ("73","76"):
      z["published_and_counterfactual_20_10_spec"][s]=[
       dict(tn=tn,fp=n-tn,specificity=float(100*F(tn,n)),ppv=float(100*F(tp,tp+n-tn)),npv=float(100*F(tn,tn+fn)))
       for tn in range(n+1) if rnd(100*F(tn,n),0)==s]
    return z

def main():
    f=D["flow"]; c=f["cells"]; g=D["table1"]
    n0,exc,n1,lost,full=f["totals"]
    assert n0-exc==n1 and n1-lost==full==sum(map(sum,c))
    rates={
      "reference_probable":paired_from_flow(c,[0],True),
      "all_reference_nonprobable":paired_from_flow(c,[1,2,3,4],False),
      "reference_possible_only":paired_from_flow(c,[1],False),
      "reference_other_diagnoses_only":paired_from_flow(c,[2,3,4],False)}
    assert [rates["reference_probable"]["n"],rates["all_reference_nonprobable"]["n"]]==[484,103]
    mri=[]
    for row in g["mri"]:
      rt=dict(marker=row["marker"],percent_tests=[])
      assert row["published"][0][0]==sum(z[0] for z in row["published"][1:])
      for (k,p),n in zip(row["published"],[g["all"],g["positive"],g["mixed_negative"]]):
        a,b=F(p)-F(1,20),F(p)+F(1,20)
        rt["percent_tests"].append(dict(k=k,n=n,published=p,recalculated=pct(k,n),legal_n_if_missing=[i for i in range(k,n+1) if a<=F(100*k,i)<b]))
      mri.append(rt)
    selectors={}
    for k,v in D["cutoffs"].items():
        if not isinstance(v,str): continue
        selectors[k]=[m>=100 if v==">=100" else m>100 for m in [99,100,101]]
    z=dict(
      flow_reference_col_totals=[sum(row[cidx] for row in c) for cidx in range(5)],
      pooled_and_restricted= rates, subgroups=subgroups(rates),
      table1_mri_percentages=mri,fanciulli_primary_table_reconstruction=fanciulli(),pvr_values_ml=[99,100,101],pvr_component_only=selectors)
    out=json.dumps(z,ensure_ascii=False,indent=2)+"\n"
    if "--check" in sys.argv:
      assert (HERE/"results.json").read_text()==out
      print("OK: four clinical-reference strata; all paired cell counts, CIs, subgroup margins and PVR threshold logic")
    else: print(out,end="")
if __name__=="__main__":main()
