#!/usr/bin/env python3
"""Offline reproduction from published anonymous aggregates; stdlib only."""
import json, math
from fractions import Fraction as F
from pathlib import Path

def display(x, d=6):
    return round(float(x), d)

def window(s):
    delta=F(1, 2*10**len(s.split(".")[-1]))
    return F(s)-delta, F(s)+delta

def integers(l, u):
    return range(math.ceil(l), math.floor(u)+1)

def rate_hits(s, n):
    l,u=window(s)
    return [x for x in integers(l*n/100,u*n/100) if 0<=x<=n]

def admissible_hist(n, mean, sd, constraints):
    # In each score class j there are c[j] anonymous respondents. Traverse
    # high integer scores first. At score 1, n and sum fix c[0] and c[1].
    # Keep only the public mean/SD/cutoff cells inside closed rounding bins.
    out=set()
    mi,ma=window(mean); si,sa=window(sd)
    for total in integers(n*mi,n*ma):
        square_min=(n-1)*si**2+F(total*total,n)
        square_max=(n-1)*sa**2+F(total*total,n)
        qmin,qmax=math.ceil(square_min),math.floor(square_max)
        def visit(k, r, s, q, descending):
            if r<0 or s<0 or s>k*r or q>qmax or q+k*s<qmin:
                return
            if k in constraints and r!=constraints[k]:
                return
            if k==1:
                counts=(r-s,s,*reversed(descending))
                if qmin <= q+s <= qmax and all(sum(counts[:z+1])==v for z,v in constraints.items()):
                    out.add(counts)
                return
            lo=max(0,s-(k-1)*r)
            hi=min(r,s//k,(qmax-q)//(k*k))
            for c in range(lo,hi+1):
                visit(k-1,r-c,s-c*k,q+c*k*k,descending+(c,))
        visit(6,n,total,0,())
    return sorted(out)

def auc_twice_pairs(negative, positive):
    # Disease-positive = lower score. Ties contribute one half.
    return sum(y*(x+2*sum(negative[i+1:])) for i,(x,y) in enumerate(zip(negative,positive)))

def main():
    x=json.loads(Path(__file__).with_name("inputs.json").read_text())
    groups=x["groups"]; n=[p["n"] for p in groups]
    roc=x["roc_table"]
    counts=[]
    for row in roc:
        cells=[]
        for j,(auc,cut,sens,spec) in enumerate(row):
            a,b=rate_hits(sens,n[j+1]),rate_hits(spec,n[j])
            assert len(a)==len(b)==1,(j,a,b)
            cells.append({"cutoff":cut,"TP":a[0],"TN":b[0]})
        counts.append(cells)
    same_cuts=[]
    for k,row in enumerate(counts):
        for j in range(2):
            if row[j]["cutoff"]==row[j+1]["cutoff"]:
                s=row[j]["TP"]+row[j+1]["TN"]
                assert s==n[j+1]
                same_cuts.append([x["roc_row_order"][k],row[j]["cutoff"],row[j]["TP"],row[j+1]["TN"],s])

    dm=[]
    for group in groups:
        g=group["n"]; vals=group["means"]
        whole=integers(*(v*g for v in window(vals[0])))
        parts=[integers(*(v*g for v in window(t))) for t in vals[1:]]
        assert whole and all(parts)
        lo=max(whole.start,sum(a.start for a in parts)); hi=min(whole.stop-1,sum(a.stop-1 for a in parts))
        assert lo<=hi
        dm.append({"group":group["label"],"total_minus_displayed_domain_sum":display(F(vals[0])-sum(map(F,vals[1:]))),"compatible_integer_total_sum_count":hi-lo+1})

    kk=x["roc_row_order"].index("construction"); construction={}
    for shift in (0,-1):
        bins=[{} for _ in groups]
        for j,c in enumerate(counts[kk]):
            k=c["cutoff"]+shift
            bins[j][k]=n[j]-c["TN"]
            bins[j+1][k]=c["TP"]
        hist=[admissible_hist(t["n"],t["means"][3],t["construction_sd"],b)
              for t,b in zip(groups,bins)]
        pairs=[]; prev={u:1 for u in hist[0]}
        for j,(neg,pos) in enumerate(zip(hist,hist[1:])):
            low,high=window(roc[kk][j][0]); d=2*n[j]*n[j+1]
            lo,hi=math.ceil(low*d),math.floor(high*d)
            compatible=0; cur={}
            for p in pos:
                for q in neg:
                    if lo<=auc_twice_pairs(q,p)<=hi:
                        compatible+=1
                        cur[p]=cur.get(p,0)+prev.get(q,0)
            pairs.append(compatible)
            prev=cur
        construction["inclusive_printed_cutoff" if shift==0 else "strict_printed_cutoff"]={
            "histogram_candidate_counts":[len(h) for h in hist],
            "adjacent_compatible_auc_pair_counts":pairs,
            "four_group_compatible_chains":sum(prev.values())
        }
    assert construction["inclusive_printed_cutoff"]["four_group_compatible_chains"]>0
    assert construction["strict_printed_cutoff"]["four_group_compatible_chains"]==0
    
    case_sub=x["mci_subtypes"]; a=case_sub["amnestic"]; other=case_sub["nonamnestic"]
    assert a+other==n[1]
    memory=counts[-1]
    sens=memory[0]["TP"]; spec=memory[1]["TN"]
    alo,ahi=window(roc[-1][1][0])
    subgroup={"mci_vs_mild_ad_memory_pooled_TN_and_n":[spec,n[1]],
              "hypothetical_amnestic_only_specificity_count_range":[spec-other,spec,a],
              "hypothetical_amnestic_only_specificity_pct_range":[display(100*F(spec-other,a)),display(100*F(spec,a))],
              "normal_vs_mci_memory_pooled_TP_and_n":[sens,n[1]],
              "hypothetical_amnestic_only_sensitivity_count_range":[sens-other,sens,a],
              "hypothetical_amnestic_only_empirical_auc_wide_bounds":[display((n[1]*alo-other)/a),display(n[1]*ahi/a)]}
    gx=x["review_guo_c14_figure2"]
    gs=[]
    for edu,nd,nc,c,sens,spec in gx["rows"]:
        sl,sh=window(sens); pl,ph=window(spec)
        a=list(integers(sl*nd,sh*nd)); b=list(integers(pl*nc,ph*nc))
        assert len(a)==len(b)==1
        gs.append([edu,a[0],nd,b[0],nc])
    gs_out={"subgroup_counts_success_and_denominator":gs}
    for kind,k,nk in (("Se",1,2),("Sp",3,4)):
        success=sum(g[k] for g in gs); total=sum(g[nk] for g in gs)
        logodds=math.log(success/(total-success))
        se=math.sqrt(1/success+1/(total-success))
        calc=[success/total,*[1/(1+math.exp(-logodds-z*se)) for z in (-1.959963984540054,1.959963984540054)]]
        assert all(float(window(v)[0])<=q<=float(window(v)[1]) for q,v in zip(calc,gx["pooled"][kind]))
        gs_out[kind]={"success_and_denominator":[success,total],"pooled_binomial_logit_and_CI95":list(map(display,calc))}
    px=x["pdd_bibliography_check"]
    pn=px["diagnostic_article_case_n"]; nn=px["diagnostic_article_comparator_n"]
    results=px["diagnostic_article_results_pct"]; abstract=px["diagnostic_article_abstract_pct"]
    def fits(value,a,b):
        if not b:
            return False
        low,high=window(value)
        return low<=F(100*a,b)<=high
    def feasible_sizes(pct,cap,case_cap=None,control_cap=None):
        sizes=set()
        for p in range(1,min(cap-1,case_cap or cap-1)+1):
            for na in range(1,min(cap-p,control_cap or cap-p)+1):
                for tp in rate_hits(pct[0],p):
                    for tn in rate_hits(pct[1],na):
                        fp=na-tn; fn=p-tp
                        if fits(pct[2],tp,tp+fp) and fits(pct[3],tn,tn+fn):
                            sizes.add((p,na))
        return sorted(sizes)
    free=feasible_sizes(results,pn+nn)
    within=feasible_sizes(results,pn+nn,pn,nn)
    ab=feasible_sizes(abstract,pn+nn)
    assert px["review_printed_pair_pct"]==results[:2]
    assert free==[(27,58)] and not within and not ab
    pdd={"printed_pair_matches_2008_body":True,
         "body_Se_Sp_integer_candidates_using_fixed_reported_n":[rate_hits(results[0],pn),rate_hits(results[1],nn)],
         "body_four_rate_denominator_pairs_n_at_most_92":free,
         "body_four_rate_denominator_pairs_within_reported_each_n":within,
         "abstract_four_rate_denominator_pairs_n_at_most_92":ab}
    p_comp=x["roc_body_mild_vs_moderate_memory_comparisons"]
    alpha=F(x["alpha"])
    out={"public_group_n":n,"public_total_n":sum(n),"all_sensitivity_specificity_cells_compatible":2*sum(map(len,counts)),
         "same_cutoff_complement_controls":same_cuts,
         "domain_total_positive_controls":dm,
         "construction_histogram_checks":construction,
         "case_mix_sensitivity_bounds":subgroup,
         "domestic_pdd_reference_and_rate_grid":pdd,
         "review_guo_c14_positive_controls":gs_out,
         "body_comparisons_below_printed_alpha":[[row[0],float(row[-1])] for row in p_comp if F(row[-1])<alpha],
         "four_test_simple_bonferroni_for_printed_0_005":display(4*F(p_comp[-1][-1]))}
    print(json.dumps(out,indent=2,ensure_ascii=False))

if __name__=="__main__":
    main()
