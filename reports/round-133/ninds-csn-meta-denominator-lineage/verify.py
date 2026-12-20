#!/usr/bin/env python3
"""Reproduce the published aggregate diagnostic comparisons (offline)."""
import argparse
import json
from fractions import Fraction
from pathlib import Path

def rate(hit, n):
    return Fraction(hit, n) if n else None

def measures(cell):
    a, b, c, d = cell
    return (rate(a, a + c), rate(d, b + d), rate(a, a + b), rate(d, c + d))

def fits(rate_value, percent, half_pp):
    return rate_value is not None and abs(rate_value*100 - Fraction(str(percent))) <= half_pp

def find_compatible(ps, ns, printed_percents, half_pp):
    out = []
    for p in ps:
        for n in ns:
            for a in range(p + 1):
                if not fits(rate(a,p), printed_percents[0], half_pp):
                    continue
                for d in range(n + 1):
                    if not fits(rate(d,n), printed_percents[1], half_pp):
                        continue
                    cell = [a,n-d,p-a,d]
                    if all(fits(r,k,half_pp) for r,k in zip(measures(cell),printed_percents)):
                        out.append(cell)
    return out

def nearest_compose(sensitivity, specificity, p, n):
    a = int(Fraction(str(sensitivity))*p + Fraction(1,2))
    d = int(Fraction(str(specificity))*n + Fraction(1,2))
    return [a,n-d,p-a,d]

def details(cell):
    a,b,c,d=cell
    names = ("sensitivity","specificity","ppv","npv")
    return {"cells":cell, "class_denominators":[a+c,b+d], "n":sum(cell),
            "rates":{k:round(float(x),8) for k,x in zip(names,measures(cell)) if x is not None}}

def joint_model(rows, nodes):
    import numpy as np
    from numpy.polynomial.hermite import hermgauss
    from scipy.optimize import minimize
    from scipy.special import expit, logsumexp

    z,w=hermgauss(nodes)
    x,y=np.sqrt(2)*z[:,None],np.sqrt(2)*z[None,:]
    log_w=np.log(w[:,None])+np.log(w[None,:])-np.log(np.pi)
    tp,fp,fn,tn=np.asarray(rows).T[:,:,None,None]

    def objective(params):
        mu_se,mu_sp,log_sd_se,log_sd_sp,rho_param=params
        rho=np.tanh(rho_param)
        a=mu_se+np.exp(log_sd_se)*x
        b=mu_sp+np.exp(log_sd_sp)*(rho*x+np.sqrt(1-rho*rho)*y)
        q=tp*a-(tp+fn)*np.logaddexp(0,a)+tn*b-(tn+fp)*np.logaddexp(0,b)
        return -logsumexp(q+log_w,axis=(1,2)).sum()

    bounds=[(-7,7),(-7,7),(-13,2),(-13,2),(-6,6)]
    fits=[minimize(objective,[1.5,.8,-1,-1,r],method="L-BFGS-B",bounds=bounds,
                   options={"ftol":1e-13,"gtol":1e-7,"maxiter":750}) for r in (-1.,0.,1.)]
    choice=min(fits,key=lambda o:o.fun)
    assert choice.success, choice.message
    se,sp=map(float,expit(choice.x[:2]))
    return {"sensitivity":se, "specificity":sp, "lr_positive":se/(1-sp),
            "lr_negative":(1-se)/sp, "dor":se*sp/((1-se)*(1-sp)),
            "study_count":len(rows), "n":sum(map(sum,rows)),
            "profile_correlation_near_boundary":bool(abs(np.tanh(choice.x[4]))>.9999)}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--counts-only",action="store_true",
                    help="omit the NumPy/SciPy likelihood replication")
    args=ap.parse_args()
    path=Path(__file__).with_name("inputs.json")
    data=json.loads(path.read_text(encoding="utf-8"))
    ma,feng,lin,ox=(data[k] for k in ("china_meta","feng2021","lin2016","oxford2013"))
    src=ma["ninds_rows"]
    orig={r["source"]:r["cells"] for r in src}
    summary={"published_rows":{}, "lin_rounded_integer_test":{}, "feng_fig2b":{}, "oxford_same_cutoff":{}}
    for row in src:
        a,b,c,d=row["cells"]
        assert sum(row["cells"])==row["n"]
        summary["published_rows"][row["source"]]=details(row["cells"])|{"printed_se_sp":row["rates"]}
    assert sum(r["n"] for r in src)==ma["sample_figure"]

    p,n=lin["clinical_vci"],lin["clinical_other"]
    for v in lin["profiles"]:
        half=Fraction(lin["rounding_half_percentage_points"])
        exact=find_compatible([p],[n],v["percentages"],half)
        subgroup=find_compatible(range(1,p+1),range(1,n+1),v["percentages"],half)
        assert len(subgroup)==1
        summary["lin_rounded_integer_test"][v["tool"]]={"cutoff":v["cutoff"],
           "full_n_candidates":exact,"eligible_subsample_candidates":[details(a) for a in subgroup]}
    original_lin=summary["lin_rounded_integer_test"]["5-minute A"]["eligible_subsample_candidates"][0]["cells"]
    lin_q=lin["profiles"][2]["percentages"]
    lin_implied=nearest_compose(Fraction(lin_q[0])/100,Fraction(lin_q[1])/100,p,n)
    assert lin_implied==orig["lin2016"]
    summary["lin_published_fingerprint"]={"apply_original_percentages_to_parent_n":lin_implied,
        "apply_meta_printed_percentages_to_parent_n":nearest_compose(*src[2]["rates"],p,n)}

    feng_ma=[orig["feng2021"]]+[r["cells"] for r in ma["other_feng_rows"]]
    p,n=feng["ncse_pos"],feng["ncse_neg"]
    for v,row in zip(feng["figure_2b_profiles"],feng_ma):
        candidates=find_compatible([p],[n],v["se_sp_percent"],Fraction("0.005"))
        assert len(candidates)==1
        c=candidates[0]
        doubled=[c[0],2*c[1],c[2],2*c[3]]
        assert doubled==row
        summary["feng_fig2b"][v["tool"]]={"cutoff":v["cutoff"],"source_auc":v["auc"],
                    "original_candidates":[details(c)],"ma_row":row,"doubled_negative_cells":doubled}
    original_feng=summary["feng_fig2b"]["NINDS-CSN 5-min/12"]["original_candidates"][0]["cells"]

    p=ox["clinically_any_mci"]
    n=ox["n_with_telephone_and_battery"]-p
    multi=ox["clinically_multi_mci"]
    n_multi=ox["n_with_telephone_and_battery"]-multi
    p0,n0=p,n
    for j,v in enumerate(ox["source_table_rows"]):
        if v["target"]=="multi-domain MCI":
            p,n=multi,n_multi
        else:
            p,n=p0,n0
        candidates=find_compatible([p],[n],v["percentages"],Fraction("0.5"))
        assert len(candidates)==1
        key=("ordinary_any_mci","multi_domain_mci","tics_m_control","t_moca_22_control")[j]
        summary["oxford_same_cutoff"][key]={"tool":v["tool"],"cutoff":v["cutoff"],
                    "printed_percentages":v["percentages"],"candidates":[details(c) for c in candidates]}
    ox_any=summary["oxford_same_cutoff"]["ordinary_any_mci"]["candidates"][0]["cells"]
    ox_multi=summary["oxford_same_cutoff"]["multi_domain_mci"]["candidates"][0]["cells"]
    ox_implied=nearest_compose(*src[4]["rates"],p0,n0)
    assert orig["oxford2013"]==ox_implied
    summary["oxford_published_fingerprint"]={"apply_multi_percentages_to_any_mci_denominators":ox_implied}
    for control,ref in zip(ma["other_oxford_rows"],("tics_m_control","t_moca_22_control")):
        assert summary["oxford_same_cutoff"][ref]["candidates"][0]["cells"]==control["cells"]

    a=list(orig.values())
    b=a[:]
    b[0], b[2], b[4]=original_feng,original_lin,ox_any
    c=b[:]
    c[4]=ox_multi
    scenarios={"published_cells":a,"original_compatible_any_mci":b,
        "original_compatible_multidomain_mci":c,
        "original_compatible_any_mci_without_moca_reference_study":b[:-1]}
    summary["scenario_sample_totals"]={name:sum(map(sum,rows)) for name,rows in scenarios.items()}
    if not args.counts_only:
        pooled={}
        for name,rows in scenarios.items():
            v=joint_model(rows,80)
            small=joint_model(rows,40)
            assert abs(v["sensitivity"]-small["sensitivity"])<0.0002
            assert abs(v["specificity"]-small["specificity"])<0.0002
            pooled[name]={k:round(val,4) if isinstance(val,float) else val for k,val in v.items()}
            pooled[name]["fit_close_at_40_and_80_nodes"]=True
            if name=="published_cells":
                pp=ma["published_pooled"]
                digits={"sensitivity":2,"specificity":2,"lr_positive":1,"lr_negative":2,"dor":0}
                pooled[name]["matches_published_precision"]={
                    k:round(v[k],d)==float(pp[k]) for k,d in digits.items()}
                assert all(pooled[name]["matches_published_precision"].values())
        summary["bivariate_binomial_logit_normal_scenarios"]=pooled
    print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
