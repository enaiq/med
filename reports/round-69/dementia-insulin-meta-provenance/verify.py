from pathlib import Path
import json, math
d=json.loads(Path(__file__).with_name("inputs.json").read_text())
sqrt,log=math.sqrt,math.log
z975=1.959963984540054
def stat(x,v):
    se=sqrt(v)
    z=x/se
    return dict(estimate=x,se=se,CI=[x-z975*se,x+z975*se],z=z,p=math.erfc(abs(z)/sqrt(2)))
def effect(row,kind):
    _,m,s,n,x,t,k=row
    if kind=="MD":return m-x,s*s/n+t*t/k
    df=n+k-2
    sd=sqrt(((n-1)*s*s+(k-1)*t*t)/df)
    g=(m-x)/sd*(1-3/(4*df-1))
    return g,(n+k)/(n*k)+g*g/(2*(n+k-3.94))
def pool(rows,kind,random=False):
    ev=[effect(r,kind) for r in rows]
    w=[1/v for x,v in ev]
    fixed=sum(x*a for (x,v),a in zip(ev,w))/sum(w)
    Q=sum(a*(x-fixed)**2 for (x,v),a in zip(ev,w))
    df=len(w)-1
    tau2=max(0,(Q-df)/(sum(w)-sum(a*a for a in w)/sum(w))) if random and df else 0.
    W=[1/(v+tau2) for x,v in ev]
    return dict(**stat(sum(x*a for (x,v),a in zip(ev,W))/sum(W),1/sum(W)),
                Q=Q,tau2=tau2,I2=max(0,1-df/Q) if Q>0 else 0,
                weights={r[0]:a/sum(W) for r,a in zip(rows,W)},
                rows={r[0]:stat(*a) for r,a in zip(rows,ev)})
# A two-sided unadjusted Pearson correlation test:
# Student-t on N-2 df; equivalently I_(1-r^2)((N-2)/2,1/2).
def beta_cf(a,b,x):
    C=1.
    D=1.-(a+b)*x/(a+1.)
    if abs(D)<1.e-300:D=1.e-300
    D=1./D; h=D
    for i in range(1,301):
        m=2*i
        for aa in (i*(b-i)*x/((a+m-1)*(a+m)), -(a+i)*(a+b+i)*x/((a+m)*(a+m+1))):
            D=1.+aa*D
            if abs(D)<1.e-300:D=1.e-300
            C=1.+aa/C
            if abs(C)<1.e-300:C=1.e-300
            D=1./D
            delta=D*C
            h*=delta
        if abs(delta-1)<1.e-13:return h
    raise ValueError((a,b,x))
def regularized_beta(a,b,x):
    if not x:return 0.
    if x==1:return 1.
    pre=math.exp(math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)+a*log(x)+b*math.log1p(-x))
    if x < (a+1)/(a+b+2): return pre*beta_cf(a,b,x)/a
    return 1-pre*beta_cf(b,a,1-x)/b
def Pearson(r,n):return regularized_beta((n-2)/2,.5,1-r*r)
def half_last(v):return .5*10**(-len(v.split(".")[-1]))
def rs(v):
    domain,n,r,p=v
    mx=int(n); r0=abs(float(r)); dr=half_last(r); p0=float(p); dp=half_last(p)
    def valid(n):
        return Pearson(r0+dr,n)<=p0+dp and Pearson(r0-dr,n)>=max(0,p0-dp)
    a=[n for n in range(3,401) if valid(n)]
    return dict(domain=domain,r=r,printed_P=p,possible_n_up_to_nmax=[n for n in a if n<=mx],
                minimum_n_for_rounding_window=min(a) if a else None, n_upper_bound=mx,
                most_favorable_minimum_P=Pearson(r0+dr,mx),max_n_at_printed_r_P=Pearson(r0,mx),
                window=[max(0,p0-dp),p0+dp])
def source_time_matches(row,key):
    _,m,s,n,c,t,k=row
    a=[m,s,c,t]
    return [n for n,v in d["craft2012_table2_ls_mean_se_not_sd_40IU_placebo"][key].items() if v==a]
F6,F7A,F7B=(d[x] for x in ("meta2022_figure6_ADAS_cog","meta2022_figure7A_ADCS_ADL","meta2022_figure7B_MMSE"))
Q=d["sniff_random_flows"]
x={}
x["figure7A_random_DL_from_exact_printed_input"]=pool(F7A,"SMD",True)
x["figure7A_fixed_from_same_printed_input"]=pool(F7A,"SMD")
x["figure7A_rows_nominal_vs_unique_trials"]=dict(nominal=[sum(r[i] for r in F7A) for i in (3,6)],
       unique_arms_from_visible_rows=[121+38,119+30], repeated_participants=38+30,
       explanation="Craft 2012 and Claxton 2013 two analyses of the same trial arms")
x["figure6_fixed_from_exact_printed_input"]=pool(F6,"SMD")
x["figure7B_fixed_from_exact_printed_input"]=pool(F7B,"MD")
x["transform_source_matches"]={"Fig6_Craft2012_adjusted_log_mean_AND_SE":source_time_matches(F6[-1],"ADAS-cog"),
                                "Fig7A_Craft2012_adjusted_log_mean_AND_SE":source_time_matches(F7A[-1],"ADCS-ADL")}
x["baseline_groups_source_exact_matches"]={n:list(row[1:])==d["craft2020_device2_source_table_baseline"][term]
          for n,row,term in [("Fig6",F6[1],"ADAS-cog"),("Fig7A",F7A[1],"ADL-MCI"),("Fig7B",F7B[0],"MMSE")]}
x["sniff_screening_arithmetic"]={"papertop_remaining":Q["overall_screened_as_printed"]-Q["overall_excluded_as_printed"],
          "primary_remaining":Q["primary_screened"]-Q["primary_excluded"],
          "reconstructed_primary_plus_secondary_exclusions":Q["primary_excluded"]+Q["secondary_screened"]-sum(Q["secondary_randomized"]),
          "randomized_primary_plus_secondary":sum(Q["primary_randomized"]+Q["secondary_randomized"])}
x["mri_corr_lower_bound"]=[rs(v) for v in d["mri2021_native_correlations"]]
assert x["transform_source_matches"]["Fig6_Craft2012_adjusted_log_mean_AND_SE"]==["6"]
assert x["transform_source_matches"]["Fig7A_Craft2012_adjusted_log_mean_AND_SE"]==["2","6"]
assert all(x["baseline_groups_source_exact_matches"].values())
print(json.dumps(x,ensure_ascii=False,indent=2))
