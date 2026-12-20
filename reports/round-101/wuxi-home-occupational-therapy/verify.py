#!/usr/bin/env python3
"""Published aggregate checks. No participant-level reconstruction."""
import itertools
import json
from decimal import Decimal, ROUND_HALF_EVEN, ROUND_HALF_UP
from fractions import Fraction
from math import comb, erfc, sqrt
from pathlib import Path

x = json.loads(Path(__file__).with_name("inputs.json").read_text())
Z = 1.959963984540054
R = lambda y: round(y, 10)
half = Fraction(1,200)
N = x["complete_n"]

def mean_numerators(n, mean, grid):
    lo = n*(Fraction(mean)-half)/grid
    hi = n*(Fraction(mean)+half)/grid
    return [s for s in range(int(lo)-1,int(hi)+2) if lo<=s<=hi]

def moment_options(n,mean,sd,grid=1,delta=half,population=False):
    out=[]
    for S0 in mean_numerators(n,mean,grid):
        SS=Fraction(S0*S0,n)
        if sd is None:
            # Original bathing and grooming scale cap (5) with printed mean at cap.
            if S0*grid == n*5: out.append([S0*grid,5*5*n,0.0])
            continue
        a=max(Fraction(0),Fraction(sd)-delta)/grid
        b=(Fraction(sd)+delta)/grid
        d=n if population else n-1
        low,high = SS+d*a*a,SS+d*b*b
        for Q0 in range(int(low)-1,int(high)+2):
            if low<=Q0<=high and (Q0-S0)%2==0:
                out.append([S0*grid,Q0*grid*grid,sqrt(float((Q0-SS)/d))*grid])
    return out

def t_stat(a,b,n=N,pooled=True):
    if pooled:
        den=sqrt(((n[0]-1)*a[2]**2+(n[1]-1)*b[2]**2)/(sum(n)-2)*(1/n[0]+1/n[1]))
    else:
        den=sqrt(a[2]**2/n[0]+b[2]**2/n[1])
    return (a[0]/n[0]-b[0]/n[1])/den

def t_with_rounding(cand_t, printed):
    return abs(cand_t-float(printed))<0.000500000001

def rounded(s, places, mode):
    return Decimal(str(s)).quantize(Decimal(1).scaleb(-places),rounding=mode)

def round_diff(sd,printed):
    return {label:str(rounded(rounded(sd,3,mode),2,mode))
            for label,mode in [("double_half_up",ROUND_HALF_UP),("double_half_even",ROUND_HALF_EVEN)]}

def score_totals():
    totals=[]
    for scale,table in x["tables"].items():
        grid=5 if scale=="MBI" else 1
        for j,a in itertools.product(range(3),range(2)):
            n=N[a]
            vals=[]
            for f,rows in table.items():
                possible=mean_numerators(n,rows[j][2*a],grid)
                assert len(possible)==1
                vals.append((f,possible[0]*grid))
            total=dict(vals).pop("total")
            sum_parts=sum(value for f,value in vals if f!="total")
            totals.append([scale,x["times_months"][j],a,n,sum_parts,total,sum_parts==total])
    return totals

def review_table():
    out={}
    for scale,table in x["tables"].items():
        grid=5 if scale=="MBI" else 1
        hits={"direct_sample_pooled":0,"direct_sample_welch":0,"SD_tolerance_0.01_pooled":0}
        exceptions=[]
        for field,rows in table.items():
            for j,w in enumerate(rows):
                A=[moment_options(N[a],*w[2*a:2*a+2],grid) for a in range(2)]
                F=[moment_options(N[a],*w[2*a:2*a+2],grid,delta=Fraction(1,100)) for a in range(2)]
                passes=lambda arrays,pool:[
                    (a,b,t_stat(a,b,pooled=pool))
                    for a,b in itertools.product(*arrays) if t_with_rounding(t_stat(a,b,pooled=pool),w[4])]
                main=passes(A,True)
                welch=passes(A,False)
                close=passes(F,True)
                hits["direct_sample_pooled"]+=bool(main)
                hits["direct_sample_welch"]+=bool(welch)
                hits["SD_tolerance_0.01_pooled"]+=bool(close)
                if not main:
                    assert len(close)==1
                    a,b,t=close[0]
                    discrepancies=[]
                    for arm,sol in enumerate([a,b]):
                        if not A[arm]:
                            printed=w[2*arm+1]
                            ans=round_diff(sol[2],printed)
                            discrepancies.append({
                                "arm":["T","C"][arm], "printed_SD":printed, "inferred_sample_SD":R(sol[2]),
                                "integer_sum":sol[0],"integer_sum_squares":sol[1],
                                "single_rounded":str(rounded(sol[2],2,ROUND_HALF_UP)),
                                "double_rounding":ans,
                                "double_rounding_explains":any(Decimal(v)==Decimal(printed) for v in ans.values()),
                                "population_SD_compatibility":bool(moment_options(N[arm],*w[2*arm:2*arm+2],grid,population=True)),
                                "unit_1_sample_compatibility":bool(moment_options(N[arm],*w[2*arm:2*arm+2],1))
                            })
                    exceptions.append({"field":field,"months":x["times_months"][j],"printed_t":w[4],
                                       "inferred_pooled_t":R(t),"discrepancies":discrepancies})
        out[scale]={"rows":sum(map(len,table.values())),"grid":grid,"hits":hits,"exceptions":exceptions}
    return out

def wilson(p,n):
    k=Z*Z/n
    c=(p+k/2)/(1+k)
    d=Z*sqrt((p*(1-p)+k/4)/n)/(1+k)
    return c-d,c+d

def pair(n,e):
    p,q=Fraction(e[0],n[0]),Fraction(e[1],n[1])
    r=p-q
    se=sqrt(float(p*(1-p)/n[0]+q*(1-q)/n[1]))
    pp,qq=wilson(float(p),n[0]),wilson(float(q),n[1])
    nw=(float(r)-sqrt((float(p)-pp[0])**2+(qq[1]-float(q))**2),
        float(r)+sqrt((pp[1]-float(p))**2+(float(q)-qq[0])**2))
    w=(float(r)-Z*se,float(r)+Z*se)
    return {"RD":R(float(r)),"NNT":R(1/float(r)),
         "RD_wald_95":list(map(R,w)),"NNT_wald_95":[R(1/w[1]),R(1/w[0])] if w[0]>0 else None,
         "RD_newcombe_95":list(map(R,nw)),"NNT_newcombe_95":[R(1/nw[1]),R(1/nw[0])] if nw[0]>0 else None}

def boot(n,e,pr):
    p,q=e[0]/n[0], e[1]/n[1]
    arrays=[[(i,comb(m,i)*(rate**i)*((1-rate)**(m-i))) for i in range(m+1)]
            for m,rate in zip(n,[p,q])]
    vals=sorted((Fraction(i,n[0])-Fraction(j,n[1]),a*b)
                for (i,a),(j,b) in itertools.product(*arrays))
    qu=[]
    for quantile in [.025,.975]:
        c=0
        for a,pmf in vals:
            c+=pmf
            if c>=quantile:
                qu.append(float(a));break
    lower,upper=qu
    framed=lambda lo,hi:sum(prob for r,prob in vals if 1/hi<=float(r)<=1/lo)
    return {"RD_bootstrap_equal_tail_95":list(map(R,qu)),"NNT_reciprocal_bootstrap_95":[R(1/upper),R(1/lower)],
        "bootstrap_probability_within_printed_NNT":R(framed(pr[1],pr[2])),
        "bootstrap_probability_within_maximally_rounded_printed_NNT":R(framed(pr[1]-.05,pr[2]+.05))}

def e_from_whole(p,n):
    return [k for k in range(n+1) if Fraction(2*p-1,2)<=100*Fraction(k,n)<=Fraction(2*p+1,2)]

def check_indirect_graff():
    primary=x["graff_clinical"]
    out={}
    for name,c in primary["reported"].items():
        ns=primary["two_arm_itt_n"]
        A=[e_from_whole(ra,n) for ra,n in zip(c["pct"],ns)]
        out[name]={"candidate_successes_under_shared_ITT_denominators":A}
        if all(len(s)==1 for s in A):
            es=tuple(a[0] for a in A)
            out[name]["ordinary_binomial"]=pair(ns,es)
    return out

def pearson_2x2(a,b,c,d):
    n=a+b+c+d
    D=(a+b)*(c+d)*(a+c)*(b+d)
    t=n*(a*d-b*c)**2/D
    ty=n*max(0,abs(a*d-b*c)-n/2)**2/D
    return {"pearson_chi2":R(t),"pearson_P_df1":R(erfc(sqrt(t/2))),
         "yates_chi2":R(ty),"yates_P_df1":R(erfc(sqrt(ty/2)))}

def fisher_2s(a,b,c,d):
    n=a+b+c+d
    t=a+b; k=a+c
    den=comb(n,t)
    freqs=[(x,comb(k,x)*comb(n-k,t-x)) for x in range(max(0,t-n+k),min(t,k)+1)]
    pnum=dict(freqs)[a]
    return R(sum(v for _,v in freqs if v<=pnum)/den)

def paired_t_checks():
    n=x["later_B"]["n"]["complete"][0]
    out={}
    for arm,rows in x["later_B"]["within_group_table4"].items():
        out[arm]={}
        for key,(m0,s0,m1,s1,t) in rows.items():
            d=abs(m1-m0)
            smax=s0+s1+.01
            smin=max(0,abs(s0-s1)-.01)
            tlo=max(0,d-.01)*sqrt(n)/smax
            thi=(d+.01)*sqrt(n)/smin if smin else None
            implied=d*sqrt(n)/abs(t)
            t_hi=abs(t)+.0005
            t_l=abs(t)-.0005
            out[arm][key]={"printed_t":t,"conservative_t_magnitude_min":R(tlo),
               "conservative_t_magnitude_max":R(thi) if thi is not None else None,
               "required_SD_for_change_at_printed_t":R(implied),
               "largest_possible_SD_for_change_rounded_inputs":R(smax),
               "compatible":t_hi>=tlo and (thi is None or t_l<=thi),
               "maximum_n_to_achieve_printed_magnitude_even_with_max_change_SD":
                 int((t_hi*smax/max(1e-12,d-.01))**2)}
    return out

def paired_adherence():
    n=x["later_B"]["n"]["complete"][1]
    k0,k1=x["later_B"]["adherence_T3_T6"]
    rows=[]
    for u in range(max(0,k0+k1-n),min(k0,k1)+1):
        g,l=k1-u,k0-u
        k=g+l
        p=min(1,2*sum(comb(k,i) for i in range(min(g,l)+1))/2**k)
        rows.append({"positive_both":u,"gain":g,"loss":l,"mcnemar_chi2_uncorrected":R((g-l)**2/k),
                     "mcnemar_P_exact_two_sided":R(p)})
    independent=pearson_2x2(k0,n-k0,k1,n-k1)
    independent["fisher_P_exact_two_sided"]=fisher_2s(k0,n-k0,k1,n-k1)
    return {"same_pairs":rows,"treating_two_visits_as_independent":independent}

def compatible_treated_age_overlap():
    a,b=map(x["comparison_mainland_recruitment"].get,("A","B"))
    n,m=a["treated_n_complete"],b["treated_n_complete"]
    ma,sa=a["treated_age_mean_sd"]; mb,sb=b["treated_age_mean_sd"]
    small_gap=abs(mb-ma)-.01
    allowed={}
    for max_age_difference in [0,1]:
        upper=0
        sums=[]
        for k in range(1,min(n,m)+1):
            wiggle=(sa+.005)*sqrt((n-1)*(n-k)/(n*k))+(sb+.005)*sqrt((m-1)*(m-k)/(m*k))
            ok=wiggle+max_age_difference>=small_gap
            if ok: upper=k
            sums.append([k,R(wiggle+max_age_difference),ok])
        allowed[str(max_age_difference)]={"necessary_condition_upper_overlap":upper,
                  "max_compatible_and_next":sums[upper-1:upper+1]}
    return {"age_difference_low_after_printed_rounding":R(small_gap),"bounded_individual_age_change":allowed}

B=x["later_B"]
paired=paired_t_checks()
adher_b=paired_adherence()
sex=pearson_2x2(*(B["baseline_sex_counts_C_T"][0]+B["baseline_sex_counts_C_T"][1]))
sex["printed_chi_P"]=B["baseline_sex_printed_chi_P"]
age_bound=compatible_treated_age_overlap()
b_signs=[]
for k,ts in B["between_groups_table4_C_minus_T_printed"].items():
    for j in range(2):
        row=2*j
        m0=B["within_group_table4"]["C"][k][row]
        m1=B["within_group_table4"]["T"][k][row]
        if (m0-m1)*ts[j]<0 and abs(m0-m1)>.01:
            b_signs.append([k,j,m0,m1,ts[j]])
assert [k for arm,rows in paired.items() for k,v in rows.items() if not v["compatible"]]==["IADL"]
assert round(sex["yates_P_df1"],3)==.438 and round(sex["pearson_P_df1"],3)==.301
assert round(adher_b["treating_two_visits_as_independent"]["pearson_chi2"],3)==10.756
assert age_bound["bounded_individual_age_change"]["0"]["necessary_condition_upper_overlap"]==22
audit=review_table()
total_rows=score_totals()
assert len(total_rows)==18 and all(row[-1] for row in total_rows)
assert sum(a["hits"]["direct_sample_pooled"] for a in audit.values())==59
assert sum(a["hits"]["SD_tolerance_0.01_pooled"] for a in audit.values())==69
e=x["graff_economic"]
graff={**pair(e["n"],e["events"]),**boot(e["n"],e["events"],list(map(float,e["nnt"])))}
assert round(graff["NNT"],1)==2.8 and graff["bootstrap_probability_within_maximally_rounded_printed_NNT"]<0.5
baseline=x["baseline"]["dose_row"]
dose={"strict_direction_T_minus_C":"positive", "printed_t":baseline[4],
      "binary_5_10_subset_ordinary_t":R(t_stat(*[
          [5*n+4*5, 25*n+4*75, sqrt((25*n+4*75-(5*n+4*5)**2/n)/(n-1))]
          for n in N]))}
assert round(dose["binary_5_10_subset_ordinary_t"],3)==.093
adh=[[k,n] for n in range(1,35) for k in range(n+1) if
     str(rounded(100*k/n,2,ROUND_HALF_UP))==x["adherence"][0]]
adh_last=[[k,n] for n in range(1,35) for k in range(n+1) if
     str(rounded(100*k/n,2,ROUND_HALF_UP))==x["adherence"][1]]
assert adh==[[20,31]] and adh_last==[[28,31]]
out={"later_B_paired_t_checks":paired,"later_B_sex_table":sex,"later_B_adherence":adher_b,
     "later_B_between_t_sign_conflicts_C_minus_T":b_signs,"treated_age_overlap_bound":age_bound,
     "tables_3_to_5":audit,"domain_sum_checks":total_rows,
     "adherence_counts_max_34_per_arm":[adh,adh_last],"baseline_drug_t_direction":dose,
     "graff_2008_joint_response_exact":graff,"graff_2006_responder_checks":check_indirect_graff()}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
