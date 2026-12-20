#!/usr/bin/env python3
"""Recompute documented aggregate statistics and exact rounding bounds, offline."""
import json, math, itertools
from pathlib import Path
from fractions import Fraction
I=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
def r(x):
    return None if x is None else round(x,10)
def rr(xs):
    return [r(x) for x in xs]
def intersects(x,y):
    return max(x[0],y[0]) <= min(x[1],y[1]) + 1e-12
def band(x,half):
    return x-half,x+half

def betacf(a,b,x):
    """Continued fraction part of regularized incomplete beta."""
    tiny=1e-300
    def saf(v):
        return v if abs(v)>tiny else math.copysign(tiny,v)
    qab,qap,qam=a+b,a+1,a-1
    c=1.
    d=1./saf(1.-qab*x/qap)
    h=d
    for m in range(1,10001):
        m2=2*m
        v=m*(b-m)*x/((qam+m2)*(a+m2))
        d=1./saf(1.+v*d)
        c=saf(1.+v/c)
        h*=d*c
        v=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2))
        d=1./saf(1.+v*d)
        c=saf(1.+v/c)
        z=d*c
        h*=z
        if abs(z-1)<4e-15:
            return h
    raise ArithmeticError("incomplete beta did not converge")

def ibeta(a,b,x):
    if x<=0: return 0.
    if x>=1: return 1.
    z=math.exp(math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)+a*math.log(x)+b*math.log1p(-x))
    if x < (a+1)/(a+b+2):
        return z*betacf(a,b,x)/a
    return 1-z*betacf(b,a,1-x)/b

def pt(t,df):
    return ibeta(df/2,.5,df/(df+t*t))
def pr(rho,n):
    if abs(rho)>=1:
        return 0. if abs(rho)==1 else None
    return pt(abs(rho)*math.sqrt((n-2)/(1-rho*rho)),n-2)

def zhu():
    A=I["zhu_2015"]
    n1,n2=A["n"]
    rr_rows=[]
    for name,*vals in A["table2"]:
        for j,(v,p) in enumerate(zip(vals[::2],vals[1::2])):
            n=(n1,n2)[j%2]
            ph=max(0.,p-.0005),min(1.,p+.0005)
            d={"covariate":name,"paper_column":A["r_columns"][2*j+1],"n_if_complete":n,"r_print":v,"p_print":p}
            if abs(v)>1:
                x=v-int(v)
                p_box=sorted([pr(x-.0005,n),pr(x+.0005,n)])
                d.update({"r_in_unit_range":False,"counterfactual_fractional_part":r(x),"counterfactual_p":r(pr(x,n)),
                          "counterfactual_p_rounding_overlaps":intersects(p_box,ph),"counterfactual_p_box":rr(p_box)})
            else:
                p_box=sorted([pr(v-.0005,n),pr(v+.0005,n)])
                d.update({"r_in_unit_range":True,"pearson_p":r(pr(v,n)),"same_analysis_rounding_overlaps":intersects(p_box,ph)})
            rr_rows.append(d)
    tt=[]
    df=n1+n2-2
    h=A["descriptive_precision"]/2
    for name,a,s,b,t,t_print,p_print in A["table1"]:
        D=abs(a-b)
        S=lambda x,y:math.sqrt(((n1-1)*x*x+(n2-1)*y*y)/df*(1/n1+1/n2))
        W=lambda x,y:math.sqrt(x*x/n1+y*y/n2)
        def wdf(x,y):
            z=x*x/n1; w=y*y/n2
            return (z+w)**2/(z*z/(n1-1)+w*w/(n2-1))
        opts={}
        for label,se,ddf in [("pooled",S,df),("welch",W,wdf(s,t))]:
            x=D/se(s,t)
            xs=max(0,D-2*h)/se(s+h,t+h),(D+2*h)/se(s-h,t-h)
            opts[label]={"t":r(x),"p":r(pt(x,ddf)),"central_df":r(ddf),"t_rounding_bound":rr(xs),
                         "matches_printed_t_box":intersects(xs,band(t_print,.0005))}
        pbox=pt(t_print+.0005,df),pt(max(0,t_print-.0005),df)
        pboxdf=pt(t_print+.0005,df),pt(max(0,t_print-.0005),min(n1,n2)-1)
        tt.append({"measure":name,"printed_t":t_print,"printed_p":p_print,**opts,"p_based_on_printed_t_df69_bounds":rr(pbox),
                   "p_based_on_printed_t_df34_to_69_bounds":rr(pboxdf),
                   "printed_t_p_overlap_df34_to_69":intersects(pboxdf,(max(0.,p_print-.0005),p_print+.0005))})
    out=[]
    for grp,var,L,U,v,s in A["ranges"]:
        n=A["n"][A["order"].index(grp)]
        slo=v-h; shi=v+h
        def sm(low,hi):
            m=min(max((low+hi)/2,slo),shi)
            return math.sqrt(n/(n-1)*(m-low)*(hi-m))
        exact=sm(L,U); wide=sm(L-.5,U+.5)
        out.append({"group":grp,"measure":var,"n":n,"sd_print":s,
                    "sd_print_low":r(s-h),"upper_if_exact_endpoints":r(exact),
                    "upper_if_endpoints_rounded_to_integer":r(wide)})
    return {"table2_pairs":rr_rows,"table2_valid_pairs_agree_at_full_n":sum(x.get("same_analysis_rounding_overlaps",False) for x in rr_rows),
            "table2_valid_pairs":sum(x["r_in_unit_range"] for x in rr_rows),
            "table1":tt,"population_bounds":out}

def cholesky_logdet(A,d=0.):
    n=len(A)
    C=[[0.]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            x=A[i][j]+(d if i==j else 0.) - math.fsum(C[i][k]*C[j][k] for k in range(j))
            if i==j:
                if x<=0:
                    return None
                C[i][j]=math.sqrt(x)
            else:
                C[i][j]=x/C[j][j]
    return 2*math.fsum(math.log(C[k][k]) for k in range(n))

def inverse(R):
    n=len(R)
    V=[row.copy()+[float(i==j) for j in range(n)] for i,row in enumerate(R)]
    for i in range(n):
        j=max(range(i,n),key=lambda j:abs(V[j][i]))
        V[i],V[j]=V[j],V[i]
        d=V[i][i]
        V[i]=[z/d for z in V[i]]
        for j in range(n):
            if i!=j:
                k=V[j][i]
                V[j]=[x-k*y for x,y in zip(V[j],V[i])]
    return [x[n:] for x in V]
def kmo_and_bounds(R,h):
    n=len(R); G=inverse(R)
    pairs=list(itertools.combinations(range(n),2))
    Ns=sum(R[i][j]**2 for i,j in pairs)
    Ds=sum(G[i][j]**2/(G[i][i]*G[j][j]) for i,j in pairs)
    point=Ns/(Ns+Ds)
    eps=(n-1)*h
    tau=eps*max(sum(abs(x) for x in row) for row in G)
    if tau>=1:
        return point,None,tau
    ranges={}
    for i in range(n):
        for j in range(i,n):
            linear=h*sum(abs(G[i][k]*G[l][j]+G[i][l]*G[k][j]) for k,l in pairs)
            rest=math.sqrt(G[i][i]*G[j][j])*tau*tau/(1-tau)
            w=linear+rest
            ranges[i,j]=(G[i][j]-w,G[i][j]+w)
    sq=lambda x,y:((0 if x*y<=0 else min(x*x,y*y)),max(x*x,y*y))
    low=sum(sq(R[i][j]-h,R[i][j]+h)[0] for i,j in pairs)
    high=sum(sq(R[i][j]-h,R[i][j]+h)[1] for i,j in pairs)
    dlow,dhigh=0.,0.
    for i,j in pairs:
        a,b=ranges[i,i]; c,d=ranges[j,j]
        if a<=0 or c<=0:
            return point,None,tau
        lo,hi=sq(*ranges[i,j])
        dlow+=lo/(b*d)
        dhigh+=hi/(a*c)
    return point,(low/(low+dhigh),high/(high+dlow)),tau

def bai():
    A=I["bai_2022"]
    n=A["n"]
    h=.0005
    ans=[]
    for elem in A["measures"]:
        lab=elem["name"]
        R=elem["correlations"]
        stars=elem["stars"]
        k=len(R)
        pairs=list(itertools.combinations(range(k),2))
        assert all(R[i][i]==1 for i in range(k))
        assert all(R[i][j]==R[j][i] and stars[i][j]==stars[j][i] for i,j in pairs)
        rs=[R[i][j] for i,j in pairs]
        rho=math.fsum(rs)/len(rs)
        a=lambda k,x:k*x/(1+(k-1)*x)
        ab=a(k,rho-h),a(k,rho+h)
        scalar=lambda k:n-1-(2*k+5)/6
        eps=(k-1)*h
        lo_det=cholesky_logdet(R,-eps)
        hi_det=cholesky_logdet(R,eps)
        det=cholesky_logdet(R)
        km,kmb,tau=kmo_and_bounds(R,h)
        hits=0
        for i,j in pairs:
            p=pr(R[i][j],n)
            mark=(1 if p<.01 else 0) if lab=="time" else (2 if p<.01 else 1 if p<.05 else 0)
            if mark==stars[i][j]:
                hits+=1
        row={"name":lab,"num_variables":k,"num_distinct_correlations":len(rs),
             "mean_r":r(rho),"correlation_range":rr([min(rs),max(rs)]),
             "standardized_alpha":r(a(k,rho)),"alpha_box":rr(ab),
             "alpha_print":elem["printed_standardized_alpha"],
             "alpha_print_compatible":intersects(ab,band(elem["printed_standardized_alpha"],h)),
             "KMO":r(km),"KMO_bound_if_certified":None if kmb is None else rr(kmb),
             "inverse_perturbation_norm_factor_bound":r(tau),
             "bartlett_n30":r(-scalar(k)*det),"bartlett_print":elem["printed_bartlett"],
             "bartlett_n30_lower":r(-scalar(k)*hi_det) if hi_det is not None else None,
             "bartlett_n30_upper":r(-scalar(k)*lo_det) if lo_det is not None else None,
             "significance_symbols_recomputed":hits,"retest":[
                 {"pair":A["positions"][i]+"-"+A["positions"][j],"r":R[i][j],"p":r(pr(R[i][j],n)),"paper_symbol":stars[i][j]}
                 for i,j in [(0,3),(4,7),(8,11)]]}
        # All fixed item subsets of the rounded published count matrix; n<=30.
        if lab=="correct":
            totals=0; lim=-math.inf; arg=None; alpha_sub=0; all_chol=True
            for k2 in range(2,k+1):
                eps2=(k2-1)*h
                for sel in itertools.combinations(range(k),k2):
                    S=[[R[i][j] for j in sel] for i in sel]
                    sd=cholesky_logdet(S,-eps2)
                    totals+=1
                    if sd is None:
                        all_chol=False
                    else:
                        z=-scalar(k2)*sd
                        if z>lim:
                            lim,arg=z,sel
                    pr2=math.fsum(R[i][j] for i,j in itertools.combinations(sel,2))/math.comb(k2,2)
                    if intersects((a(k2,pr2-h),a(k2,pr2+h)),band(elem["printed_standardized_alpha"],h)):
                        alpha_sub+=1
            row["subsets"]={"num":totals,"all_lower_matrices_spd":all_chol,
                            "max_bartlett_upper_n_at_most_30":r(lim) if all_chol else None,
                            "max_upper_arg":None if arg is None else [A["positions"][i] for i in arg],
                            "alpha_compatible_subsets":alpha_sub}
        ans.append(row)
    return ans

def integer_moment_options(n,m,s,h,L,U):
    "Necessary bounded integer moments for one rounded mean/SD; no observations enumerated."
    opts=[]
    for S in range(math.ceil(n*(m-h)-1e-9),math.floor(n*(m+h)+1e-9)+1):
        if not n*L<=S<=n*U: continue
        q,u=divmod(S,n)
        lowq=(n-u)*q*q+u*(q+1)**2
        k,res=divmod(S-n*L,U-L)
        highq=k*U**2+(n-k)*L**2+(L+res)**2-L**2
        a=max(lowq,math.ceil(S*S/n+(n-1)*(s-h)**2-1e-9))
        b=min(highq,math.floor(S*S/n+(n-1)*(s+h)**2+1e-9))
        for Q in range(a+(S-a)%2,b+1,2):
            opts.append((S,Q))
    return set(opts)

def chen():
    A=I["chen_2022"]; H=A["source_precision"]/2
    ans=[]
    for group in ["NC","AD"]:
        nt,n,m=A["group_sizes"][group]
        assert n+m==nt
        for name, (v,s), (a,b), (u,w) in zip(A["measures"],*A[group]):
            mu=(n*a+m*u)/nt
            def sd(x,y,delta):
                return math.sqrt(((n-1)*x*x+(m-1)*y*y+n*m/nt*delta*delta)/(nt-1))
            d=abs(a-u)
            sb=sd(b-H,w-H,max(0,d-2*H)),sd(b+H,w+H,d+2*H)
            vb=band(mu,H)
            con=min(a,u)-H,max(a,u)+H
            row={"group":group,"study_measure":name,"published_total_mean":v,"computed_full_n_mean":r(mu),
                 "full_n_mean_box":rr(vb),"full_n_mean_compatible":intersects(vb,band(v,H)),
                 "any_nonnegative_group_weights_box":rr(con),"any_nonnegative_weight_mean_compatible":intersects(con,band(v,H)),
                 "published_total_SD":s,"computed_full_n_sample_SD":r(sd(b,w,d)),"full_n_SD_box":rr(sb),
                 "full_n_SD_compatible":intersects(sb,band(s,H)),"identical_stratum_mean_and_SD":a==u and b==w}
            if name.endswith("_correct"):
                o0=integer_moment_options(nt,v,s,H,0,50)
                o1=integer_moment_options(n,a,b,H,0,50)
                o2=integer_moment_options(m,u,w,H,0,50)
                oc={(S1+S2,Q1+Q2) for S1,Q1 in o1 for S2,Q2 in o2}&o0
                row["compatible_necessary_aggregate_integer_moments"]=len(oc)
                # Contrast Q windows only at a common S; aggregate summaries, never example scores.
                def by_s(opts):
                    d={}
                    for S,Q in opts:
                        d.setdefault(S,[]).append(Q)
                    return d
                P=by_s({(S1+S2,Q1+Q2) for S1,Q1 in o1 for S2,Q2 in o2})
                T=by_s(o0)
                row["same_score_sum_square_bounds"]=[
                    [S,min(P[S]),max(P[S]),min(T[S]),max(T[S])] for S in sorted(P.keys() & T.keys())]
            ans.append(row)
    return ans

def zhang():
    A=I["zhang_2021_positive"]
    def counts(v,n):
        p=Fraction(str(v))
        h=Fraction(1,20)
        return [k for k in range(n+1) if p-h <= Fraction(100*k,n) <= p+h]
    out=[]
    for name,sea,spa,j in A["rows"]:
        se=counts(sea,A["n_cases"]); sp=counts(spa,A["n_controls"])
        assert len(se)==1 and len(sp)==1
        roundj=Fraction(str(j)); h=Fraction(1,2000)
        q=Fraction(se[0],A["n_cases"])+Fraction(sp[0],A["n_controls"])-1
        u=(Fraction(str(sea))+Fraction(str(spa)))/100-1
        out.append({"name":name,"case_successes":se[0],"control_successes":sp[0],"exact_integer_youden":r(float(q)),
                    "youden_from_printed_percentage":r(float(u)),"as_printed":j,
                    "exact_fraction_agrees_to_printed_precision":roundj-h<=q<=roundj+h})
    return out

def main():
    result={"bai_2022":bai(),"chen_2022":chen(),"zhang_2021_positive":zhang(),"zhu_2015":zhu()}
    assert all(not x["alpha_print_compatible"] for x in result["bai_2022"])
    assert result["bai_2022"][1]["subsets"]["num"]==4083
    assert result["bai_2022"][1]["subsets"]["all_lower_matrices_spd"]
    assert result["bai_2022"][1]["subsets"]["max_bartlett_upper_n_at_most_30"]<289.1365
    assert len([q for q in result["zhu_2015"]["table2_pairs"] if not q["r_in_unit_range"]])==2
    assert sum(1 for x in result["chen_2022"] if not x["any_nonnegative_weight_mean_compatible"])==4
    sc=[x for x in result["chen_2022"] if x.get("compatible_necessary_aggregate_integer_moments")==0]
    assert len(sc)==1 and (sc[0]["group"],sc[0]["study_measure"])==("NC","A_correct")
    assert all(row[2]<row[3] for row in sc[0]["same_score_sum_square_bounds"])
    print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2))
if __name__=="__main__":
    main()
