from fractions import Fraction as Q
from pathlib import Path
import json

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
a,b=d["SSL"],d["control"]
n,m=a["n"],b["n"]
S,H=a["smoking"],a["hypertension"]
s,h=b["smoking"],b["hypertension"]
x,y=S+s,H+h
N=n+m
eps=Q(1,2000)
def dec(q):
    return round(float(q),12)
def on(q, k):
    return q*k/(1+q*k)
def mul(s,h):
    return (Q(1),h,s,s*h)
def totals(t):
    return (N-x-y+t,y-t,x-t,t)
s0,h0=Q(d["smoking_adjusted_or"]),Q(d["hypertension_adjusted_or"])
u=mul(s0-eps,h0-eps)
v=mul(s0+eps,h0+eps)
def bracket(ns, a):
    L, R = Q(0), Q(16)
    assert sum(z*on(L,k) for z,k in zip(ns,a)) < n < sum(z*on(R,k) for z,k in zip(ns,a))
    for i in range(56):
        z=(L+R)/2
        if sum(j*on(z,k) for j,k in zip(ns,a)) < n:
            L=z
        else:
            R=z
    return L,R
def band(t):
    ns=totals(t)
    # OR upper endpoints yield the least feasible intercept odds; lower yield greatest.
    lo=bracket(ns,v)[0]
    hi=bracket(ns,u)[1]
    ls=[j*on(lo,k) for j,k in zip(ns,u)]
    us=[j*on(hi,k) for j,k in zip(ns,v)]
    sspan=(ls[2]+ls[3],us[2]+us[3])
    hspan=(ls[1]+ls[3],us[1]+us[3])
    ok=sspan[0]<=S<=sspan[1] and hspan[0]<=H<=hspan[1]
    return {"t":t,"model_SSL_smoking_fitted_count_bounds":list(map(dec,sspan)),
            "model_SSL_hypertension_fitted_count_bounds":list(map(dec,hspan)),"compatible":ok}
T=range(max(0,x+y-N),min(x,y)+1)
bands=[band(t) for t in T]
passed=[z["t"] for z in bands if z["compatible"]]
assert passed==[16]

def fitted_coefs(t):
    ns=totals(t)
    def fitcells(z):
        return (n-S-H+z,H-z,S-z,z)
    def odds(z):
        return [k/(j-k) for j,k in zip(ns,fitcells(z))]
    lo=Q(max(0,S+H-n,H-ns[1],S-ns[2]))
    hi=Q(min(H,S,ns[0]-n+S+H,ns[3]))
    for it in range(64):
        q=(lo+hi)/2
        e,f,g,h=odds(q)
        if e*h < f*g:
            lo=q
        else:
            hi=q
    e,f,g,h=odds((lo+hi)/2)
    return (g/e,f/e)

def counts(z,a,b,n):
    return (n-a-b+z,b-z,a-z,z)
def grid(k,j):
    p=counts(k,S,H,n)
    q=counts(j,s,h,m)
    # Rank order determined by OR_S > OR_H > 1 under the stated model.
    num=sum(p[i]*q[a]*(1 if a==i else 2) for i in range(4) for a in range(i+1))
    return num
den=2*n*m
rows=[]
auc_all=[]
c=Q(d["published_AUC"])
for k in range(max(0,S+H-n),min(S,H)+1):
    for t0 in range(max(0,s+h-m),min(s,h)+1):
        z=grid(k,t0)
        auc=Q(z,den)
        if k+t0 in passed:
            rows.append({"virtual_SSL_both":k,"virtual_control_both":t0,"AUC_numerator":z,"AUC":dec(auc)})
        if abs(auc-c)<=eps:
            auc_all.append({"synthetic_total_both":k+t0,"AUC_numerator":z,"AUC":dec(auc)})
crude=lambda k,l:Q(k*(m-l),(n-k)*l)
bmilo=Q(a["bmi_mean"])-Q(b["bmi_mean"])-Q(1,10)
mins=Q(n*m,N)*bmilo
model_or=fitted_coefs(passed[0])
assert bmilo==1 and mins>50
assert [r["synthetic_total_both"] for r in auc_all]==[15,18,25,28]
assert len(rows)==13 and sorted([r["AUC_numerator"] for r in rows])==list(range(12952,14297,112))
assert all(abs(Q(r["AUC_numerator"],den)-c)>eps for r in rows)
assert all(abs(z-w)<=eps for z,w in zip(model_or,(s0,h0)))
scores=[Q(r["AUC_numerator"],den) for r in rows]
out={
 "possible_merged_cooccurrence_count_bounds_by_model_scores":bands,
 "necessary_merged_cooccurrence_candidates_with_both_ORs":passed,
 "fitted_two_main_effects_at_t16_OR":list(map(dec,model_or)),
 "empirical_AUC_assumed_denominator":den,
 "empirical_AUC_assumed_numerators_and_virtual_cells_on_OR_compatible_pool":rows,
 "AUC_rounding_window_inclusive":[dec(c-eps),dec(c+eps)],
 "AUC_closest_feasible_bracketing":list(map(dec,[max(a for a in scores if a<c),min(a for a in scores if a>c)])),
 "AUC_display_candidates_if_adjusted_OR_constraints_omitted":auc_all,
 "BMI_group_mean_difference_min_at_rounding":dec(bmilo),
 "BMI_profile_score_at_zero_min_at_rounding":dec(mins),
 "unadjusted_binary_OR_from_printed_group_fractions": {"smoking":dec(crude(S,s)),"hypertension":dec(crude(H,h))}
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
