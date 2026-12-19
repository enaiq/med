"""复算公开汇总数据。只需 Python 标准库。"""
import json
import math
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from statistics import NormalDist

D=Decimal
HERE=Path(__file__).resolve().parent
I=json.loads((HERE/"inputs.json").read_text())
A=I["aminoff_2006"]
Z=I["shanghai_2020"]
W=I["wu_2024"]


def fmt(v,n=6):
    return str(D(v).quantize(D(10)**-n, rounding=ROUND_HALF_UP))


def rng(v):
    a=D(v)
    tol=(D(10)**a.as_tuple().exponent)/2
    return a-tol,a+tol


def sum_bounds(n, mean):
    low,high=rng(mean)
    return list(range(math.ceil(n*low),math.ceil(n*high)))


def n_fits(k,p,n):
    return [x for x in range(k,n+1) if fmt(D(k)*100/x,1)==p]


def wavg_bounds(groups,k):
    n=sum(m["deaths"] for m in groups)
    return [sum(m["deaths"]*rng(m[k])[j] for m in groups)/n for j in [0,1]]


def int_moments(n,m,sd):
    out=[]
    for s in sum_bounds(n,m):
        a,b=rng(sd)
        lo=math.ceil(D(s*s)/n+(n-1)*a*a)
        hi=math.floor(D(s*s)/n+(n-1)*b*b)
        for q in range(lo,hi+1):
            if q%2==s%2:
                out.append((s,q))
    return out


def pearson(a,b,c,d):
    N=a+b+c+d
    return math.erfc(math.sqrt(N*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))/2))


SH={}
for k in ["mmse","adl"]:
    q=Z["table1_"+k]
    possible=[]
    # Test displayed Ns and alternative effective subset sizes.
    for n_alive in range(Z["alive"]-2, Z["alive"]+1):
        for n_dead in range(Z["deceased"]-2, Z["deceased"]+1):
            for s1,q1 in int_moments(n_alive,*q["alive"]):
                for s2,q2 in int_moments(n_dead,*q["deceased"]):
                    if (s1+s2,q1+q2) in int_moments(n_alive+n_dead,*q["everyone"]):
                        possible.append([n_alive,n_dead,s1,s2,q1,q2])
    SH[k]={"sum_for_displayed_death_n":sum_bounds(Z["deceased"],q["deceased"][0]),
           "joint_moment_compatible_pairs_first_two_columns_n_alive_and_n_death":possible}
dm=Z["table1_diabetes"]
dn=n_fits(dm["deceased"][0],dm["deceased"][1],Z["deceased"])
an=n_fits(dm["alive"][0],dm["alive"][1],Z["alive"])
X=[(an[0],dn[0]),(Z["alive"],Z["deceased"])]
def test(row,N):
    a,x=row["alive"][0],N[0]
    c,y=row["deceased"][0],N[1]
    return fmt(pearson(a,x-a,c,y-c),8)
points=json.loads((HERE/"curve-pixels.json").read_text())
fig=Z["figure1"]
y0,y1=fig["overall_panel_y0_y1"]
p=lambda y:D(y0-y)/(y0-y1)
dt=fig["rectangle_months"]
area_mid=sum(dt*p(x[3]) for x in points[1:])
area_lo=sum(dt*p(x[4]+fig["round_y_buffer"]) for x in points[1:])
area_hi=sum(dt*p(x[2]-fig["round_y_buffer"]) for x in points[:-1])

dr=A["death_total_time_days_mean"]
time_lo,time_hi=wavg_bounds(A["groups"],"time_mean")
agg_s,_=int_moments(A["survived"],A["survivor_msse_mean"],A["survivor_msse_sd"])[0]
q_allowed=[b for a,b in int_moments(A["survived"],A["survivor_msse_mean"],A["survivor_msse_sd"])]
n=A["survived"]
qmax=max(q_allowed)


def min_square_sum_given_high(k):
    # In the minimum, every high score is 7 and the remaining mass is
    # as evenly distributed as possible across those below 7.
    m=n-k
    v=agg_s-7*k
    assert m>0 and 0<=v<=6*m
    a,b=divmod(v,m)
    return 49*k+(m-b)*a*a+b*(a+1)**2


ks=[k for k in range(agg_s//7+1) if min_square_sum_given_high(k)<=qmax]
sc=[]
for arr in A["synthetic_survivor_margins"]:
    nn=sum(arr)
    s=sum(k*v for k,v in enumerate(arr))
    q=sum(k*k*v for k,v in enumerate(arr))
    assert nn==n and s==agg_s and q in q_allowed
    sd=((D(q)-D(s*s)/n)/(n-1)).sqrt()
    groups=[sum(arr[g["limits"][0]:g["limits"][1]+1]) for g in A["groups"]]
    risks=[fmt(D(g["deaths"])*100/(g["deaths"]+x),3) for g,x in zip(A["groups"],groups)]
    sc.append(dict(survivor_histogram=arr,survivor_total_score=s,sum_squared_scores=q,
                   survivor_mean=fmt(D(s)/n),survivor_sd=fmt(sd),
                   survivor_group_counts=groups,implied_six_month_risks_percent=risks))
assert min(x["survivor_group_counts"][-1] for x in sc)==0
assert max(x["survivor_group_counts"][-1] for x in sc)==max(ks)
cox={}
for name,b,hr,l,u,pp in A["table2"]:
    b0,b1=rng(b)
    h0,h1=rng(hr)
    lb,ub=D(l),D(u)
    row=dict(exp_beta=fmt(D(b).exp()),exp_negative_beta=fmt((-D(b)).exp()),
             exp_beta_can_round_to_printed_hr=max(h0,b0.exp())<=min(h1,b1.exp()),
             printed_interval_contains_estimate=lb<=D(hr)<=ub)
    if lb<ub:
        se=(math.log(float(ub))-math.log(float(lb)))/(2*NormalDist().inv_cdf(.975))
        row["ordinary_log_wald_p_from_ci"]=fmt(math.erfc(abs(math.log(float(hr)))/(math.sqrt(2)*se)),9)
    if not pp.startswith("<"):
        zz=NormalDist().inv_cdf(1-float(pp)/2)
        s=abs(float(b))/zz
        d=NormalDist().inv_cdf(.975)*s
        row["wald_ci_using_printed_signed_beta_and_p"]=[fmt(math.exp(float(b)-d)),fmt(math.exp(float(b)+d))]
    cox[name]=row
ans={
  "aminoff": {
    "group_n_sum":sum(g["deaths"] for g in A["groups"]),
    "mean_death_time_from_size_weighted_group_means_days":fmt(
        sum(g["deaths"]*D(g["time_mean"]) for g in A["groups"])/A["deaths"]),
    "weighted_group_time_rounding_band_days":[fmt(time_lo),fmt(time_hi)],
    "table1_pooled_time_rounding_band_days":[fmt(v) for v in rng(dr)],
    "time_bands_overlap":max(time_lo,rng(dr)[0])<=min(time_hi,rng(dr)[1]),
    "group_msse_weighted_mean_positive_control":fmt(
        sum(g["deaths"]*D(g["msse_mean"]) for g in A["groups"])/A["deaths"]),
    "survivor_total_score_under_integer_assumption":agg_s,
    "survivor_sum_of_squares_compatible":[min(q_allowed),max(q_allowed)],
    "high_group_survivor_max_under_published_moments":max(ks),
    "high_group_death_risk_identified_range_percent":[fmt(D(52)*100/(52+max(ks)),3),"100.000"],
    "two_exact_synthetic_margin_witnesses":sc,
    "table2":cox
  },
  "shanghai": {
    "figure_swapped_panels":[x for x in Z["figure1_artwork"] if Z["figure1_artwork"][x]!=Z["figure1_caption"][x]],
    "approx_right_rectangle_midpoint_months":fmt(area_mid),
    "conservative_visible_window_integration_band_months":[fmt(area_lo),fmt(area_hi)],
    "visible_window_upper_endpoint_months":fig["last_reported_month"],
    "drawn_survival_month_0":fmt(p(points[0][3])),
    "drawn_survival_month_260":fmt(p(points[-1][3])),
    "printed_diabetes_rate_possible_deceased_denominators":dn,
    "printed_diabetes_rate_possible_total_denominators":n_fits(dm["everyone"][0],dm["everyone"][1],Z["n"]),
    "diabetes_pearson_using_implied_and_headline_ns":[test(dm,v) for v in X],
    "gender_and_hypertension_pearson_positive_controls":[test(Z["table1_"+k],X[1]) for k in ["gender","hypertension"]],
    "integer_scale_moment_checks":SH
  },
  "wu2024": {
    "cause_known_denominator":W["deaths"]-W["unknown_cause"],
    "cause_percent_check_of_known":[fmt(D(n)*100/(W["deaths"]-W["unknown_cause"]),1) for n,_ in W["published_causes_in_order"]],
    "unknown_cause_percent_all_deaths":fmt(D(W["unknown_cause"])*100/W["deaths"],1),
    "lung_infection_known_vs_all_deaths_percent":[fmt(D(39)*100/(W["deaths"]-W["unknown_cause"]),1),fmt(D(39)*100/W["deaths"],1)]
  }
}
print(json.dumps(ans,ensure_ascii=False,indent=2))
