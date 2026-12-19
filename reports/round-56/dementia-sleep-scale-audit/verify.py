"""Recompute from published aggregate fields. Python >=3.9, stdlib only."""
import itertools, json, math
from decimal import Decimal as D
from pathlib import Path

a = json.loads(Path(__file__).with_name("inputs.json").read_text(), parse_float=D)
half = D(".005")
standard_cutoff = 1.95996398454

def q(value, places=6):
    return round(float(value), places)

def interval_2dp(x):
    return D(x)-half, D(x)+half

def integer_moments(n, mean, sd, domain, divisor):
    # Necessary conditions for all integer data; closed intervals favor printed claims.
    # n must be common at both time points if applied to paired changes.
    ml, mh = interval_2dp(mean)
    sl, sh = interval_2dp(sd); sl=max(D(0),sl)
    sums = range(max(math.ceil(n*ml), n*domain[0]), min(math.floor(n*mh),n*domain[1])+1)
    rows=[]
    for s in sums:
        ll = D(s*s)/n + divisor*sl*sl
        hh = D(s*s)/n + divisor*sh*sh
        qs = list(range(math.ceil(ll),math.floor(hh)+1))
        rows.append({"S":s,"Q_interval":[q(ll),q(hh)],"integer_Q":qs,
                     "parity_compatible_Q":[i for i in qs if i%2==s%2]})
    return rows

def frac_var_min(mean):
    ml,mh=interval_2dp(mean)
    if math.ceil(ml)<=math.floor(mh):
        return D(0)
    return min((m-math.floor(m))*(math.floor(m)+1-m) for m in (ml,mh))

def audit_one(n, pair, domain):
    m,s=pair
    v=frac_var_min(m)
    return {"minimum_population_sd_over_mean_rounding":q(v.sqrt()),
            "printed_sd_upper":q(s+half),
            "below_any_integer_population_sd":v>(s+half)**2,
            "moments_sample":integer_moments(n,m,s,domain,n-1),
            "moments_population":integer_moments(n,m,s,domain,n)}

def psqi(n, rows, is_change):
    out={}
    for arm, row in rows.items():
        S=sum(x[0] for x in row[:7]); B = sum(x[1] for x in row[:7])
        M,T=row[-1]
        gap=abs(S-M); bound_gap = T-B
        domain3=(-3,3) if is_change else (0,3)
        domain21=(-21,21) if is_change else (0,21)
        cs=[audit_one(n,z,domain3) for z in row[:7]]
        out[arm]={"components_mean_sum":q(S),"printed_total_mean":q(M),
                  "sum_minus_total_mean":q(S-M), "mean_abs_gap_minimum":q(max(D(0),gap-8*half)),
                  "component_sd_sum":q(B),"printed_total_sd":q(T),
                  "total_sd_minus_maximum_component_sd_sum":q(bound_gap),
                  "sd_violation_lower_bound":q(max(D(0),bound_gap-8*half)),
                  "n_component_sd_below_population_integer_bound":sum(x["below_any_integer_population_sd"] for x in cs),
                  "component_checks":cs,"total_check":audit_one(n,row[-1],domain21)}
    return out

def count_stats(e, n, yates=False):
    rows=[[ri,ni-ri] for ri,ni in zip(e,n)]
    b=[sum(col) for col in zip(*rows)]; N=sum(n)
    def term(o,e):
        d=abs(o-e)
        return (max(0,d-.5)**2 if yates else d*d)/e
    chi=sum(term(o,ni*bj/N) for row,ni in zip(rows,n) for o,bj in zip(row,b))
    return {"rows":rows,"chi_sq_df1":q(chi),"p":q(math.erfc(math.sqrt(chi/2)))}

def contrasts(e,n):
    e1,e0=e;n1,n0=n
    r1,r0=e1/n1,e0/n0
    RR=r1/r0
    OR=(e1/(n1-e1))/(e0/(n0-e0))
    rrse=math.sqrt(1/e1-1/n1+1/e0-1/n0)
    orse=math.sqrt(1/e1+1/(n1-e1)+1/e0+1/(n0-e0))
    def ci(v,se): return [q(math.exp(math.log(v)+k*standard_cutoff*se)) for k in (-1,1)]
    return {"risk_percent":[q(100*r1),q(100*r0)],"risk_difference_percentage_points":q(100*(r1-r0)),
            "crude_RR":q(RR),"crude_RR_Wald95":ci(RR,rrse),"crude_OR":q(OR),"crude_OR_Wald95":ci(OR,orse)}

def possible_counts(n,published):
    p=D(published); half=D(".5")*(D(10)**p.as_tuple().exponent)
    return [i for i in range(n+1) if p-half<=100*D(i)/n<=p+half]

def t_limits(n, d, nominal):
    v = list(itertools.product(*[interval_2dp(x) for pair in d for x in pair]))
    def t(u):
        m1,s1,m2,s2=u
        return abs(m1-m2)/((s1*s1+s2*s2)/n).sqrt()
    lo=min(t(x) for x in v);hi=max(t(x) for x in v); ph=D(".0005")
    return {"rounded_input_t_range":[q(lo),q(hi)],"t_from_printed_centers":q(t(sum((tuple(x) for x in d),()))),
            "printed_t":q(nominal),"overlaps_printed_t_interval":lo<=nominal+ph and hi>=nominal-ph}

def f_surv_df1(F,nu):
    # exact Student two-tail via elementary recurrence for integral cos(theta)^(nu-1)
    def integral(theta,k):
        if k==0: return theta
        if k==1: return math.sin(theta)
        return math.sin(theta)*math.cos(theta)**(k-1)/k+(k-1)*integral(theta,k-2)/k
    theta=math.atan(math.sqrt(F/nu))
    area=integral(math.pi/2,nu-1)
    return 1-integral(theta,nu-1)/area

def approx_tcrit(nu):
    lo,hi=0.,8.
    for _ in range(70):
        m=(lo+hi)/2
        if f_surv_df1(m*m,nu)>.05:lo=m
        else:hi=m
    return (lo+hi)/2

def f_check(d,nu,point_half,ci_half):
    b,cl,ch,F,P=map(float,d)
    flo,fhi=max(0.,F-.005),F+.005
    plo,phi=f_surv_df1(fhi,nu),f_surv_df1(flo,nu)
    tc=approx_tcrit(nu)
    width=ch-cl
    cplo=f_surv_df1((max(0.,abs(b)-point_half)/(width+2*ci_half)*(2*tc))**2,nu)
    cphi=f_surv_df1(((abs(b)+point_half)/(width-2*ci_half)*(2*tc))**2,nu)
    cplo,cphi=sorted((cplo,cphi))
    return {"printed_p":P,"p_from_F":q(f_surv_df1(F,nu)),"p_rounded_F_range":[q(plo),q(phi)],
            "F_compatible_with_printed_p":plo<=P+.0005 and phi>=P-.0005,
            "p_from_rounded_CI_and_effect_interval":[q(cplo),q(cphi)],
            "CI_compatible_with_printed_p":cplo<=P+.0005 and cphi>=P-.0005}

h=a["He2021"];zh=a["Zhang2021"];li=a["Li2025"]; he=h["n"]; z=zh["n"]; l=li["n"]
he_after={}
for k in h["baseline"]:
    j=[]
    for base,ch in zip(h["baseline"][k],h["change"][k][:2]):
        val=base[0]+ch[0]
        j.append({"implied_after":q(val),"rounding_range":[q(val-2*half),q(val+2*half)],
                  "baseline_moments":audit_one(he,base,(0,30)),
                  "change_moments":audit_one(he,ch,(-30,30)),
                  "possible_integer_after_total_if_change_was_mislabeled_post": [m["S"] for m in integer_moments(he,*ch,(0,30),he-1)]})
    he_after[k]=j
ka=a["Kawada2019"]
cnt=[possible_counts(n,ps) for n,ps in zip(ka["n"],ka["delirium_pct_strings"])]
assert [len(x) for x in cnt]==[1,1]
reg=a["EU2015_003154_40"]; herr=a["Herring2020"]; cam=a["Camargos2014"]
arrs=[k for k in reg if not k.endswith("_p")]
zh_pass=[sum(row[:2]) for row in zh["efficacy"]]
res={"He2021":{"score_sums_and_moments":he_after,
               "between_arm_change_t":{k:t_limits(he,t[:2],t[2]) for k,t in h["change"].items()},
               "single_night_integer_awakening_change":[audit_one(he,k,(-600,600)) for k in h["awakenings_change"]],
               "table5_dichotomous_Yates":count_stats(h["sleep_improvement_count"],[he,he],True)},
     "Li2025":{"psqi":psqi(l,li["score_rows"],True),
               "single_night_integer_awakening_change":[audit_one(l,k,(-600,600)) for k in li["awakenings_change"]],
               "table3_t":[t_limits(l,[x,y],t) for x,y,t in zip(*li["score_rows"].values(),li["printed_t"])],
               "table4_MMSE_t":t_limits(l,li["MMSE_change"][:2],li["MMSE_change"][2])},
     "Zhang2021":{"psqi":psqi(z,zh["score_rows"],False),
                  "table3_efficacy_Pearson":count_stats(zh_pass,[z,z]),
                  "table4_adverse_Pearson":count_stats(zh["adverse_totals"],[z,z]),
                  "exact_aggregate_complements":all(x+y==z for x,y in zip(zh_pass,zh["adverse_totals"]))},
     "Herring2020":{"registered_fields_match":{k:herr[k]==reg[k] for k in arrs},
                    "responders":{k:contrasts(v["event"],herr["tst_n"]) for k,v in herr["paper_outcomes"].items()},
                    "AE_risks_percent":{k:[q(100*x/n) for x,n in zip(herr[k],herr["randomized"])] for k in ("adverse_events","falls","somnolence")}},
     "Kawada2019":{"integer_delirium_counts":cnt,**contrasts([x[0] for x in cnt],ka["n"])},
     "Camargos2014":{"table2":{k:f_check(row,cam["df"][1],.005,.05) for k,row in cam["sleep_rows"].items()},
                    "table3":{k:f_check(row,cam["df"][1],.05,.05) for k,row in cam["cognition_example"].items()},
                    "threshold_count_control":count_stats(cam["gain_30_min"],cam["gain_30_min_n"]) }}
print(json.dumps(res, indent=2, ensure_ascii=False))
