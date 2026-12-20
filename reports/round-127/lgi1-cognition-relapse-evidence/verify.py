#!/usr/bin/env python3
"""Offline integrity audit from printed clinical aggregates only."""
from collections import Counter
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from math import comb, fsum, isclose, sqrt
import json

N=21
MMSE, MOCAB = [[["ori",10,"6.86","1.82","9.14","1.01","2.57","1.66","1.46","3.11","<.001"],["reg",3,"2.43",".51","2.71",".46",".29",".56",".03",".54",".03"],["att",5,"4.33",".58","4.57",".51",".14",".57","-.12",".40",".09"],["rec",3,".57",".81","2.14",".96","1.57",".81","1.08","2.06","<.001"],["lan",9,"7.00","1.09","7.90","1.09",".90","1.04",".43","1.38",".01"],["total",30,"21.19","3.54","26.10","3.02","4.90","3.18","3.46","6.35","<.001"]],[["exe",1,".76",".44",".90",".30",".14",".48","-.07",".36",".17"],["abs",3,"2.43",".60","2.71",".46",".29",".72","-.04",".61",".08"],["rec",5,".76","1.34","3.24","1.48","2.48","1.57","1.76","3.19","<.001"],["verb",2,"1.57",".60","1.86",".36",".29",".72","-.04",".61",".08"],["vis",3,"2.38",".59","2.62",".59",".24",".62","-.05",".52",".10"],["ori",6,"3.10","1.26","5.00","1.22","1.90","1.48","1.23","2.58","<.001"],["nam",4,"3.38",".80","3.62",".74",".24",".94","-.19",".67",".26"],["calc",3,"2.29",".85","2.57",".68",".29","1.06","-.19",".77",".23"],["att",3,"2.33",".66","2.67",".58",".33",".80","-.03",".70",".07"],["total",30,"19.00","4.38","25.19","4.25","6.19","5.19","3.83","8.55","<.001"]]]

def dround(x,places):
    if isinstance(x,Fraction): x=Decimal(x.numerator)/Decimal(x.denominator)
    else: x=Decimal(str(x))
    return x.quantize(Decimal(1).scaleb(-places),rounding=ROUND_HALF_UP)

def rnd(x):
    return round(float(x),12)

def count_candidates(n, percent, places):
    return [x for x in range(n+1) if dround(Fraction(100*x,n),places)==Decimal(percent)]

def den_candidates(count, limit, percent,places):
    return [n for n in range(max(count,1),limit+1)
            if dround(Fraction(100*count,n),places)==Decimal(percent)]

def p_t_20(t):
    # For u=t/sqrt(20+t^2), integrate (1-u^2)^9 on [0,u] and [0,1].
    u=abs(t)/sqrt(20+t*t)
    def primitive(x):
        return fsum((-1)**j*comb(9,j)*x**(2*j+1)/(2*j+1) for j in range(10))
    return max(0.0,1-primitive(u)/primitive(1.0))

def t95():
    low,high=0.0,5.0
    for _ in range(65):
        mid=(low+high)/2
        if p_t_20(mid)>.05: low=mid
        else: high=mid
    return (low+high)/2

T=t95()
assert isclose(T,2.08596344726586,abs_tol=1e-10)

def sdev(S,Q):
    return sqrt(Fraction(Q*N-S*S,N*(N-1)))

def moments(bound,S,shown_sd=None,shown_ci=None):
    for Q in range(S%2,N*bound*bound+1,2):
        if Q*N<S*S: continue
        s=sdev(S,Q)
        if shown_sd is not None and dround(s,2)!=Decimal(shown_sd):continue
        band=[Fraction(S,N)-T*s/sqrt(N), Fraction(S,N)+T*s/sqrt(N)]
        if shown_ci is not None and any(dround(x,2)!=Decimal(v) for x,v in zip(band,shown_ci,strict=True)):
            continue
        yield Q

def unique_total(m,bound,nonnegative=True):
    sums=[S for S in range(0 if nonnegative else -N*bound,N*bound+1)
          if dround(Fraction(S,N),2)==Decimal(m)]
    assert len(sums)==1
    return sums[0]

def estimate(S,Q):
    s=sdev(S,Q); m=Fraction(S,N)
    return {"sum":S,"squared_sum":Q,"mean":rnd(m),"sd":rnd(s),
            "two_sided_p":rnd(p_t_20(float(m)*sqrt(N)/s)),
            "ci":[rnd(m-T*s/sqrt(N)),rnd(m+T*s/sqrt(N))]}

def scale(rows):
    out={}
    for name,maxv,m0,s0,m1,s1,mc,sc,lo,hi,p in rows:
        S0,S1,D_print=unique_total(m0,maxv),unique_total(m1,maxv),unique_total(mc,maxv,False)
        D=S1-S0
        sq_sd=list(moments(maxv,D,shown_sd=sc))
        sq_ci=list(moments(maxv,D,shown_ci=[lo,hi]))
        sq_pms=list(moments(maxv,D_print,shown_sd=sc))
        both=sorted(set(sq_sd)&set(sq_ci))
        v={"max_score":maxv,"printed_baseline_and_followup_means":[m0,m1],
           "printed_baseline_and_followup_sd":[s0,s1],"printed_change_mean_and_sd":[mc,sc],"printed_change_ci":[lo,hi],"printed_p":p,
           "baseline_and_followup_integer_totals":[S0,S1],"change_from_margins_total":D,"change_from_printed_mean_total":D_print,
           "change_from_margins_mean":rnd(Fraction(D,N)),"change_mean_matches":D==D_print,
           "q_matching_sd_at_marginal_change_sum":sq_sd,"q_matching_ci_at_marginal_change_sum":sq_ci,
           "q_matching_both_at_marginal_change_sum":both,
           "estimates_from_printed_change_mean_and_sd":[estimate(D_print,q) for q in sq_pms],
           "estimates_from_marginal_mean_and_ci":[estimate(D,q) for q in sq_ci]}
        out[name]=v
    s=[sum(out[k]["baseline_and_followup_integer_totals"][i] for k in out if k!="total")
       for i in (0,1)]
    gives=out["total"]["baseline_and_followup_integer_totals"]
    return {"rows":out,"domain_sums_pre_post":s,"total_row_pre_post":gives,
            "difference_domains_minus_total":[x-y for x,y in zip(s,gives,strict=True)]}

def allocations(n,capacities,i=0,prefix=()):
    if i==len(capacities)-1:
        if 0<=n<=capacities[i]:yield (*prefix,n)
        return
    for x in range(min(n,capacities[i])+1):
        yield from allocations(n-x,capacities,i+1,(*prefix,x))

def recall_marginal(S,s,*,zero,full,low=None):
    for b in allocations(N,(N,)*4):
        if b[0]!=zero or b[3]!=full or (low is not None and b[0]+b[1]!=low):continue
        if sum(i*x for i,x in enumerate(b))!=S:continue
        Q=sum(i*i*x for i,x in enumerate(b))
        if dround(sdev(S,Q),2)==Decimal(s):yield b

def recall_pair_q(rows,cols):
    result=Counter()
    def walk(i,remaining,q):
        if i==len(rows):
            assert sum(remaining)==0
            result[q]+=1
            return
        for row in allocations(rows[i],remaining):
            rem=tuple(a-b for a,b in zip(remaining,row,strict=True))
            next_q=q+sum(n*(i-j)**2 for j,n in enumerate(row))
            walk(i+1,rem,next_q)
    walk(0,cols,0)
    return result

def checks():
    m=scale(MMSE); mo=scale(MOCAB)
    assert m["difference_domains_minus_total"]==[0,8] and mo["difference_domains_minus_total"]==[0,0]
    assert m["rows"]["ori"]["q_matching_ci_at_marginal_change_sum"]==[176]
    assert [x for x,y in m["rows"].items() if not y["change_mean_matches"]]==["ori","att"]
    assert all(v["change_mean_matches"] and v["q_matching_both_at_marginal_change_sum"] for v in mo["rows"].values())
    before=list(recall_marginal(12,"0.81",zero=12,full=1))
    later=list(recall_marginal(45,"0.96",zero=2,full=9,low=4))
    assert len(before)==len(later)==1
    q=recall_pair_q(before[0],later[0])
    q_sd=m["rows"]["rec"]["q_matching_sd_at_marginal_change_sum"]
    q_ci=m["rows"]["rec"]["q_matching_ci_at_marginal_change_sum"]
    assert q_sd==[65] and q_ci==[75] and q[65]==1 and q[75]==18 and sum(q.values())==625
    m["recall_aggregate_pairing_sensitivity"]={"possible_margin_histograms_per_visit":[len(before),len(later)],
       "compatible_abstract_joint_count_tables":sum(q.values()),"min_max_q":[min(q),max(q)],
       "sd_matching_q":q_sd,"sd_matching_tables":q[65],"ci_matching_q":q_ci,
       "ci_matching_tables":q[75],"matching_both":sum(q[v] for v in set(q_sd)&set(q_ci))}

    grade=[("short_memory",349,"75.22"),("orientation",30,"17.96"),("language",27,"16.17"),
       ("executive",37,"22.16"),("attention",5,"2.99"),("visuospatial",32,"19.16"),
       ("calculation",2,"1.20"),("comprehension",1,"0.60")]
    g={k:{"n":x,"printed_pct":p,"pct_with_464":str(dround(Fraction(100*x,464),2)),
       "candidate_denominators":den_candidates(x,485,p,2)} for k,x,p in grade}
    seven=sorted(set.intersection(*(set(g[k]["candidate_denominators"]) for k,_,_ in grade[1:])))
    assert seven==[167] and g["short_memory"]["candidate_denominators"]==[464]

    d={str(k):{"printed_pct":v,"given_82_pct":str(dround(Fraction(100*k,82),1)),
               "compatible_denominator_to_88":den_candidates(k,88,v,1)}
       for k,v in [(66,"79.5"),(37,"44.6"),(11,"13.3"),(28,"34.1"),(39,"47.6")]}
    assert [z["compatible_denominator_to_88"] for z in d.values()]==[[83],[83],[83],[82],[82]]
    assert den_candidates(37,88,"45.8",1)==[]
    ss={str(k):str(dround(Fraction(100*k,79),1)) for k in [37,39,6,13]}
    huashan={"mri_scanned":79,"printed_temporal_count_and_pct":[37,45.8],
             "temporal_compatible_integer_denominators_to_88":[],
             "mri_percentages_at_79":ss,"eeg_tested_in_footnote":82,"eeg":d,
             "pet_temporal_13_of_22_pct":str(dround(Fraction(1300,22),1))}

    cohort=[13,10,15,38,3,12,3,9,9]; relapse=[3,0,3,0,2,3,1,1,3]
    assert sum(cohort)==112 and sum(relapse)==16 and 16+3==19
    qiao={"v1_inclusion_marker":"CSF anti-NMDAR antibody","final_inclusion_marker":"serum and/or CSF anti-LGI1 antibody",
          "all_people":117,"all_relapses":19,"treated_total_row_people":109,"treated_total_row_relapses":16,
          "without_immunotherapy_at_first_onset_relapses":3,
          "overall_pct":str(dround(Fraction(1900,117),1)),
          "treated_total_row_pct":str(dround(Fraction(1600,109),1)),
          "table_3_patient_row_sum":sum(cohort),"table_3_relapse_row_sum":sum(relapse),
          "body_combined_treatment_patients":34,"single_combined_row_patients":38,
          "v1_relapses_reported_males":13,"v1_relapses_males_reported_pct":84,
          "v1_relapses_males_counted_pct":str(dround(Fraction(1300,19),1))}
    residual=["19.4","59.7","48.6"]
    dom=[(n,[count_candidates(n,x,1) for x in residual]) for n in range(1,81)]
    dom=[x for x in dom if all(x[1])]
    assert dom==[(72,[[14],[43],[35]])]
    return {"nanjing_n":N,"nanjing_paired_t95_df20":rnd(T),"nanjing_mmse":m,"nanjing_moca_basic":mo,
       "huashan_88":huashan,"teng_review":{"reported_group":464,"rows":g,"seven_areas_common_denominator":seven},
       "qiao_117_versions":qiao,
       "domestic_journal_80":{"all_patients":80,"treated_first_line":77,"abstract_1y_pct":residual,
           "shared_denominator_candidate_and_numerators":dom},
       "domestic_journal_11":{"printed_positive_n":8,"printed_pct":"72.3",
           "pct_with_11":str(dround(Fraction(800,11),1)),"control_mri_7_of_11":str(dround(Fraction(700,11),1))}}

if __name__=="__main__":
    print(json.dumps(checks(),ensure_ascii=False,indent=2,sort_keys=True))
