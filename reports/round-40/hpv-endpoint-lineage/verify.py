#!/usr/bin/env python3
"""Public outcome and metadata audit; no individual records or private data."""
from pathlib import Path
import argparse, hashlib, json, math, re, subprocess, unicodedata
from fractions import Fraction
from html import unescape

HERE=Path(__file__).resolve().parent
P=argparse.ArgumentParser()
P.add_argument("--raw-dir",type=Path)
P.add_argument("--initialize",action="store_true")
A=P.parse_args()

def norm(t):
    return " ".join(unicodedata.normalize("NFKC",unescape(t)).replace("−","-").replace("·",".").replace("􀆰",".").replace("ꎬ",",").split())

def dehtml(t):
    return norm(re.sub(r"<[^>]*>", " ", re.sub(r"(?is)<script\b.*?</script>|<style\b.*?</style>", "", t)))

def pdf(p):
    return subprocess.check_output(["pdftotext","-raw" if "review2023" in p.name else "-layout",str(p),"-"],text=True,stderr=subprocess.DEVNULL)

def cols(t):
    return [norm(x) for x in re.split(r" {2,}", t.strip())]

def both_nums(p):
    fs=p.read_bytes()
    a=json.loads(fs)
    return " ".join(norm(x["text"]) for q in a for d in q["documents"] for x in d["passages"])

def t9(text):
    active=0
    data={}
    for l in text.splitlines():
        if re.match(r"^\s*Table [123]\s*$",l):
            active=int(l.strip()[-1])
            data[active]=[]
            continue
        if not active or active not in (1,2):
            continue
        c=cols(l)
        if not c or not c[0].startswith(("HPV-","5 HR-","7 HR-","8 HR-","13 HR-","Any type")):
            continue
        if len(c)!=(6 if active==1 else 8):
            continue
        if active==1:
            n0,n1=565,558
            x0,rate0,x1,rate1,v=c[1:]
        else:
            n0,x0,rate0,n1,x1,rate1,v=c[1:]
        try:
            data[active].append({"type":c[0],"control_n_events_rate":[int(n0),int(x0),float(rate0)],"vaccine_n_events_rate":[int(n1),int(x1),float(rate1)],"ve_ci_text":v})
        except ValueError:
            continue
    assert [len(data[i]) for i in (1,2)]==[18,18], {k:len(v) for k,v in data.items()}
    return [data[i] for i in (1,2)]

def t10(text):
    data=[]
    subgroup=None
    for l in text.splitlines():
        c=cols(l)
        if len(c)==1 and re.fullmatch(r"(PPS|mITT|ITT)-(E|PI|TI)",c[0]):
            subgroup=c[0]
        if len(c)==10 and re.fullmatch(r"HPV16 and/or 18 \d+", c[0]):
            c=[*c[0].rsplit(" ",1),*c[1:]]
        if len(c)!=11 or not subgroup or c[0] not in ("HPV16 and/or 18","HPV16","HPV18"):
            continue
        if not all(x.isdigit() for x in (c[1],c[2],c[5],c[6])):
            continue
        v0,v1,v2,v3=int(c[1]),int(c[2]),float(c[3]),float(c[4])
        c0,c1,c2,c3=int(c[5]),int(c[6]),float(c[7]),float(c[8])
        data.append({"analysis":subgroup,"type":c[0],"vaccine_n_x_PY_rate":[v0,v1,v2,v3],
          "control_n_x_PY_rate":[c0,c1,c2,c3],"ve_ci_text":c[9],"p_text":c[10]})
    assert len(data)==27,len(data)
    return data

def source(d):
    a2=both_nums(d/"pubmed-2.json")
    a9=both_nums(d/"pubmed-9.json")
    for m in ["8827 women were assessed for eligibility","1455 women were excluded","7372 women were enrolled","(n=3689)","(n=3683)","hepatitis E vaccine (control)","0 [0%] of 3310","13 [0.4%] of 3302","of 3262","of 3271"]:
        assert m in a2,(m,a2[:2200])
    assert "coprimary outcomes" in a9 and "9327" in a9 and "89.6-100" in a9
    rawfiles=["long9.pdf","long10.pdf","review2023.pdf","review2026.pdf","guide21.pdf","guide25-v2.pdf","9v-att1-full.pdf","cde-guidance.pdf"]
    pd={n:pdf(d/n) for n in rawfiles}
    for n in ("review2023.pdf","review2026.pdf"):
        assert re.search(r"(among|enrolled) 1455 women",norm(pd[n])),n
    assert "vaccine: n=3689; control: n=3683" in norm(pd["review2023.pdf"]).replace("n= ", "n=")
    assert "Another Phase III, double-blind, randomized controlled trial" in norm(pd["review2026.pdf"])
    assert re.search(r"78 个月.{0,570}2 ~ 3 级、 AIS 和子宫颈癌的保护效力均为.{0,145}100%",norm(pd["guide21.pdf"])), "2021 consensus citation"
    assert "1966 人(42.8%)" in norm(pd["9v-att1-full.pdf"])
    assert "1966 (42.2%) of 4663" in a9
    assert "0 vs 7 cases" in both_nums(d/"pubmed-4v.json")
    assert re.search(r"CIN2\s*\+.{0,35}CIN1\s*\+.{0,35}100%",norm(pd["guide25-v2.pdf"]).replace(" 。","")), "2025 guide p353"
    assert "复合终点作为主要终点" in norm(pd["cde-guidance.pdf"])
    assert "1 339 partici-" in pd["long9.pdf"]
    assert "2.45%" in pd["long9.pdf"] and "1 123" in pd["long9.pdf"]
    assert "Fisher’s exact test" in pd["long10.pdf"]
    assert "(N = 806)" in pd["long10.pdf"] and "(N = 842)" in pd["long10.pdf"]
    r={}
    for k in ("2v","9v","10a","10b"):
        j=json.loads((d/(k+"-reg.json")).read_bytes())["protocolSection"]
        r[k]={"nct":j["identificationModule"]["nctId"],
          "primary_outcomes":[[x["measure"],x["timeFrame"]] for x in j["outcomesModule"]["primaryOutcomes"]],
          "reported_enrollment":j["designModule"]["enrollmentInfo"],"primary_completion":j["statusModule"]["primaryCompletionDateStruct"]}
    assert r['2v']['reported_enrollment']['count']==7372
    assert [r[k]['reported_enrollment']['count'] for k in ('10a','10b')]==[1339,647]
    assert len(r['9v']['primary_outcomes'])==3 and "CIN2 +" in r['9v']['primary_outcomes'][2][0]
    for n,s in [("xmu-paper.html","间隔 300 天以上"),("fujian.html","相关持续感染(12个月以上)")]:
        assert s in dehtml((d/n).read_text()), (n,s)
    rawset={k:hashlib.sha256((d/k).read_bytes()).hexdigest() for k in rawfiles}
    return {"pdf_sha256":rawset,"t9_tables":t9(pd["long9.pdf"]),
      "t10_table2":t10(pd["long10.pdf"].split("\f")[6]),"current_registrations":r}
 
if A.initialize:
    assert A.raw_dir is not None
    (HERE/"source-values.json").write_text(json.dumps(source(A.raw_dir),ensure_ascii=False,indent=2)+"\n")
S=json.loads((HERE/"source-values.json").read_text())
if A.raw_dir:
    assert source(A.raw_dir)==S

def fmt(x):
    return round(float(x),8)

def cdf(n,k,p):
    if k<0:
        return 0.
    if k>=n:
        return 1.
    return sum(math.comb(n,i)*p**i*(1-p)**(n-i) for i in range(k+1))

def prob_boundary(n,k,t):
    a,b=0.,1.
    for i in range(75):
        p=(a+b)/2
        if cdf(n,k,p)>t:
            a=p
        else:
            b=p
    return (a+b)/2

def ve_ci(v,c,tv,tc):
    n=v+c
    a=prob_boundary(n,v-1,.975) if v else 0.
    b=prob_boundary(n,v,.025) if c else 1.
    fun=lambda p: 100*(1-p/(1-p)*tc/tv)
    return [fmt(fun(b)) if b<1 else None,fmt(fun(a))]

def compare(v,c):
    return fmt(100*(1-Fraction(v[1],v[0])/Fraction(c[1],c[0])))

def pointci(t):
    d=re.match(r"([-\d.]+) \((.*)\)",t)
    if not d:
        return None
    s=re.findall(r"-?\d[\d .]*?(?=[–,)]|$)",d[2])
    return float(d[1])

a,b=S['t9_tables']
old={d['type']:d for d in a}
nested=[]; rowcheck=[]
for j,table in enumerate((a,b),1):
    for t in table:
        c,v=t['control_n_events_rate'],t['vaccine_n_events_rate']
        p=pointci(t['ve_ci_text'])
        if p is not None:
            delta=compare(v,c)-p
            rowcheck.append([j,t['type'],p,compare(v,c),fmt(delta)])
        if j==2 and re.fullmatch(r'HPV-\d+',t['type']):
            for arm in ('control_n_events_rate','vaccine_n_events_rate'):
                if t[arm][1]>old[t['type']][arm][1]:
                    nested.append([t['type'],arm,old[t['type']][arm][1],t[arm][1]])
assert len(nested)==3,nested
fivea,fiveb=([r for r in tbl if r['type'].startswith("5 HR-")][0] for tbl in (a,b))
assert [fivea[k] for k in ("vaccine_n_events_rate","control_n_events_rate")]==[fiveb[k] for k in ("vaccine_n_events_rate","control_n_events_rate")]
assert [d[:2] for d in rowcheck if abs(d[-1])>0.05]==[[1,fivea["type"]],[2,"HPV-33"],[2,"HPV-35"]]
nine_target=[]
for j in (9,10):
    v,c=[558,j],[565,28]
    nine_target.append({"control":[*c],"vaccine":[*v],"risk_ratio_efficacy_pct":compare(v,c),"exact_poisson_conditional_95CI":ve_ci(j,28,558,565)})

def fisher(v,c,nv,nc):
    n=v+c; d=math.comb(nv+nc,n)
    out=[Fraction(math.comb(nv,j)*math.comb(nc,n-j),d) for j in range(n+1)]
    return [sum(p for p in out if p<=out[v]),min(Fraction(1),2*min(sum(out[:v+1]),sum(out[v:])))]
def bin2(x,n,p):
    rs=[math.comb(n,z)*p**z*(1-p)**(n-z) for z in range(n+1)]
    return sum(r for r in rs if r<=rs[x]*(1+2e-13))
def labmatch(lbl,p):
    if lbl.startswith("<"):
        return p<float(lbl[1:])
    digits=len(lbl.split(".")[-1]) if "." in lbl else 0
    return abs(float(lbl)-p)<=.5*10**(-digits)
p10=[]; cnt=[0]*4; n=0
for j in S['t10_table2']:
    nv,v,pv,_=j['vaccine_n_x_PY_rate']
    nc,c,pc,_=j['control_n_x_PY_rate']
    if j['p_text']=="NA":
        assert v+c==0
        continue
    n+=1
    x,y=map(float,fisher(v,c,nv,nc))
    ph=[x,y,bin2(v,v+c,.5),bin2(v,v+c,pv/(pv+pc))]
    take=[labmatch(j['p_text'],z) for z in ph]
    cnt=[i+v for i,v in zip(cnt,take)]
    vef=100*(1-(v/pv)/(c/pc))
    p10.append({"analysis":j["analysis"],"type":j["type"],"n_x_v":[nv,v],"n_x_c":[nc,c],
                "person_years_v_c":[pv,pc],"print_p":j["p_text"],"p_methods":[fmt(v) for v in ph],
                "matches_by_print_precision":take,"VE_from_person_years":fmt(vef),
                "conditional_Poisson_95CI":ve_ci(v,c,pv,pc)})
assert n==24
assert cnt[2]==n,(n,cnt)
m={k for r in S["t9_tables"][0] for k in [r["type"]]}
assert "HPV-18" in m
r18=next(r for r in S["t9_tables"][0] if r["type"]=="HPV-18")
xr18=sum(r18[k][1] for k in ("control_n_events_rate","vaccine_n_events_rate"))
assert xr18==5 and not any(abs(100*i/1123-2.45)<.005 for i in range(1124))

out={"randomized_counts_and_exclusions":{"screened":8827,"excluded":1455,"randomized":[3689,3683],
      "screening_subtraction":8827-1455,"randomized_sum":3689+3683},
     "9year_published_vs_reconstructed_HPV18_percent":{"text":2.45,"from_count":fmt(100*xr18/1123),"n":1123,"case_count":xr18},
     "nested_mITT_type_participant_case_conflicts":nested,"9year_point_reconstruction_rows":[*rowcheck],
     "9year_five_genotype_candidate_numerators":nine_target,
     "shared_parent_site_overlap":{"base_xinmi":1339,"base_fengning":647,"9y_xinmi_evaluated":1123,
       "10y_extension_participants_total":806+842,"10y_xinmi_members_at_least":806+842-647,
       "minimum_two_sample_overlap":1123+806+842-647-1339},
     "10year_table2_p_effect_counts":{"comparison_families":["Fisher probability ordering","Fisher doubled minimum tail","exact Binomial half","conditional exact Binomial using person-years"],
                                   "evaluable":n,"matches":cnt,"rows":p10},
     "9v_reported_control_reactogenicity_pct":{"n":4663,"events":1966,"English_PubMed":42.2,"Chinese_author_supplement":42.8,"count_based":fmt(100*1966/4663)},
 "9v_gates":{"at_7mo_HPV16_18_NI":"reported","five_type_12mo_endpoint":"reported","five_type_high_grade_lesion_planned_gate_after_first_two":"listed in public registry with follow-up; interim publication provides no final estimate"}
}
print(json.dumps(out,ensure_ascii=False,indent=2))

