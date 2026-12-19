#!/usr/bin/env python3
"""Audit public aggregate tables and vector figures; no records of individual people."""
import argparse, hashlib, html, json, math, re, subprocess, unicodedata
from pathlib import Path
from xml.etree import ElementTree as ET

here=Path(__file__).resolve().parent
ap=argparse.ArgumentParser()
ap.add_argument("--raw-dir",type=Path)
ap.add_argument("--initialize",action="store_true")
o=ap.parse_args()

def fl(t):
    return " ".join(unicodedata.normalize("NFKC", html.unescape(t)).split())
def xt(e):
    return fl("".join(e.itertext()))
def row(tr):
    return [xt(e) for e in tr]
def table(root,label):
    return next(e for e in root.findall(".//table-wrap") if (e.findtext("label") or "").strip().rstrip(".")==label)
def intv(s):
    return int(re.sub(r"[ ,]", "", s.split("(",1)[0]))
def norm_html(d,n):
    return fl(re.sub(r"(?is)<[^>]+>"," ",(d/n).read_text(encoding="utf-8-sig")))
def pdf(d,n,mode):
    return subprocess.check_output(["pdftotext",mode,str(d/n),"-"],text=True)

def extract_curves(path):
    import fitz
    d=fitz.open(path); outputs=[]
    for i,years,xrange,yrange,risk in [
      (5,5,(288,296),(215,230),[9,7,5,3,1,0]),(6,20,(225,238),(360,375),[19,14,9,6,3,2,2,0,0,0,0])]:
        p=d[i]
        paths=p.get_drawings()
        axis,=[q for q in paths if q["color"] and sum(q["color"])<.5 and q["rect"].width>220 and len(q["items"])==2
                  and xrange[0]<q["rect"].x0<xrange[1] and yrange[0]<q["rect"].y1<yrange[1]]
        x0=axis["rect"].x0; y0=axis["rect"].y1
        ticks,=[q for q in paths if q["color"] and sum(q["color"])<.5 and q["rect"].width>180
             and abs(q["rect"].y0-y0)<.01 and q["rect"].height<4 and len(q["items"])==years//(1 if i==5 else 2)]
        xe=max(z[1].x for z in ticks["items"])
        def curve(q):
            if q["color"] is None or len(q["items"])<5:return False
            r,g,b=q["color"]
            return r<.01 and .46<g<.47 and .65<b<.67 and q["rect"].width>150 and all(
                a[0]=="l" and a[1].x<=a[2].x+.001 and a[1].y<=a[2].y+.001 for a in q["items"])
        q,=[q for q in paths if curve(q)]
        yy=q["items"][0][1].y
        fmt=lambda a:round(a,6)
        points=[]
        for _,a,b in q["items"]:
            if abs(a.x-b.x)<.0001 and b.y-a.y>.0001:
                points.append([fmt(years*(a.x-x0)/(xe-x0)),fmt((y0-b.y)/(y0-yy))])
        median=next(x for x,y in points if y<=.5)
        fig=2 if i==5 else 4
        s5=next((y for x,y in reversed(points) if x<=5),1) if fig==4 else None
        outputs.append({"figure":fig,"pdf_page":i+1,"steps_years_then_survival":points,"median_read_from_steps_years":median,
          "at_risk_at_printed_ticks_visual":risk,"blue_curve_survival_at_five_years":s5})
    return outputs

def live(d):
    hs={}
    names=("cheung25.pdf","cheung25.xml","nanjing22pdf.pdf","nanjing26.pdf","nanjing26-final.pdf",
           "caps22.pdf","caps24.xml","caps24s1.pdf","yuan20.json","ru21.json","low93.json",
           "caps5reg.json","bei22.html","bei24.html","survey23.html")
    for n in names:
        if n.endswith(".pdf"):
            hs[n]=hashlib.sha256((d/n).read_bytes()).hexdigest()
    hk=ET.parse(d/"cheung25.xml")
    cat={}
    for tr in table(hk,"Table 1").findall(".//tbody/tr"):
        cs=row(tr)
        if len(cs)==9 and any(cs[0].startswith(k) for k in
          ("Male","Acute","Smok","Insulin","Other","Metfor","Statin","Aspirin","Non-st","Gastro","Histam","Proton")):
            name=cs[0]
            cat[name]=[[intv(cs[2]),intv(cs[3]),cs[4]],[intv(cs[6]),intv(cs[7]),cs[8]]]
    assert len(cat)==12 and list(cat)[0]=="Male"
    hkp=pdf(d,"cheung25.pdf","-layout")
    orig=hkp.split("Table S5 Characteristics",1)[1].split("BMI at baseline",1)[0]
    S5=[]
    rg=r"^\s*(\S.*?)\s+([\d,]+) \([\d.]+\)\s+([\d,]+) \([\d.]+\)\s+([\d,]+) \([\d.]+\)\s+(<?\d+\.\d+)\s+([\d,]+) \([\d.]+\)\s+([\d,]+) \([\d.]+\)\s+(<?\d+\.\d+)\s*$"
    for li in orig.splitlines():
        m=re.match(rg,li)
        if m:
            nm,all_,a,b,p,c,e,q=m.groups()
            S5.append([nm,[intv(a),intv(b),p],[intv(c),intv(e),q]])
    assert len(S5)==12,[r[0] for r in S5]
    assert "including outcome and candidate predictors" in fl(pdf(d,"cheung25.pdf","-raw"))
    assert "five imputed datasets" in fl(pdf(d,"cheung25.pdf","-raw"))
    assert "1-year PC and 3-year PC" in fl(pdf(d,"cheung25.pdf","-raw"))
    cutoff={}
    k=0
    for tr in table(hk,"Table 3").findall(".//tbody/tr"):
        x=row(tr)
        if x[0] in ("1-year PC","3-year PC"):
            k=x[0]
            cutoff[k]=[]
        else:cutoff[k].append(x)
    assert all(len(v)==5 for v in cutoff.values()) and len(cutoff)==2 and "14.634" in hkp
    assert "inverse of PPV) to sensitivity" in fl(pdf(d,"cheung25.pdf","-raw"))
    assert "189 (0.16%)" in fl(hkp)

    caps2=fl(pdf(d,"caps22.pdf","-raw"))
    assert "4,462 person-years of surveillance" in caps2
    assert "5,041 person-years of sur-" in caps2
    assert all(a in caps2 for a in ("160 person-years","3.84 years","median survival of 9.8 years","7/9, 77.8%"))
    figs=extract_curves(d/"caps22.pdf")

    b=ET.parse(d/"caps24.xml")
    label=xt(table(b,"Table 1").find("caption"))
    assert "26 High-Risk Individuals Diagnosed With PDAC During Screening" in label
    t2=table(b,"Table 2")
    ypop={}; astage=[]
    for tr in t2.findall(".//tbody/tr"):
        x=row(tr)
        if re.match(r"(1998-2010|2011-2015|2016-2021)",x[0]):ypop[x[0][:9]]=[intv(a) for a in x[1:4]]
        if x[0] in ("I","II","III","IV") and len(x)>=4 and x[0] not in {r[0] for r in astage}:astage.append([x[0],*[intv(a) for a in x[1:4]]])
    assert len(ypop)==3 and len(astage)==4
    assert any("higher proportion of stage I cancers (31% vs 10%)" in xt(p) for p in b.findall(".//p"))
    assert any("September 12, 2024" in xt(p) and "middle initial" in xt(p) for p in b.findall(".//p"))
    s1=pdf(d,"caps24s1.pdf","-layout")
    sy=s1.split("eTable 1. Characteristics",1)[1].split("Tumor Location - no. (%)",1)[0]
    suby=[]
    for li in sy.splitlines():
        m=re.match(r"^\s*(\d{4})\s*[–-]\s*(\d{4})\s+(.*)$",li)
        if m:
            suby.append([m[1]+"-"+m[2],*[int(a) for a in re.findall(r"(\d+)\s*\(",m[3])]])
    assert len(suby)==3 and all(len(v)==5 for v in suby)
    ss=fl(s1)
    assert "stopped or late for surveillance (n=6)" in ss and "N=18" in ss
    assert "20 144 95 [86, 100] 61 [40, 93]" in ss
    assert "26" in caps2 and "9.8 years" in caps2
 
    z22=fl(pdf(d,"nanjing22pdf.pdf","-raw"))
    e26=fl(pdf(d,"nanjing26.pdf","-raw"))
    f26=fl(pdf(d,"nanjing26-final.pdf","-raw"))
    assert re.search(r"0\.6\s*%、\s*1\.0\s*%\s*和\s*1\.3\s*%",z22)
    assert "among individuals with new-onset diabetes, unintentional weight loss exceeding 3.6 kg within 2 years" in e26
    assert "tional weight loss exceeding 3.6 kg within two years was" in f26 and "HR = 6.75" in f26
    for n,q in [
      ("yuan20.json",["6.75","1.92","400 incident cases","334 incident cases","neither exposure","recent-onset diabetes"]),
      ("ru21.json",["24/965","0.2%, 0.8%, and 1.5%","since the onset of CP"]),
      ("low93.json",["2015 subjects","at least 2 years","1.8 percent","4.0 percent"])]:
        doc=json.loads((d/n).read_text())
        v=" ".join(fl(x["text"]) for a in doc for y in a["documents"] for x in y["passages"])
        assert all(a in v for a in q),(n,q)
    sv=norm_html(d,"survey23.html")
    assert "4462人接受监测" in sv and "I期6例" in sv.replace("Ⅰ","I")
    q22=norm_html(d,"bei22.html")
    q24=norm_html(d,"bei24.html")
    assert "9.8年" in q22 and "57.9%" in q22
    assert "I期10例" in q24.replace("Ⅰ","I") and "61.7个月" in q24
    dsg=json.loads((d/"caps5reg.json").read_text())["protocolSection"]["designModule"]
    assert dsg["designInfo"]["interventionModel"]=="SINGLE_GROUP" and dsg["designInfo"]["allocation"]=="NON_RANDOMIZED"
    return {"pdf_sha256":hs,"HK_cat":cat,"HK_cat_before_imputation":S5,"HK_table3":cutoff,
            "CAPS22_vector_curves":figs,"CAPS22_exposure_and_figures_printed":{"cap5":4462,"all":5041,"cap5_screen_events":9,"cap5_all_events":10,
              "all_screen_events":19,"all_events":26,"cap5_stage_both_modes":[7,6]},
            "CAPS24_main_years":ypop,"CAPS24_stage_from_main_table":astage,"CAPS24_s1_years":suby,
            "new_diabetes_table_jama_primary_independently_read":{"joint_more_than_8lb_and_recent_diabetes":[28,17021,6.75,6.44],
            "reference_no_diabetes_and_no_weight_loss":[318,2043907],"more_than_8lb_and_no_diabetes":[103,307034,1.70,1.67],
            "overall_weight_loss_more_than_8lb_HR":1.92,"further_specific_subset_rates_per_100000":[400,334]}}

if o.initialize:
    assert o.raw_dir
    (here/"source-values.json").write_text(json.dumps(live(o.raw_dir),ensure_ascii=False,indent=2)+"\n")
S=json.loads((here/"source-values.json").read_text())
if o.raw_dir: assert live(o.raw_dir)==S

def disp(p,s):
    return p<float(s[1:]) if s.startswith("<") else abs(p-float(s))<0.5*10**(-len(s.split('.')[-1]))+1e-12
def chis(a,b,N,n,k=1,corr=False):
    m0,m1=N*k,n*k
    ph=(a+b)/(N+n)
    d=abs(b/n-a/N)
    if corr:d=max(0,d-.5*(1/m0+1/m1))
    return math.erfc(d/math.sqrt(2*ph*(1-ph)*(1/m0+1/m1)))
raw={x[0]:x for x in S["HK_cat_before_imputation"]}
alias={"Other antidiabetic drug":"Other antidiabetic drugs","Statin":"Statins",
 "Non-steroidal anti-inflammatory drugs":"NASIDS","Gastrointestinal drug":"Gastroprotective agents",
 "Histamine 2 receptor antagonists":"H2RAs","Proton pump inhibitors":"PPIs"}
fit={(k,c):[0,0] for k in range(1,21) for c in (False,True)}
u=[]
for j,(name,xx) in enumerate(S["HK_cat"].items()):
    for h,((a,b,p),(N,n)) in enumerate(zip(xx,[(117039,82),(116932,189)])):
        nm=alias.get(name,name)
        a0,b0,p0=raw[nm][h+1]
        same=(a,b)==(a0,b0)
        if name!="Smoker":assert same,(name,nm,a,b,a0,b0)
        for (k,c),v in fit.items():
            ok=disp(chis(a,b,N,n,k,c),p)
            v[0]+=bool(ok); v[1]+=bool(ok and same)
        u.append({"characteristic":name,"years":[1,3][h],"NoPC_PC_events":[a,b],"base_N":[N,n],
             "published_after_imputation":p,"published_before_imputation":p0,"identical_counts_in_before_table":same,
             "Pearson_1x":chis(a,b,N,n),"Pearson_5x":chis(a,b,N,n,5),"Pearson_6x":chis(a,b,N,n,6),
             "Yates_before_if_identical":chis(a,b,N,n,corr=True) if same else None})
assert fit[(6,False)]==[24,22]
assert [k for k,v in fit.items() if v[0]==24]==[(6,False)]
assert sum(disp(r["Yates_before_if_identical"],r["published_before_imputation"]) for r in u if r["identical_counts_in_before_table"])==22

nns=[]
for h,rows in S["HK_table3"].items():
    for x in rows:
        spec,se,t,ppv,nt,fi,reported=x
        le,pe=float(se),float(ppv)/100
        v=1/(le*pe)
        sewidth=.5*10**-len(se.split('.')[-1]); pwidth=.005*10**-len(ppv.split('.')[-1])
        interval=[1/((le+sewidth)*(pe+pwidth)),1/((le-sewidth)*(pe-pwidth))]
        y={"horizon":h,"target_specificity":spec,"printed_sensitivity":se,"printed_PPV_percent":ppv,"printed_NNS":int(reported),
             "per_expected_detection_in_flagged_only":1/pe,"specified_composite_metric":v,"rounded_composite_from_displayed_values":round(v),
             "composite_possible_range_from_rounding_displayed_inputs":interval,"published_integer_possible_under_nearest_rounding":interval[0]<int(reported)+.5 and interval[1]>int(reported)-.5}
        if spec=="0.999":
            witness=next((b,n) for n in range(1,150) for b in range(1,n+1) if disp(100*b/n,ppv))
            assert witness==(6,41)
            y["smallest_integer_PPV_witness"]=witness
        nns.append(y)
assert sum(r["published_integer_possible_under_nearest_rounding"] for r in nns)==9

c=S["CAPS22_exposure_and_figures_printed"]
caps={"cap5_all_person_years_per_event_conditional":c["cap5"]/c["cap5_all_events"],
      "cap5_screen_person_years_per_event_conditional":c["cap5"]/c["cap5_screen_events"],
      "cap5_enrolled_participants_per_screen_event":1461/c["cap5_screen_events"],
      "case_count_needed_for_exact_160_person_years":c["cap5"]/160,
      "all_event_rate_per_1000_with_all_case_numerator":1000*c["all_events"]/c["all"],
      "all_event_rate_per_1000_with_screen_only_numerator":1000*c["all_screen_events"]/c["all"],
      "vector_survival_figures":S["CAPS22_vector_curves"]}
assert 3.83<caps["vector_survival_figures"][0]["median_read_from_steps_years"]<3.85
assert 9.79<caps["vector_survival_figures"][1]["median_read_from_steps_years"]<9.81

cap24={"table2_years":S["CAPS24_main_years"],"s1_years":S["CAPS24_s1_years"],"stage_groups_from_main_table2":S["CAPS24_stage_from_main_table"]}
cap24["s1_missing_from_exhaustive_columns"]=[N-sum(r[i+1] for r in cap24["s1_years"]) for i,N in enumerate((24,510,20,414))]
assert cap24["s1_missing_from_exhaustive_columns"]==[21,471,18,404]
cap24["feasible_year_counts_in_known_location_subset_24_from_main_26"]=[
   [max(0,r[0]-2),r[0]] for r in cap24["table2_years"].values()]
cap24["stage_I_actual_actual_stage_II_same_31_percent_candidate"]=[10/26,8/26]
y=S["new_diabetes_table_jama_primary_independently_read"]
cut3=[round(100*24/965,6),[.6,1.,1.3],[.2,.8,1.5]]
print(json.dumps({"HK_cat_chisquare_uniform_integer_multiplier_matches_all_and_unchanged_columns":
 {str(k)+(" Yates" if c else " Pearson"):v for (k,c),v in fit.items()},
 "HK_cat_Rubin_repetition_control":u,"HK_composite_and_PPV_recalculation":nns,"CAPS22":caps,"CAPS24":cap24,
 "Yuan_primary_forms_and_observed_person_year_rates":{"inputs":y,
 "recent_diabetes_weight_loss":100000*y["joint_more_than_8lb_and_recent_diabetes"][0]/y["joint_more_than_8lb_and_recent_diabetes"][1],
 "neither_exposure":100000*y["reference_no_diabetes_and_no_weight_loss"][0]/y["reference_no_diabetes_and_no_weight_loss"][1]},
 "China_chronic_pancreatitis":{"percent_Ru24_965":cut3[0],"consensus_values":[.6,1.,1.3],"Ru_values_since_CP_onset":[.2,.8,1.5]}},ensure_ascii=False,indent=2))

