#!/usr/bin/env python3
"""Compare population-based cancer-survival releases and citation windows."""
from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal
from itertools import product
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

HERE=Path(__file__).resolve().parent
NMS={"Oral cavity and pharynx":"Oral/Pharynx","Oesophagus":"Esophagus",
     "Colon–rectum":"Colon-rectum","Leukaemia":"Leukemia","All sites":"All","All cancers":"All"}

def name(s):
    return NMS.get(s.strip(),s.strip())

def pdftxt(p):
    return subprocess.run(["pdftotext","-layout",str(p),"-"],check=True,capture_output=True).stdout.decode()

def ntab(root, i):
    return [[ ''.join(c.itertext()).strip() for c in row ]
              for row in root.findall(".//table-wrap")[i].findall(".//tr")]

def ci(s):
    v=s.replace("·",".").replace("−","-").replace("–",",")
    a=re.findall(r"-?\d+(?:\.\d+)?",v.replace(" to "," ,").replace("(–","(-"))
    return [float(z) for z in a]

def oldtable(p):
    records={}
    for line in p.read_text().splitlines():
        if not line.strip(): continue
        label, cases, *cells = [q.strip() for q in line.split("|")]
        records[name(label)]={"count":int(re.sub(r"[^0-9]","",cases)),
            "four_period_published_values":[ci(x) for x in cells[:4]], "published_slope_ci": ci(cells[4])}
    assert len(records)==27 and records["All"]["count"]==659732
    return records

def followup_flow(s):
    sub=s.split("Supplementary Table 4.",1)[1].split("Supplementary Table 5.",1)[0]
    flow=[]
    for line in sub.splitlines():
        if not re.match(r"^\s*20\d{2}(?:-20\d{2})?\s+\d+\s+\d",line): continue
        core=re.sub(r"\s*\([^)]*\)", "", line).split()
        v=[int(j.replace(",","")) for j in core[1:8]]
        flow.append({"entry_period":core[0],"registries":v[0],"records":v[1],"errors":v[2],
                  "DCO":v[3],"non_first_primary":v[4],"age_out_of_range":v[5],"final":v[6]})
    assert len(flow)==6
    return flow

def supplement_weights(s):
    sub=s.split("Supplementary Table 3.",1)[1].split("Supplementary Table 4.",1)[0]
    weights={}
    for line in sub.splitlines():
        m=re.match(r"^\s*([^0-9]+?)\s+((?:\d+\s+){5}100)\s*$",line)
        if not m: continue
        groups=list(map(int,m[2].split()))
        assert sum(groups[:5])==100
        weights[name(m[1])]=groups[:5]
    assert len(weights)==27
    return weights

def read2024_history(s, names):
    sec=s.split("Supplementary Table 5.",1)[1]
    records={}
    # The positive controls comprise the first four matching historical windows;
    # the final two columns are stored alongside them to keep the window labels.
    for ln in sec.splitlines():
        for n in sorted(names,key=len,reverse=True):
            if not re.match(r"^\s*"+re.escape(n)+r"\s+\d",ln): continue
            tail=re.sub(r"^\s*"+re.escape(n)+r"\s+","",ln)
            fields=re.findall(r"-?\d+\.\d+\s*\([^()]+\)",tail)
            if len(fields)<6: continue
            records[n]=[ci(x) for x in fields[:6]]
            break
    assert len(records)==27
    return records

def from_raw(raw):
    rt=ET.parse(raw/"PMC11401485.1.xml").getroot()
    body=" ".join("".join(q.itertext()) for q in rt.findall("./body//p"))
    body=re.sub(r"\s+"," ",body)
    assert all(x in body for x in ["6,545,514","89,661","34,845","9082","6,410,940",
                "The cohort approach was used","A hybrid approach","43.7%","45.9%","47.7%"])
    counts=ntab(rt,0)[1:]
    head=ntab(rt,1)[1:]
    main=ntab(rt,2)[2:]
    srcsupp=pdftxt(raw/"mmc1.pdf")
    oldsup=pdftxt(raw/"zeng2018sup.pdf")
    assert "were more recent data on follow-up than on cancer incidence" in oldsupsafe(oldsup) or \
        ("Figure S1. Structure of cohort, period and hybrid" in oldsup and "followed up to Dec 31, 2015" in oldsup)
    assert "patients diagnosed during 2003-13" in oldsup
    assert "We used updated weight" in srcsupp
    r2018=ET.parse(raw/"zeng2018pubmed.xml").getroot()
    abstract=" ".join("".join(q.itertext()) for q in r2018.findall(".//AbstractText"))
    apart=re.sub(r"\s+"," ",abstract)
    assert "2003 to 2013" in apart and ("659 732" in apart or "659732" in apart)
    st=ET.parse(raw/"PMC10293178.1.xml").getroot()
    sbody=" ".join("".join(q.itertext()) for q in st.findall("./body//p"))
    assert "a total of 659,732 cancer cases diagnosed during 2012–2015" in sbody, sbody[:350]
    assert "December 31, 2021" in sbody
    weights=supplement_weights(srcsupp)
    past=oldtable(HERE/"zeng2018-t3-native-table.txt")
    hist=read2024_history(srcsupp,weights)
    return {"new_table_1":counts,"new_table_2":head,"new_table_3":main,
        "zeng_new_main_flow":{"initial":6545514,"exclusions":[89661,34845,9082],"final":6410940},
        "new_s4_flow":followup_flow(srcsupp),"new_s3_ages":weights,"old_all_ages":[7,12,23,29,29],
        "new_s5_17_regs_6_windows":hist,"old_2018_all_entries_and_4_windows":past,
        "shandong_table_1":ntab(st,0)[2:],
        "registry_inclusion":{"received":323,"pre_qc_regions":32,"drop":42,"final":281,"final_regions":31},
        "new_scope_snippets":{"new_entry_year":[2008,2019],"new_latest_estimate":[2019,2021],
          "old_entry_year":[2003,2013],"old_latest_estimate":[2012,2015]},
        "policy_baseline_and_targets":{"2015_label":40.5,"2022_threshold":43.3,"2030_threshold":46.6}}
    
def oldsupsafe(s): return re.sub(r"\s+"," ",s)

def n(s):
    return 0 if s=="/" else int(s.replace(",",""))

def wls(cells, published):
    # With intercept, slope uses positive products of pairwise observation weights.
    # Under the printed normal CIs, variance is proportional to squared width.
    # Let printed endpoints and points range independently +/-0.05 for conservative bounds.
    out = {}
    h=.05
    for mode in ("variance", "unweighted", "inverse_variance"):
        weights=[]
        for y,lo,hi in cells:
            width=hi-lo
            assert width>2*h
            w0=lambda d: d*d if mode=="variance" else 1/(d*d) if mode=="inverse_variance" else 1.0
            q=(w0(width-2*h),w0(width+2*h))
            weights.append((w0(width),min(q),max(q)))
        n=d=n0=n1=d0=d1=0.0
        for j in range(1,len(cells)):
            for i in range(j):
                dx=j-i; dy=cells[j][0]-cells[i][0]
                p,q,r=[weights[i][k]*weights[j][k] for k in range(3)]
                n += p*dx*dy
                d += p*dx*dx
                prod=[aw*dyb for aw in (q,r) for dyb in (dy-2*h,dy+2*h)]
                n0+=min(prod)*dx
                n1+=max(prod)*dx
                d0+=q*dx*dx
                d1+=r*dx*dx
        outer=[nn/dd for nn in (n0,n1) for dd in (d0,d1)]
        # With other coordinates fixed, b is fractional-linear in each positive
        # weight (no squared self-products), and linear in each point estimate.
        # Thus the extrema on this enlarged independent box occur at corners.
        ep=[]
        for ww in product(*[(q,r) for _,q,r in weights]):
            den=0.; coef=[0.]*len(cells)
            for j in range(1,len(cells)):
                for i in range(j):
                    k=(j-i)*ww[i]*ww[j]
                    den+=(j-i)*k
                    coef[i]-=k
                    coef[j]+=k
            center=sum(c*row[0] for c,row in zip(coef,cells))/den
            slop=h*sum(abs(q) for q in coef)/den
            ep.extend((center-slop,center+slop))
        assert min(outer)-1e-8<=min(ep)<=max(ep)<=max(outer)+1e-8
        b=n/d
        out[mode]={"central_slope":round(b,8),"absolute_delta":round(abs(b-published),8),
             "enlarged_box_rounding_interval":[round(min(ep),8),round(max(ep),8)],
             "compatible_with_printed_rounding": not (max(ep)<published-h or min(ep)>published+h)}
    return out

def slope_tests(data):
    s18=data["old_2018_all_entries_and_4_windows"]
    a={nm:wls(row["four_period_published_values"],row["published_slope_ci"][0])
       for nm,row in s18.items()}
    b={row[0]:wls([ci(x) for x in row[1:5]],ci(row[5])[0]) for row in data["new_table_3"]}
    def combine(rows):
        return {mode:{"within_0_06_at_central_values":sum(row[mode]["absolute_delta"]<=.06 for row in rows.values()),
             "compatible_with_rounding":sum(row[mode]["compatible_with_printed_rounding"] for row in rows.values())}
            for mode in ("variance","unweighted","inverse_variance")}
    return {"older_summary":combine(a),"newer_summary":combine(b),"older_by_cancer":a,"newer_by_cancer":b}

def main(v):
    a=v["new_table_1"]
    final=[n(a[-1][i]) for i in [1,3,5]]
    tcount=[sum(n(row[i]) for row in a[:-1]) for i in [1,3,5]]
    assert tcount==final==[6410940,3484698,2926242] and final[0]==sum(final[1:])
    assert all(n(row[1])==n(row[3])+n(row[5]) for row in a)
    zf=v["zeng_new_main_flow"]
    zcalc=zf["initial"]-sum(zf["exclusions"])
    closed=[]
    for j in v["new_s4_flow"]:
        out=dict(j)
        out["final_recalculated"]=j["records"]-sum(j[k] for k in ["errors","DCO","non_first_primary","age_out_of_range"])
        out["matches"]=j["final"]==out["final_recalculated"]
        closed.append(out)
    assert all(z["matches"] for z in closed)
    assert zcalc-zf["final"]==986 and closed[0]["non_first_primary"]-zf["exclusions"][1]==9 and closed[0]["age_out_of_range"]==977
    dc={k:n(val) for k,val, *_ in a}
    store_top=["Lung","Colon-rectum","Stomach","Liver","Breast"]
    rounded=sum(Decimal(r[2]) for r in a if r[0] in store_top)
    shared_count=sum(dc[q] for q in store_top)
    low_group=["Pancreas","Liver","Gallbladder","Esophagus","Lung"]
    filters={}
    for fname,x in [("five_most_common",store_top),("five_lowest_survival",low_group)]:
        m=sum(dc[q] for q in x)
        filters[fname]={"count":m,"share_pct":round(100*m/final[0],8)}
    s18=v["old_2018_all_entries_and_4_windows"]; s24=v["new_s5_17_regs_6_windows"]
    w18=v["old_all_ages"]; W=v["new_s3_ages"]
    wchange=[]; eq=0; whole=0
    aifs=[]
    for nm,dt in s18.items():
        if W[nm]!=w18:
            wchange.append(nm)
        for i,pts in enumerate(dt["four_period_published_values"]):
            whole+=1
            latest=s24[nm][i]
            if pts==latest: eq+=1
            else: aifs.append({"row":nm,"window_index":i, "old":pts,"new":latest})
    assert eq==80 and whole==108 and len(wchange)==7 and len(aifs)==28
    assert {c["row"] for c in aifs}==set(wchange)
    sds=[]; fields=[]
    for item in v["shandong_table_1"]:
        raw_name, icd, cn1, cn2, st1, st2 = item
        nm=name(raw_name)
        if nm=="Total":
            nm="All"
        assert nm in s18, item
        num=int(re.match(r"[0-9,]+",cn2.replace(" ", ""))[0].replace(",",""))
        eqcount=(num==s18[nm]["count"])
        st=ci(st2)
        comp=s18[nm]["four_period_published_values"][3]
        sds.append({"row":nm,"shandong_n":int(re.match(r"[0-9,]+",cn1.replace(" ",""))[0].replace(",","")),
            "china_headed_2012_15_n":num,"china_original_all_2003_13_n":s18[nm]["count"],
            "count_same_as_entire_older_study":eqcount,"china_2012_15_printed_survival":st,
            "survival_same_as_older_estimate":st==comp})
    assert len(sds)==27 and all(x["count_same_as_entire_older_study"] and x["survival_same_as_older_estimate"] for x in sds)
    t24_s17=s24["All"][-1][0]
    t24_s47=ci(next(row for row in v["new_table_3"] if row[0]=="All")[4])[0]
    t24_a281=ci(next(row for row in v["new_table_2"] if row[0]=="All")[1])[0]
    assert [t24_a281,t24_s47,t24_s17]==[43.7,45.9,47.7]
    specific=[(r[0],ci(r[1])[0]) for r in v["new_table_2"] if r[0] not in ("All","All others")]
    n_rank=1+sum(z>28.7 for _,z in specific)
    assert len(specific)==25 and n_rank==21
    return {"new_full_cohort_by_sex_positive_control":final,"body_exclusions":{
                "print_implied_final_from_three":zcalc,"main_vs_final_gap":zcalc-zf["final"],
                "number_explained_by_new_s4_ages":closed[0]["age_out_of_range"],
                "number_explained_by_nonfirst_typography":closed[0]["non_first_primary"]-zf["exclusions"][1]},
            "all_6_new_s4_closed_flows":closed,
            "table_1_share_controls":filters, "top_five_sum_of_printed_percentages":float(rounded),
            "latest_2019_21_281_47_17":{"281":t24_a281,"47":t24_s47,"17":t24_s17},
            "earliest_vs_new_national_same_17_periods":{
              "rows_every_historical_ci_and_point_agreeing_except_weights":eq,"paired_period_rows":whole,
              "exact_7_weight_changes":{nm:W[nm] for nm in wchange},"only_28_changed_period_rows":aifs},
            "two_releases_slopes":slope_tests(v),
            "current_25_cancer_lung_survival_rank":n_rank,"current_cancers_lower_than_lung":[k for k,y in specific if y<28.7],
            "all_27_shandong_national_rows":sds}

if __name__ == "__main__":
    p=ArgumentParser()
    p.add_argument("--raw-dir",type=Path)
    p.add_argument("--freeze",action="store_true")
    opt=p.parse_args()
    fn=HERE/"source-values.json"
    if opt.raw_dir:
        V=from_raw(opt.raw_dir)
        if opt.freeze:
            fn.write_text(json.dumps(V,ensure_ascii=False,indent=2)+"\n")
        else:
            assert V==json.loads(fn.read_text())
    else:
        V=json.loads(fn.read_text())
    print(json.dumps(main(V),ensure_ascii=False,indent=2))
