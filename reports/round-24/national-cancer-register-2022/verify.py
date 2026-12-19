#!/usr/bin/env python3
"""Audit printed national cancer registries, precision and source correspondence."""
from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal as D
from html import unescape
import json
from pathlib import Path
import re
from subprocess import run
import xml.etree.ElementTree as E

HERE = Path(__file__).resolve().parent
SEX = ["all", "male", "female"]
NA = set(["-", "—", "–", ""])
H = D(".005")
SCALE = D(10000)

def text(node):
    return "".join(node.itertext()).strip()

def dec(s):
    return D(0) if s in NA else D(s)

def asn(x):
    return float(x)

def normal_raw(s):
    return re.sub(r"\\u([0-9a-fA-F]{4})",lambda m:chr(int(m[1],16)),s).replace(r'\"','"').replace(r'\n','\n')

def strip_tags(txt):
    return re.sub(r"\s+", " ", unescape(re.sub(r"<[^>]+>","",txt))).strip()

def pdf_txt(fn):
    return run(["pdftotext","-layout",str(fn),"-"],check=True,capture_output=True).stdout.decode("utf-8")

def html_cma(fn):
    s = normal_raw(fn.read_text())
    a = {}
    for part in re.finditer(r'<table-wrap id="(T\d+)".*?</table-wrap>',s,re.S):
        table=part[0]
        a[part[1]]=[[strip_tags(v) for v in re.findall(r"<t[dh](?:\s[^>]*)?>(.*?)</t[dh]>",row,re.S)]
                 for row in re.findall(r"<tr(?:\s[^>]*)?>(.*?)</tr>",table,re.S)]
    assert set(a)=={f"T{x}" for x in range(1,8)}
    assert "C50（男性）" in a["T1"][-1][1]
    assert "发病前5位的恶性肿瘤占全部恶性肿瘤的57.4%" in strip_tags(s)
    return a

def jats_tables(fn):
    return [[[text(c) for c in row] for row in t.findall(".//tr")][2:]
            for t in E.parse(fn).getroot().findall(".//table-wrap")[:2]]

def raw_read(raw):
    c=html_cma(raw/"zheng-cn-pub.html")
    en=jats_tables(raw/"PMC11256708.1.xml")
    pup=E.parse(raw/"zheng-cn-pubmed.xml").getroot()
    abstracts=" ".join(text(x) for x in pup.findall(".//AbstractText"))
    assert "female breast cancer 357 200" in abstracts and "女性乳腺癌35.72万" in abstracts
    def num(s): return int(s.replace(" ","").replace(",",""))
    p=pdf_txt(raw/"iarc2022china.pdf")
    fq = re.findall(r"^\s*(Lung|Colorectum|Thyroid|Liver|Stomach|Breast|All cancers)\s{2,}(\d+(?: [0-9]{3})*)\s{2,}",p,re.M)
    iarc_ranks={k:num(v) for k,v in fq}
    dp=p.split("\f")[0]
    tot=re.search(r"Number of new cancer cases\s+(\d[\d ]+?)\s{2,}(\d[\d ]+?)\s{2,}(\d[\d ]+?)\s*\n",dp)
    dth=re.search(r"Number of cancer deaths\s+(\d[\d ]+?)\s{2,}(\d[\d ]+?)\s{2,}(\d[\d ]+?)\s*\n",dp)
    pop=re.search(r"^Population\s+(\d[\d ]+?)\s{2,}(\d[\d ]+?)\s{2,}(\d[\d ]+?)\s*\n",dp,re.M)
    assert all([tot,dth,pop]) and len(iarc_ranks)==7, [(m is not None) for m in [tot,dth,pop]]+[iarc_ranks]
    assert "919 sub-national" in p and "Country-specific data source: No data" in p
    nu = {}
    for year in [2024,2025]:
        x=raw/f"nhsa{year}.pdf"
        s=pdf_txt(x)
        normalized=re.sub(r"\s+", "", s)
        assert normalized.count("排名第五")>=2 and "51.71" in s and "20.10" in s
        nu[str(year)]=normalized.count("排名第五")
    orig24=jats_tables(raw/"PMC13731668.1.xml")
    inc24=[r for r in orig24[0] if r[1]=="Breast"][0]
    death24=[r for r in orig24[1] if r[0]=="Breast"][0]
    v=assemble(c, en, {k:[num(z) for z in val.groups()] for k,val in
         [("incidence",tot),("deaths",dth),("population",pop)]},iarc_ranks,nu,inc24,death24)
    assert v["iarc_2022_rank_both"]["All cancers"]==v["iarc_exact"]["incidence"][2]
    us_ab=E.parse(raw/"us-china-pubmed.xml").getroot()
    us_ab=" ".join(text(x) for x in us_ab.findall(".//AbstractText"))
    assert "The top three malignant tumors in China were breast cancer (11.5%), prostate cancer (9.7%) and lung cancer (9.5%)" in us_ab
    assert "乳腺癌（11.5%）、前列腺癌（9.7%）和肺癌（9.5%）是美国发病前3位" in us_ab
    us_now=pdf_txt(raw/"iarc2024usa.pdf")
    assert "2 462 729" in us_now and "(2024 estimates, version 1.0)" in us_now
    v["downstream"]={"us_2022_iarc_legacy_public_page":{"total":2380189,
        "cases":{"breast":274375,"prostate":230125,"lung":226033},
        "china_cases":{"breast_female":357161,"prostate":134156,"lung":1060584}},
        "2024_edition_at_same_US_url":2462729,
        "yi_2024_reported_china_world_share_percent":23.9,
        "yi_2024_reported_china_cases_10000":482.5,
        "yi_2024_reported_world_cases_10000":1997.6,
        "yi_source_precision_half_unit_10000":0.05}
    return v

def assemble(c, en, iarc, iarc_ranks, nu, inc24, death24):
    out={"cma_icd":c["T1"][1:], "cma":{k:c[k][2:] for k in ["T2","T3","T4","T5","T6","T7"]},
         "jncc": en, "iarc_exact": iarc, "iarc_2022_rank_both": iarc_ranks, "nhsa_mentions":nu,
         "independent_2024_estimate": {"incidence_row":inc24,"mortality_row":death24}}
    return out

def exact_components(rows,col,totalfirst):
    if not totalfirst:
        rows = rows[-1:]+rows[:-1]
    v = rows[0][col]
    pieces=[r[col] for r in rows[1:] if r[col] not in NA]
    tot=dec(v); comp=sum(map(D,pieces))
    z=H*(len(pieces)+1)
    return {"printed_all":asn(tot),"printed_sum":asn(comp),"components":len(pieces),
            "minimum_rounding_gap":asn(max(D(0),abs(tot-comp)-z)), "abs_gap":asn(abs(tot-comp)),
            "maximum_rounding_gap":asn(z), "rounding_intervals_overlap":abs(tot-comp)<=z}

def audit(v):
    cn=v["cma"]; en=v["jncc"]; icd=v["cma_icd"]
    def mismatch(a,b,n):return max([D(0),abs(a-b)-D(n)*H])
    matrices={}; cmp=[]; partitions=[]; ic=0; matches=0; both_na=0
    comparisons=0; incompatible_partitions=[]; rates1724=[]
    moments=[("incidence","T2","T3","T4"),("deaths","T5","T6","T7")]
    for si,(kind,nat,urban,rur) in enumerate(moments):
        A=cn[nat]; B=en[si]
        assert len(A)==len(B)==25 and len(icd)==25
        cn_reordered=A[1:]+A[:1]
        assert cn_reordered[0][0]=="口腔癌" and cn_reordered[-1][0]=="全部恶性肿瘤"
        for ix,(a,b) in enumerate(zip(cn_reordered,B)):
            expect=(icd[ix+1] if ix<24 else icd[0])
            assert expect[0]==a[0]
            for sex,off in zip(SEX,[0,3,6]):
                for nm,ci,ei in [("count",1+off,2+off),("world_asr",3+off,4+off)]:
                    s,t=a[ci],b[ei]
                    if s in NA and t in NA:
                        both_na+=1
                        continue
                    assert (s not in NA) and (t not in NA)
                    comparisons+=1
                    if D(s)==D(t):
                        matches+=1
                    else:
                        cmp.append({"outcome":kind,"row_cn":a[0],"row_en":b[0],"sex":sex,"field":nm,
                                    "cma":asn(D(s)),"jncc":asn(D(t)),"cma_minus_jncc":asn(D(s)-D(t))})
        for sex,co in zip(SEX,[0,3,6]):
            for ver, rows, cc, natf in [("CMA",A,1+co,True),("JNCC",B,2+co,False)]:
                matrices[f"{kind}_{sex}_{ver}"]=exact_components(rows,cc,natf)
        for a,b,c in zip(A,cn[urban],cn[rur]):
            assert a[0]==b[0]==c[0]
            for sex,k in zip(SEX,[1,4,7]):
                if a[k] in NA or b[k] in NA or c[k] in NA: continue
                p,q,r=map(D,[a[k],b[k],c[k]])
                z=mismatch(p,q+r,3)
                row={"outcome":kind,"row":a[0],"sex":sex,"printed_national":asn(p),"printed_urban":asn(q),
                     "printed_rural":asn(r),"min_gap_persons":int(z*SCALE),"absolute_printed_gap":asn(abs(p-q-r))}
                partitions.append(row)
                if z>0:incompatible_partitions.append(row)
    inc=v["iarc_2022_rank_both"]
    chosen=["Lung","Colorectum","Thyroid","Liver"]; den=inc["All cancers"]
    fifth={}
    for k in ("Breast","Stomach"):
        n=sum(inc[j] for j in chosen+[k])
        fifth[k]={"count":inc[k],"top_five_sum":n,"share_of_total_pct":round(100*n/den,7)}
    male_x=inc["Stomach"]-inc["Breast"]+1
    assert male_x==1512 and den==4824703
    ranks={
        "iarc_counts_order_including_female_breast":sorted([k for k in inc if k!="All cancers"],key=lambda k:-inc[k]),
        "printed_5th_compared_at_fixed_category":fifth,
        "minimal_males_needed_to_change_stomach_vs_breast_rank":male_x,
    }
    iarc=v["iarc_exact"]
    for si,(kind,_,_,_) in enumerate(moments):
        for j,(sex,off) in enumerate(zip(SEX,[0,3,6])):
            i=[2,0,1][j]
            count=iarc[kind][i]
            population=iarc["population"][i]
            cr=D(count)*D(100000)/D(population)
            ex=en[si][-1]
            assert abs(cr-D(ex[3+off]))<=H and abs(D(count)/SCALE-D(ex[2+off]))<=H
            rates1724.append({"group":sex,"outcome":kind,"iarc_exact_n":count, "population":population,
                "model_rate_per_100000_recomputed":round(float(cr),7),"JNCC_crude_rate_printed":float(ex[3+off])})
    assert comparisons==276 and matches==268 and both_na==24 and len(cmp)==8
    assert all(x["row_cn"]=="其他恶性肿瘤" and x["sex"]!="female" for x in cmp)
    assert len(partitions)==138 and len(incompatible_partitions)==1 and incompatible_partitions[0]["min_gap_persons"]==50
    m=v["independent_2024_estimate"]
    ref_2024={"incidence_male":int(m["incidence_row"][5].replace(",","")),
              "incidence_male_segi":float(m["incidence_row"][7]),
              "deaths_male":int(m["mortality_row"][4].replace(",","")),
              "deaths_male_segi":float(m["mortality_row"][6])}
    assert ref_2024=={"incidence_male":4222,"incidence_male_segi":.34,"deaths_male":1690,"deaths_male_segi":.13},ref_2024
    u=v["downstream"]; old=u["us_2022_iarc_legacy_public_page"]
    us_pct={k:round(n/old["total"]*100,1) for k,n in old["cases"].items()}
    china_pct={k:round(n/den*100,1) for k,n in old["china_cases"].items()}
    fa,fb,fh=[D(str(u[k])) for k in ("yi_2024_reported_china_cases_10000",
         "yi_2024_reported_world_cases_10000","yi_source_precision_half_unit_10000")]
    yi_pct=[round(float(100*(fa-fh)/(fb+fh)),7),round(float(100*(fa+fh)/(fb-fh)),7)]
    assert list(us_pct.values())==[11.5,9.7,9.5] and round(float(100*fa/fb),1)==24.2
    assert yi_pct[0]>23.95
    return {"both_articles_shared_numerical_cells":comparisons,"matching":matches,"both_na":both_na,
            "all_8_mismatches":cmp,"component_totals_12_tests":matrices,"national_urban_rural_count_tests":len(partitions),
            "rounding_incompatible_urban_rural":incompatible_partitions, "2022_IARC_exact_count_rank":ranks,
            "2022_IARC_crude_rate_controls":rates1724,"different_year_2024_male_breast_control":ref_2024,
            "NHSA_document_phrase_mentions":v["nhsa_mentions"],
            "China_US_country_check":{"IARC_US_2022_shares_rounded_pct":us_pct,
             "IARC_China_2022_shares_rounded_pct":china_pct,
             "IARC_US_2024_cases_distinct_release":u["2024_edition_at_same_US_url"]},
            "Yi_2024_share_check":{"reported_pct":u["yi_2024_reported_china_world_share_percent"],
               "reported_counts_rounded_pct_possible_range":yi_pct}}

if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--raw-dir",type=Path)
    p.add_argument("--freeze",action="store_true")
    a=p.parse_args()
    datafile=HERE/"source-values.json"
    if a.raw_dir:
        v=raw_read(a.raw_dir)
        if a.freeze:
            datafile.write_text(json.dumps(v,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
        else:
            assert v==json.loads(datafile.read_text())
    else:
        v=json.loads(datafile.read_text())
    print(json.dumps(audit(v),ensure_ascii=False,indent=2))
