#!/usr/bin/env python3
"""R80: exact percentage grids and public Table 1/2 algebra. Aggregate-only.

Run: python verify.py [--check-official-abstract]
Requires SciPy for selected Pearson chi-square controls. The numerical audit
uses the frozen public-value transcription; unavailable source PDF bytes are
not replaced by local fabricated files.
"""
import argparse
from decimal import Decimal
import hashlib
from html.parser import HTMLParser
from itertools import product
import json
import math
from pathlib import Path
import urllib.request

from scipy.stats import chi2_contingency


def pct_tenths(s):
    return int(Decimal(s)*10)


def ceil_div(a,b):
    return -(-a//b)


def units_matching(n,p):
    """k for which 1000*k/n rounds to the printed tenths-of-percent p."""
    low=max(0,ceil_div((2*p-1)*n,2000))
    hi=min(n,ceil_div((2*p+1)*n,2000)-1)
    return list(range(low,hi+1))


def pair(pcts,n):
    a,b=map(pct_tenths,pcts)
    return [{"pos":i,"neg":n-i,"TP":x,"TN":y}
            for i in range(1,n)
            for x in units_matching(i,a) for y in units_matching(n-i,b)]


def first_shared(nums,limit=5000):
    for n in range(1,limit+1):
        res=[units_matching(n,p) for p in nums]
        if all(res):
            return {"n":n,"counts_by_caption":res}
    raise AssertionError("upper search bound reached")


def roc(obj):
    out={}
    for name,co in obj["cohorts"].items():
        if name=="outcome":
            continue
        n=co["n"]
        rows=[(r["sensitivity_pct"],r["specificity_pct"]) for r in obj["reported_pairs"][name]]
        detail=[]
        for r,pcts in zip(obj["reported_pairs"][name],rows):
            a,b=map(pct_tenths,pcts)
            d={"published":r,"only_full_size_tables":pair(pcts,n)}
            if name=="dev":
                P,N=co["PSCI"],co["normal"]
                d["published_class_sizes"]={"PSCI":P,"normal":N}
                d["with_PSCI_positive"]={"TP_counts":units_matching(P,a),"TN_counts":units_matching(N,b)}
                d["with_normal_positive"]={"TP_counts":units_matching(N,a),"TN_counts":units_matching(P,b)}
                d["closest_rates_with_actual_PSCI_label"] = [
                    min((abs(100*k/m-float(target)),k,100*k/m) for k in range(m+1))[1:]
                    for target,m in zip(pcts,(P,N))]
                rescues=[]
                for p,j in product(range(1,P+1),range(1,N+1)):
                    ps=units_matching(p,a); ns=units_matching(j,b)
                    if ps and ns:
                        rescues.append((p+j,p,j,ps,ns))
                m,p,j,ps,ns=max(rescues)
                d["smallest_pair_specific_exclusion_example"]={"omitted":n-m,"pos":p,"neg":j,"TP":ps,"TN":ns}
            detail.append(d)
        ensure_shared=[]
        for f,g in product((False,True),repeat=2):
            x=rows[0][::-1] if f else rows[0]
            y=rows[1][::-1] if g else rows[1]
            p,q=[tuple(map(pct_tenths,z)) for z in zip(x,y)]
            P,N=first_shared(p),first_shared(q)
            needed=P["n"]+N["n"]
            assert needed > n
            # Exhaustive negative check up to report size as a second method.
            ep=[i for i in range(1,n) if all(units_matching(i,t) for t in p)]
            en=[i for i in range(1,n) if all(units_matching(i,t) for t in q)]
            assert not any(i+j<=n for i in ep for j in en)
            ensure_shared.append({"transposed_pair_1":f,"transposed_pair_2":g,"minimum_positive":P,
                                 "minimum_negative":N,"absolute_minimum_shared_n":needed})
        out[name]={"advertised_total":n,"performance_pairs":detail,
                   "same_analysis_set_minimum_over_flips":min(a["absolute_minimum_shared_n"] for a in ensure_shared),
                   "same_analysis_set_orientations":ensure_shared}
    # Familiar synthetic control, output only its counts and exact match.
    control=pair(["80.5","73.1"],211)
    assert {"pos":118,"neg":93,"TP":95,"TN":68} in control
    out["same_precision_control"]={"pair":["80.5","73.1"],"n":211,"subset_of_solutions":[{"pos":118,"neg":93,"TP":95,"TN":68}]}
    return out


def groups(o):
    n=o["cohorts"]["dev"]["normal"]
    p=o["cohorts"]["dev"]["PSCI"]
    def bcount(a):
        return [sum(r[i] for r in a) for i in (1,2)]
    def compare(rows):
        x=float(chi2_contingency([r[1:3] for r in rows],correction=False).statistic)
        return {"count_column_sums":bcount(rows),"Pearson_chi2":x}
    def reported_pct_matches(a):
        return all(r[1] in units_matching(n,pct_tenths(r[3])) and r[2] in units_matching(p,pct_tenths(r[4])) for r in a)
    result={}
    for k,v in o["table1"].items():
        if k == "column_order":
            continue
        r=[a[:] for a in v["values"]]
        t={"original_aggregate_rows":r,"labels":v["labels"],"printed_chi2":v["printed_chi2"]}
        if len(r)>1:
            t["displayed_order"]=compare(r)
            t["displayed_values_fit_col_header_normal_93_PSCI_118"]=reported_pct_matches(r)
        if k in ("lesion_site","SSRS"):
            m=[x[:] for x in r]
            for i,row in enumerate(m):
                if k=="lesion_site" or i==1:
                    row[1],row[2],row[3],row[4]=row[2],row[1],row[4],row[3]
            assert reported_pct_matches(m)
            assert bcount(m)==[n,p]
            t["specific_column_exchange"]=compare(m)
            t["reordered_aggregate_rows"]=m
        if k=="MRS":
            t["row_count_sums_from_both_groups"]=[sum(a[1:3]) for a in r]
            t["printed_n"]=[a[0] for a in r]
            assert t["row_count_sums_from_both_groups"]==t["printed_n"][::-1]
        if k=="hyperhomocysteinaemia":
            t["printed_n"]=r[0][0]
            t["sum_positive"]=sum(r[0][1:3])
            t["derived_total_minus_sum_positive"]=n+p-t["sum_positive"]
            t["pearson_chi2_from_positive_cells"]=compare([r[0],[196,n-r[0][1],p-r[0][2]]])["Pearson_chi2"]
        result[k]=t
    return result


def iv(s):
    v=Decimal(s); d=Decimal(5)*Decimal(10)**(v.as_tuple().exponent-1)
    return float(v-d),float(v+d)


Z=1.959963984540054


def clip_line(poly,a,b,c):
    if not poly:
        return []
    out=[]
    for old,new in zip(poly[-1:]+poly[:-1],poly):
        v=a*old[0]+b*old[1]-c
        w=a*new[0]+b*new[1]-c
        if (v<=1e-13)!=(w<=1e-13):
            f=v/(v-w)
            out.append((old[0]+f*(new[0]-old[0]),old[1]+f*(new[1]-old[1])))
        if w<=1e-13:
            out.append(new)
    return out


def possible_wald(B,S,W,O,L,U,flip=False):
    a,b=iv(B)
    if flip:
        a,b=-b,-a
    c,d=iv(S)
    shape=[(a,c),(a,d),(b,d),(b,c)]
    for k,v in [(0,O),(-Z,L),(Z,U)]:
        lo,hi=map(math.log,iv(v))
        shape=clip_line(shape,1,k,hi)
        shape=clip_line(shape,-1,-k,-lo)
    lo,hi=map(math.sqrt,iv(W))
    sign=1 if (a+b)>0 else -1
    shape=clip_line(shape,-sign,lo,0)
    shape=clip_line(shape,sign,-hi,0)
    return bool(shape)


def regression(o):
    out={}
    for name,B,S,W,O,L,U in o["table2"]["rows"]:
        b=float(B);s=float(S)
        ORcenter=[math.exp(b+k*s) for k in (0,-Z,Z)]
        Ccenter=[math.exp(-b+k*s) for k in (0,-Z,Z)]
        a,d=iv(B); c,e=iv(S)
        vals=[[math.exp(a+min(k*c,k*e)),math.exp(d+max(k*c,k*e))] for k in (0,-Z,Z)]
        raw=[O,L,U]
        separate=[max(lo,iv(v)[0])<=min(hi,iv(v)[1]) for (lo,hi),v in zip(vals,raw)]
        out[name]={"beta":B,"SE":S,"printed_Wald":W,"printed_OR_and_CI":raw,"unrounded_at_printed_beta":ORcenter,
                   "unrounded_at_opposite_beta":Ccenter,"individually_plausible_at_printed_sign":separate,
                   "jointly_plausible_including_Wald_at_printed_sign":possible_wald(B,S,W,O,L,U),
                   "jointly_plausible_including_Wald_at_opposite_sign":possible_wald(B,S,W,O,L,U,flip=True)}
    selected=out["NIHSS_5_15"]
    assert selected["individually_plausible_at_printed_sign"]==[False]*3
    assert not selected["jointly_plausible_including_Wald_at_printed_sign"] and selected["jointly_plausible_including_Wald_at_opposite_sign"]
    control=sum(all(v["individually_plausible_at_printed_sign"]) for v in out.values())
    assert control==11
    return {"rows":out,"individual_rounding_controls_matching_all_three":control,
            "joint_rounding_controls_matching_all_with_Wald":sum(v["jointly_plausible_including_Wald_at_printed_sign"] for v in out.values())}


class Meta(HTMLParser):
    def __init__(self):
        super().__init__()
        self.data={}
    def handle_starttag(self,tag,attrs):
        if tag=="meta":
            a=dict(attrs)
            if a.get("name","").startswith("citation_"):
                self.data[a["name"]]=a.get("content","")


def check_official(url,o):
    req=urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(req,timeout=25) as h:
        b=h.read(1_000_000)
    p=Meta()
    p.feed(b.decode("utf-8"))
    assert p.data["citation_doi"]==o["article"]["doi"]
    a=p.data["citation_abstract"]
    for token in ("211","145","80.5%","73.0%","86.5%","68.4%","0.842","0.839"):
        assert token in a, token
    print("publisher abstract metadata verified; current HTML SHA-256 "+hashlib.sha256(b).hexdigest(),file=__import__("sys").stderr)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--check-official-abstract",action="store_true")
    opt=p.parse_args()
    root=Path(__file__).resolve().parent
    o=json.loads((root/"source-values.json").read_text(encoding="utf-8"))
    if opt.check_official_abstract:
        s=json.loads((root/"sources.json").read_text(encoding="utf-8"))
        check_official(s["publisher_record"]["url"],o)
    result={"doi":o["article"]["doi"],"ROC_integer_grid":roc(o),
            "Table_1_alignment":groups(o),"Table_2_sign_and_Wald":regression(o)}
    print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
