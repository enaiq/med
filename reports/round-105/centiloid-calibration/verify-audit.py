#!/usr/bin/env python3
"""Reproduce published, non-individual Centiloid checks (only stdlib by default)."""
import argparse
from decimal import Decimal as D
from fractions import Fraction as Q
from hashlib import sha256
import io
import json
from itertools import combinations, product
from math import comb, erfc, exp, log, pi, sqrt
from pathlib import Path
import re
import subprocess
import unicodedata

P = Path(__file__).resolve().parent
S = json.loads((P / "source-values.json").read_text())
H = S["huang"]
C = H["C-PAS"]
CF = H["Florbetapir_Calibration_fit_published"]

def bounds(value):
    x = D(value)
    half = D(5).scaleb(x.as_tuple().exponent - 1)
    return x - half, x + half

def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])

def arithmetic():
    sb, ib = map(bounds, CF["local_eq4"])
    slope, intercept = map(D, CF["local_eq4"])
    data = {}
    for row, fields in C["summary_pairs"].items():
        names = ["mean", "sample_sd"] if fields["kind"] == "mean_sd" else ["median", "q1", "q3"]
        check = {}
        for name, sv, cv in zip(names, fields["SUVR"], fields["CL"]):
            xl, xh = bounds(sv)
            cl, ch = bounds(cv)
            ints = (D(0),D(0)) if name == "sample_sd" else ib
            il, ih = ints
            lc, hc = sb[0] * xl + il, sb[1] * xh + ih
            inverse_values = [(c-i)/s for c,i,s in product((cl,ch), ints, sb)]
            check[name] = {
                "printed_SUVR":float(sv), "printed_CL":float(cv),
                "CL_at_printed_SUVR":float(slope*D(sv)+(D(0) if name=="sample_sd" else intercept)),
                "CL_range_with_all_rounding":list(map(float,(lc,hc))),
                "printed_CL_range":list(map(float,(cl,ch))),
                "possible_SUVR_range_implied_by_CL":list(map(float,(min(inverse_values),max(inverse_values)))),
                "intersects":overlap((lc,hc),(cl,ch))
            }
        data[row] = check
    return {"checks":data, "disagreements":[[r,k] for r,dd in data.items() for k,x in dd.items() if not x["intersects"]]}

def row_options(cols, total):
    if len(cols)==1:
        if 0 <= total <= cols[0]:
            yield (total,)
        return
    for x in range(max(0,total-sum(cols[1:])),min(cols[0], total)+1):
        for tail in row_options(cols[1:],total-x):
            yield (x,)+tail

def column_totals(rows):
    return tuple(map(sum,zip(*rows)))

def fisher(table):
    # Uniform allocation to labelled rows given row sizes; all mathematics at integer precision.
    row_totals=tuple(map(sum,table)); columns=column_totals(table)
    n=sum(row_totals); nr,nc=len(row_totals),len(columns)
    assert nr>=2 and nc>=2 and min(row_totals)>0 and min(columns)>0
    denominator=1
    for k in row_totals[:-1]:
        denominator*=comb(n,k)
        n-=k
    n=sum(row_totals)
    ncr={(size,k):comb(size,k) for size in range(max(columns)+1) for k in range(size+1)}
    def weight(cols, row):
        out=1
        for p,q in zip(cols,row): out*=ncr[p,q]
        return out
    wobs=1; remaining=columns
    for row in table[:-1]:
        wobs*=weight(remaining,row)
        remaining=tuple(p-q for p,q in zip(remaining,row))
    def table_weights(cols, ind=0, w=1):
        if ind==nr-1:
            assert sum(cols)==row_totals[ind]
            yield w
        else:
            for r in row_options(cols,row_totals[ind]):
                yield from table_weights(tuple(p-q for p,q in zip(cols,r)),ind+1,w*weight(cols,r))
    probability_sum=0; greater_evidence=0; count=0
    for w in table_weights(columns):
        count+=1
        probability_sum+=w
        if w<=wobs: greater_evidence+=w
    assert probability_sum==denominator
    df=(nr-1)*(nc-1)
    ln_gamma=(df/2)*log(2*pi)-((nr*nc-1)/2)*log(n)+(nc-1)/2*sum(map(log,row_totals))+(nr-1)/2*sum(map(log,columns))
    return {"SPSS_Fisher_statistic":-2*(ln_gamma+log(wobs)-log(denominator)),
            "two_sided_exact_P":float(Q(greater_evidence,denominator)),
            "compatible_tables_enumerated":count}

def pearson(table):
    rs=tuple(map(sum,table)); cs=column_totals(table); n=sum(rs)
    ex=[[Q(r*c,n) for c in cs] for r in rs]
    stat=float(sum((Q(x)-e)**2/e for row,er in zip(table,ex) for x,e in zip(row,er) if e))
    df=(len(rs)-1)*(len(cs)-1)
    sf={1:lambda x:erfc(sqrt(x/2)),2:lambda x:exp(-x/2),4:lambda x:exp(-x/2)*(1+x/2)}
    return {"chi_square":stat,"df":df,"asymptotic_P":sf[df](stat),"minimum_expected":float(min(min(t) for t in ex))}

def binary(rows, include_weak):
    return [[a if include_weak else a+b,b+c if include_weak else c] for a,b,c in rows]

def rates(x):
    return {k: {"n":sum(v),"strict_counts":v[2],"plus_weak_counts":v[1]+v[2],
                "strict_percent":100*v[2]/sum(v),"plus_weak_percent":100*(v[1]+v[2])/sum(v)}
            for k,v in x.items()}

def compare_tables():
    table2={"all":list(C["table2"].values())}
    table3={"all":list(C["table3"].values())}
    for target,code in [(table2,"table2"),(table3,"table3")]:
        for (n1,r1),(n2,r2) in combinations(C[code].items(),2): 
            target[f"{n1}_{n2}"]=[r1,r2]
    p2={k:pearson(v) for k,v in table2.items()}
    p3={}
    for k,v in table3.items():
        g=fisher(v); p=pearson(v)
        ref=C["table3_printed"][k]
        joint={
            "three_bins_Pearson":p,
            "three_bins_Fisher_Freeman_Halton":g,
            "printed_chi_square_label_value_and_P":ref,
            "printed_statistic_Fisher_rounded_agrees":round(g["SPSS_Fisher_statistic"],2)==ref[0],
            "printed_P_Fisher_rounded_agrees":round(g["two_sided_exact_P"],3)==ref[1]
        }
        if k in ("all","naMCI_mMCI"):
            joint["merge_intermediate_with_positive"]={"Pearson":pearson(binary(v,True)),"Fisher":fisher(binary(v,True))}
            joint["strict_CL_ge_30"]={"Pearson":pearson(binary(v,False)),"Fisher":fisher(binary(v,False))}
        p3[k]=joint
    a=column_totals(C["table3"].values()); b=column_totals(C["table4_counts"].values()); p=column_totals(C["table2"].values())
    return {"table2":p2, "table3":p3,
            "table2_cohort_bins":p,
            "table2_meanings_rates":rates({**C["table2"],"total":p}),
            "table3_rates":rates(C["table3"]),
            "table4_rates":rates(C["table4_counts"]),
            "table3_subgroups_sum_to_MCI":list(a)==C["table2"]["MCI"],
            "table4_age_subgroups_sum_to_CU":list(b)==C["table2"]["CU"],
            "screening_total":
                {"entered":H["C-PAS"]["source_cohort_n"], "excluded":H["C-PAS"]["excluded"],"analyzed":sum(p)}}

def pool(mu0,mu1,sd0,sd1,n0,n1):
    n=n0+n1
    return ((n0*mu0+n1*mu1)/n,
            sqrt(((n0-1)*sd0**2+(n1-1)*sd1**2+n0*n1/n*(mu0-mu1)**2)/(n-1)))

def fit_checks():
    ni,nj=CF["n_older"],CF["n_young"]
    base=[CF["CL_PiB_older"],CF["CL_PiB_young"],CF["CL_FBP_older"],CF["CL_FBP_young"]]
    xo,xsd,xy,xysd,yo,ysd,yy,yysd=[float(a) for pair in base for a in pair]
    xp,sp=pool(xo,xy,xsd,xysd,ni,nj); yf,sf=pool(yo,yy,ysd,yysd,ni,nj)
    rrlo,rrhi=map(float,bounds(CF["CL_panel_B"][2]))
    rxlo,rxhi=sqrt(rrlo),sqrt(rrhi)
    r=sqrt(float(CF["CL_panel_B"][2]))
    def range_pool(outer,inner):
        m0,s0=map(bounds,outer); m1,s1=map(bounds,inner)
        means=[pool(float(a),float(c),float(b),float(d),ni,nj)[0] for a,b,c,d in product(m0,s0,m1,s1)]
        ds=[pool(float(a),float(c),float(b),float(d),ni,nj)[1] for a,b,c,d in product(m0,s0,m1,s1)]
        # Means positive/negative group ordering never swaps. Variance is monotone in SDs and |mean difference|.
        assert min(m0)>max(m1) and min(s0)>0 and min(s1)>0
        return (min(means),max(means)), (min(ds),max(ds))
    xm,xs=range_pool(base[0],base[1]); ym,ys=range_pool(base[2],base[3])
    br=(rxlo*ys[0]/xs[1],rxhi*ys[1]/xs[0])
    ib=(ym[0]-br[1]*xm[1],ym[1]-br[0]*xm[0])
    sdi=sqrt(sp*sp+sf*sf-2*r*sp*sf)
    bias=yf-xp
    lp=H["standard_PiB_fit_published"]
    a=(float(lp["anchor_AD"])-float(lp["anchor_YC"]))/100
    b,c=map(float,CF["SUVR_panel_A"][:2])
    d,e=map(float,CF["local_eq4"])
    return {
        "combined_n":ni+nj,
        "PiB_and_FBP_CL_pooled_MeanSD": [[xp,sp],[yf,sf]],
        "pooled_point_r":r,
        "intercept_reconstructed_from_rounded_moments":yf-r*sf/sp*xp,
        "slope_reconstructed_from_rounded_moments":r*sf/sp,
        "slope_allowed_by_moments_and_r2_rounding":br,
        "intercept_allowed_by_moments_and_r2_rounding":ib,
        "printed_intercept_rounding":list(map(float,bounds(CF["CL_panel_B"][1]))),
        "published_intercept_interval_intersects":overlap(ib,list(map(float,bounds(CF["CL_panel_B"][1])))),
        "paired_FBP_minus_PiB_CL_difference_from_published_moments": {
            "mean":bias,"sample_sd":sdi,"descriptive_mean_plus_minus_1_96_sd":[bias-1.96*sdi,bias+1.96*sdi]},
        "young_FBP_to_PiB_CL_variance_ratio_from_printed_SD":(yysd/xysd)**2,
        "figure2_r_squared_same_after_affine":CF["CL_panel_B"][2]==CF["SUVR_panel_A"][2],
        "figure1_r_squared_same_after_affine":lp["CL_panel_B"][2]==lp["SUVR_panel_A"][2],
        "eq1_and_eq3_composed_from_rounded_input":[1/(a*b),-((c/b)+float(lp["anchor_YC"]))/a],
        "figure2B_slope_from_affine_of_rounded_2A_and_equations":a*d*b,
        "figure2B_intercept_from_affine_of_rounded_2A_and_equations":d*(b*float(lp["anchor_YC"])+c)+e,
    }

def scale():
    lo,hi=[float(S["klunk"][f"table1_whole_cerebellum_SUVR_anchor_{v}"]) for v in ["YC","AD"]]
    cl=lambda x:100*(x-lo)/(hi-lo)
    refs={}
    for name,value in {"Huang_FBP":CF["local_eq4"],"Navitsky_FBP":S["navitsky"]["reference_equation_GAAIN_full_cerebellum"]}.items():
        m,b=map(float,value)
        refs[name]={str(k):(k-b)/m for k in [0]+H["CL_thresholds"]+[100]}
    return {"standard_PiB_SW_examples":{"0.95":cl(.95),"2.20":cl(2.2)},
            "reporting_FBP_SUVR_thresholds_of_each_pipeline":refs,
            "guide_reference_Jack_Core1_options":S["JACK2024_core1_diagnostic_options_Box2"]}

def lin_public_control():
    l=S["lin2025"]
    n=l["named_group_n"]["C"]
    lower,upper=bounds(l["figure3b_specificity_percent"])
    x0,x1=l["figure3b_pixel_nominal_axes_x_0_1"]
    y1,y0=l["figure3b_pixel_nominal_axes_y_1_0"]
    fx=[(x-x0)/(x1-x0) for x in l["figure3b_pixel_nominal_rises_x"]][1:]
    ty=[(y0-y)/(y0-y1) for y in l["figure3b_pixel_nominal_levels_y"]][:2]
    tol=l["figure3b_conservative_axis_normalized_tolerance"]
    b0,b1=bounds(l["figure3b_AUC"])
    possible=[]
    for nneg in range(1,n):
        for tn in range(nneg+1):
            spec=D(100*tn)/nneg
            if not (lower<=spec<=upper): continue
            npos=n-nneg; fp=nneg-tn
            if abs(fp/nneg - fx[1])>tol: continue
            for fp1 in range(1,fp):
                if abs(fp1/nneg - fx[0])>tol: continue
                ps=[[j for j in range(1,npos) if abs(j/npos-t)<tol] for t in ty]
                for t0,t1 in product(*ps):
                    if t0>=t1: continue
                    auc_num=t0*fp1+t1*(fp-fp1)+npos*(nneg-fp)
                    auc=Q(auc_num,npos*nneg)
                    if not (Q(b0)<=auc<=Q(b1)): continue
                    possible.append({"P":npos,"N":nneg,"first_two_TP_levels":[t0,t1],
                                     "first_two_positive_FPs":[fp1,fp],"TP_at_cutoff":npos,
                                     "TN_at_cutoff":tn,"exact_AUC_fraction":[auc.numerator,auc.denominator],
                                     "AUC":float(auc)})
    nd=l["named_group_n"]["D"]
    sol=[(tn,den) for den in range(1,nd+1) for tn in range(den+1) if lower<=D(100*tn)/den<=upper]
    return {"abstract_n":l["publisher_abstract_total_n"],"A_through_C_sum":sum(l["named_group_n"][x] for x in "ABC"),
            "A_through_D_sum":sum(l["named_group_n"].values()),
            "single_pooled_ROC_matching_C_n":possible,
            "single_fraction_matching_specificity_with_N_le_10":sol}
    
def normalize(x):
    x=unicodedata.normalize("NFKC",x).replace("−","-").replace("⁃","-").replace("‑","-").replace("–","-")
    return re.sub(r'\s+','',x.replace(chr(0x1001B0),"."))

def figure_counts(pdf):
    # Printed symbol components only. Coordinates and pixel data are not output.
    from PIL import Image
    f=H["figure2b_readout"]
    wr,hr=f["reference_render_at_130dpi_size"]
    x0,y0,x1,y1=f["reference_plot_interior_xyxy"]
    all_runs=[]
    for dpi in f["dpis"]:
        cmd=["pdftoppm","-f",str(f["physical_page"]),"-l",str(f["physical_page"]),"-singlefile","-r",str(dpi),str(pdf)]
        im=Image.open(io.BytesIO(subprocess.check_output(cmd))).convert("RGB")
        w,h=im.size; px=im.load()
        t0=f["reference_y_for_0_CL"]*h/hr; t100=f["reference_y_for_100_CL"]*h/hr
        for excess in f["channel_excess_thresholds"]:
            groups={"red_older":set(),"blue_young":set()}
            for y in range(round(y0*h/hr),round(y1*h/hr)+1):
                for x in range(round(x0*w/wr),round(x1*w/wr)+1):
                    r,g,b=px[x,y]
                    if r>110 and r-g>=excess and r-b>=excess: groups["red_older"].add((x,y))
                    if b>100 and b-r>=excess and b-g>=excess: groups["blue_young"].add((x,y))
            extrema={}
            for name,left in groups.items():
                extrema[name]=[]
                while left:
                    seed=left.pop(); q=[seed]; p=[seed]
                    while q:
                        x,y=q.pop()
                        for dx,dy in ((-1,-1),(0,-1),(1,-1),(-1,0),(1,0),(-1,1),(0,1),(1,1)):
                            k=x+dx,y+dy
                            if k in left:
                                left.remove(k); q.append(k); p.append(k)
                    if len(p)>=max(2,round(2*(dpi/130)**2)):
                        yy=[p1[1] for p1 in p]
                        extrema[name].append((min(yy),max(yy)))
            for guard in f["guard_pixels_at_reference"]:
                d=guard*h/hr
                out={}
                for name,boxes in extrema.items():
                    out[name+"_above_100"]=sum(hi<t100-d for lo,hi in boxes)
                    out[name+"_below_0"]=sum(lo>t0+d for lo,hi in boxes)
                all_runs.append(out)
    return {k:min(a[k] for a in all_runs) for k in all_runs[0]}

def optional_sources(base):
    pdf=base/"huang.pdf"
    assert sha256(pdf.read_bytes()).hexdigest()==H["pdf_sha256"]
    def pages(first,last,p):
        return normalize(subprocess.check_output(["pdftotext","-layout","-f",str(first),"-l",str(last),str(p),"-"],text=True))
    def has(s,toks):
        for t in toks:
            assert normalize(t) in s, t
    p34=pages(3,4,pdf); p5=pages(5,5,pdf); p6=pages(6,6,pdf)
    has(p34,["0.523×SUVR_PIB+0.513","CL=179.64×SUVR_Florbetapir-186.95","1.000x+","0.038","57.81±50.61","57.20±54.67","0.90±","3.36","0.86±11.05"])
    for key,row in C["summary_pairs"].items():
        if key.startswith("page"): continue
        s=p6
        u,c=row["SUVR"],row["CL"]
        templ="{0}±{1}" if row["kind"]=="mean_sd" else "{0}({1},{2})"
        has(s,[templ.format(*u),templ.format(*c)])
    has(p5,["55/195","153/214","451/533","126/195"])
    has(p6,["12.71","0.009","98/139","35/41","20/34","22/93","10/11",">81"])
    assert figure_counts(pdf)==H["figure2b_readout"]["expected_conservative_minimum"]
    g=base/"lin-fig3.png"
    if g.exists(): assert sha256(g.read_bytes()).hexdigest()==S["lin2025"]["figure3b_png_full_sha256"]
    a=base/"guideline-rs.html"
    if a.exists():
        s=normalize(a.read_text().replace(chr(92)+"u002F","/"))
        has(s,["将全部AβPET量化数值线性缩放标准化至0~100","新标准规定核心1标志物即AβPET(A)是定性诊断AD的必要条件","10.1002/alz.13859"])
    a=base/"consensus2023.pdf"
    if a.exists():
        s=pages(7,7,a)
        has(s,["将全部淀粉样蛋白PET量化数值线性缩放标准化至0~100"])
        has(pages(12,12,a),["10.1016/j.jalz.2014.07.003"])
    a=base/"review2026.pdf"
    if a.exists():
        has(pages(1,2,a),["SUVR均值分别定义为0CL和100CL","以此为锚点建立"])
        has(pages(4,4,a),[H["doi"]])

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path,help="Optional official-publication checks against local files (see sources).")
    args=p.parse_args()
    if args.source_dir: optional_sources(args.source_dir)
    out={"Huang_affine_summary_checks":arithmetic(),"Huang_count_rechecks":compare_tables(),
         "Huang_calibration_checks":fit_checks(),"Centiloid_definition_and_thresholds":scale(),"Lin_2025_public_Control":lin_public_control(),
         "Huang_Fig2B_printed_marker_minima":H["figure2b_readout"]["expected_conservative_minimum"]}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))

if __name__=="__main__": main()
