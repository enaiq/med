#!/usr/bin/env python3
"""Audit the published PD-L1 table, forest plot rows and model calculations.

Default: stdlib only; downloads hash-pinned original files into an ignored cache.
Optional --pixels checks markers in the standalone archive figures and in the
native PDF image streams with Pillow and PyMuPDF.
"""
import argparse
import hashlib
import itertools
import json
import math
import pathlib
import re
import urllib.request
import xml.etree.ElementTree as ET

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/"
ASSETS = {
    "Hu JATS": ("PMC5732416.1/PMC5732416.1.xml", "3770bcbee55252a3df9f216c2cf7f78cf10cd8efe4491bf874ff07db179019bb"),
    "Hu PDF": ("PMC5732416.1/PMC5732416.1.pdf", "68ef5582026ecd9a205e0c6a664fcdec2cd538d0e154f5ca1658d688c304e92f"),
    "Qiu JATS": ("PMC6437873.1/PMC6437873.1.xml", "6e0042aefb12ef3f31138d62da816870e173d05d20ac141a6a4954bc8c5e5bdf"),
    "Qiu PDF": ("PMC6437873.1/PMC6437873.1.pdf", "a7ab3666ff3ce59ca4eb560af2d9f15681475fa84c327e146cde18b7cede625b"),
    "Qiu Fig 2": ("PMC6437873.1/12885_2019_5466_Fig2_HTML.jpg", "595eee158574271497f0389207ca07e1b242b02627b817cc22ee9dd85c207aab"),
    "Zeng JATS": ("PMC6986088.1/PMC6986088.1.xml", "dae86d2506dd1d8b7ce962ed5acbe4802919dad65adb404186368128189cc222"),
    "Zeng PDF": ("PMC6986088.1/PMC6986088.1.pdf", "adaaad3e525e0c091a21814a936f5b16a20744d00ce0c867e6fb529912c7d7eb"),
    "Zeng Fig 2": ("PMC6986088.1/12885_2020_6550_Fig2_HTML.jpg", "9ffb7117f9b5c6d4e8dce8ded357526cdc44bf3e1d6fe7dd1d7731cc9f827dae"),
    "Zeng Fig 3": ("PMC6986088.1/12885_2020_6550_Fig3_HTML.jpg", "7d27796676c84c3f3c6c6dfd4a504de3522bad4cc1369bccfb0bcf8ead0c18cc"),
    "Zeng Fig 6": ("PMC6986088.1/12885_2020_6550_Fig6_HTML.jpg", "f8a1ca769a995ec9fcc91bf76c2952af3a13dca3d4ebb6a4c17480268652fbbd"),
}
Z = 1.959963984540054
# Independent transcriptions from numerals printed on the original forest plots.
ZENG = [
    ("Kiyasu", 1.81, 1.05, 3.11), ("Xing", 2.42, 1.03, 5.67),
    ("Dong", 4.74, 1.10, 20.48), ("Fang", 1.95, 1.00, 3.79),
    ("Kwon", .43, .15, 1.22), ("Hu", 1.61, 1.40, 10.23),
]
QIU = [
    ("Kiyasu", 1.81, 1.05, 3.11), ("Xing", 2.42, 1.03, 5.67),
    ("Kwon", .43, .15, 1.22), ("Dong", 4.74, 1.10, 20.48),
    ("Four", 7.70, 1.60, 37.20), ("Bledsoe", .29, .06, 1.25),
    ("Hu", 4.05, 1.61, 10.23), ("Fang", 2.55, .96, 6.73),
    ("Liu", 4.63, 1.53, 13.99), ("Ishikawa", 5.72, 1.50, 21.80),
    ("Sun", 1.49, .87, 2.57), ("Kwon HJ", 1.21, .15, 9.98),
]

def text(node):
    return " ".join(" ".join(node.itertext()).split()) if node is not None else ""

def fetch(cache, rel, expected):
    dest = cache/rel
    if dest.is_file():
        raw = dest.read_bytes()
    else:
        req=urllib.request.Request(BASE+rel,headers={"User-Agent":"ResearchIntegrityCheck/1.0"})
        with urllib.request.urlopen(req,timeout=50) as r:
            raw=r.read()
        if hashlib.sha256(raw).hexdigest()!=expected:
            raise ValueError(f"New or unexpected original file at {BASE+rel}")
        dest.parent.mkdir(parents=True,exist_ok=True)
        dest.write_bytes(raw)
    if hashlib.sha256(raw).hexdigest()!=expected:
        raise ValueError(f"Unexpected local file version at {dest}")
    return raw

def convert_table(raw):
    d=ET.fromstring(raw)
    tb=d.find('.//table-wrap[@id="Tab3"]')
    assert text(tb.find("label"))=="Table 3"
    assert [text(c) for c in tb.findall(".//thead/tr")[-1]]==["HR","95% CI","P","HR","95% CI","P"]
    results=[]
    for row in tb.findall(".//tbody/tr"):
        v=[text(c) for c in row]
        for endpoint, i in (("OS",1),("PFS",4)):
            if not v[i+1]:
                continue
            b=float(v[i].replace("−","-").replace(" ",""))
            l,u=map(float,v[i+1].replace("–","-").split("-"))
            logse=lambda x,y:(math.log(y)-math.log(x))/(2*Z)
            twop=lambda a,x,y:math.erfc(abs(a)/(math.sqrt(2)*logse(x,y)))
            rp=[twop(a,x,y) for a,x,y in itertools.product((b-.005,b+.005),(l-.005,l+.005),(u-.005,u+.005))]
            bounds=[min(rp),max(rp)]
            bc=(b-.005,b+.005)
            ec=(.5*math.log((l-.005)*(u-.005)),.5*math.log((l+.005)*(u+.005)))
            results.append({"endpoint":endpoint,"term":v[0],"printed_HR_column":b,
                            "published_CI":[l,u],"published_P":v[i+2],
                            "logCI_midpoint":.5*math.log(l*u),"exp_printed_HR_column":math.exp(b),
                            "compatible_after_exponentiation_and_two_decimal_rounding":max(bc[0],ec[0])<=min(bc[1],ec[1]),
                            "point_on_HR_scale_compatible_with_own_CI":l<=b<=u,
                            "wald_P_reconstructed":twop(b,l,u),"wald_P_rounding_sensitivity":bounds})
    assert len(results)==18 and all(x["compatible_after_exponentiation_and_two_decimal_rounding"] for x in results)
    return results

def pool(rows, random=True):
    p=[math.log(x) for _,x,l,u in rows]
    v=[((math.log(u)-math.log(l))/(2*Z))**2 for _,x,l,u in rows]
    w=[1/x for x in v]
    fixed=sum(x*y for x,y in zip(p,w))/sum(w)
    q=sum(y*(x-fixed)**2 for x,y in zip(p,w))
    dof=len(rows)-1
    c=sum(w)-sum(x*x for x in w)/sum(w)
    tau2=max(0,(q-dof)/c) if random else 0.0
    wr=[1/(x+tau2) for x in v]
    m=sum(x*y for x,y in zip(p,wr))/sum(wr)
    se=1/math.sqrt(sum(wr))
    ci=(m-Z*se,m+Z*se)
    return {"pooled_HR":math.exp(m),"CI":[math.exp(z) for z in ci],
            "log_HR":m,"log_CI":ci,"normal_P":math.erfc(abs(m/se)/math.sqrt(2)),
            "I_squared_pct":100*max(0,(q-dof)/q) if q else 0.0,"tau2":tau2,
            "HR_CI_includes_one":ci[0]<=0<=ci[1],"fixed_Q":q,
            "study_weights_pct":{r[0]:100*x/sum(wr) for r,x in zip(rows,wr)}}

def qiu_subgroups(raw):
    r=ET.fromstring(raw)
    t1=r.find('.//table-wrap[@id="Tab1"]')
    t2=r.find('.//table-wrap[@id="Tab2"]')
    parsed=[]
    for tr in t1.findall(".//tbody/tr"):
        c=[text(td) for td in tr]
        sm=re.fullmatch(r"(\d+(?:\.\d+)?) \((\d+(?:\.\d+)?)[–-](\d+(?:\.\d+)?)\)",c[-2])
        if sm is None:
            assert c[-2]=="NA"
            continue
        n=sum(int(j) for j in c[4].split("/"))
        parsed.append({"author":c[0],"country":c[1],"cutoff":float(c[3]),"sample":n,
                       "original_OS_fields":list(sm.groups()),"numeric_OS_fields":list(map(float,sm.groups()))})
    assert len(parsed)==12
    asia={"China","Korea","Japan"}
    opts={
        "overall":lambda x:True,
        "≥ 0.3":lambda x:x["cutoff"]>=.3,
        "<0.3":lambda x:x["cutoff"]<.3,
        "Asian region":lambda x:x["country"] in asia,
        "Non-Asian region":lambda x:x["country"] not in asia,
        "China":lambda x:x["country"]=="China",
        "Others":lambda x:x["country"]!="China",
    }
    printed={}
    for tr in t2.findall(".//tbody/tr"):
        c=[text(td) for td in tr]
        if c[0] in opts:
            printed[c[0]]={"number_of_studies":int(c[1]),"participants":int(c[2]),
                            "HR":c[3],"CI":c[4].split("–"), "P":c[5],
                            "I2":c[6],"heterogeneity_P":c[7]}
    out={}
    for name,p in opts.items():
        ss=[x for x in parsed if p(x)]
        rs=pool([(z["author"],*z["numeric_OS_fields"]) for z in ss])
        out[name]={"from_Table1_number_of_studies":len(ss),"from_Table1_participants":sum(z["sample"] for z in ss),
                   "included_studies":[z["author"] for z in ss],"DL_or_fixed_if_tau_zero":rs,
                   "as_published_Table2":printed.get(name)}
    q=out["overall"]["DL_or_fixed_if_tau_zero"]
    high=out["≥ 0.3"]
    assert high["as_published_Table2"]["HR"]==f'{q["pooled_HR"]:.3f}'
    assert high["as_published_Table2"]["CI"]==[f"{v:.3f}" for v in q["CI"]]
    assert high["from_Table1_number_of_studies"]==5 and high["from_Table1_participants"]==845
    assert round(high["DL_or_fixed_if_tau_zero"]["pooled_HR"],3)==1.895
    assert out["<0.3"]["as_published_Table2"]["P"]=="0.009"
    assert round(out["<0.3"]["DL_or_fixed_if_tau_zero"]["normal_P"],3)==.090
    assert out["Asian region"]["as_published_Table2"]["CI"][1]=="9.980"
    assert round(out["Asian region"]["DL_or_fixed_if_tau_zero"]["CI"][1],3)==3.564
    k=next(z for z in parsed if z["author"]=="Kwon HJ")
    assert float(out["Asian region"]["as_published_Table2"]["CI"][1])==k["numeric_OS_fields"][2]
    assert [out[z]["from_Table1_number_of_studies"] for z in ["China","Others"]]==[5,7]
    assert [out[z]["as_published_Table2"]["number_of_studies"] for z in ["China","Others"]]==[7,5]
    return {"input_from_original_Table1":parsed,"subgroup_results":out}

def pixel_checks(a):
    from io import BytesIO
    from PIL import Image
    import fitz

    def read(raw):
        return Image.open(BytesIO(raw)).convert("RGB")

    def dark(im,x,y):
        p=im.getpixel((x,y))
        return sum(p)<360 and max(p)-min(p)<36

    def black_span(im, xrange, yrange):
        return [x for x in xrange if any(dark(im,x,y) for y in yrange)]

    def peak(im,xvals,ys):
        counts={x:sum(dark(im,x,y) for y in ys) for x in xvals}
        best=max(counts.values())
        assert best
        x=[x for x,v in counts.items() if v==best]
        return sum(x)/len(x),best

    def forest(im, archive_size, native_info, bound_window, glyph_window, ticks, axis_last, original):
        fw=im.width/archive_size[0];fh=im.height/archive_size[1]
        xr=lambda a,b:range(round(a*fw),round(b*fw)+1)
        yr=lambda a,b:range(round(a*fh),round(b*fh)+1)
        marker, count=peak(im,xr(*glyph_window[0]),yr(*glyph_window[1]))
        pts=black_span(im,xr(*bound_window[0]),yr(*bound_window[1]))
        px=[ticks[0]*fw,ticks[1]*fw]
        x_to_hr=lambda x:math.exp((x-px[0])*math.log(axis_last)/(px[1]-px[0]))
        assert len(pts)>10
        return {"size":im.size,"native_pdf":native_info,
                "axis_x_1_and_right_tick":px,"right_tick_HR":axis_last,
                "Hu_marker_x":marker,"marker_peak_dark_count":count,
                "Hu_interval_xs":[min(pts),max(pts)],"Hu_pixel_HR":x_to_hr(marker),
                "Hu_pixel_CIs":[x_to_hr(min(pts)),x_to_hr(max(pts))],
                "pixel_expected_marker_if_original_HR_approximately_4p05":px[0]+(px[1]-px[0])*math.log(original)/math.log(axis_last)}

    def pdf_graph(pdf, page, xref):
        d=fitz.open(stream=a[pdf],filetype="pdf")
        assert xref in [g[0] for g in d[page-1].get_images(full=True)]
        image=d.extract_image(xref)["image"]
        return read(image), {"file":pdf, "page":page, "xref":xref,
                             "sha256_encoded_image_stream":hashlib.sha256(image).hexdigest()}

    zr=read(a["Zeng Fig 3"]); qr=read(a["Qiu Fig 2"])
    zargs=((709,491),((337,461),(336,337)),((347,352),(333,341)),(324,491),20.5,4.05)
    qargs=((778,571),((390,503),(292,292)),((443,450),(288,298)),(366,572),37.2,4.05)
    def chk(im,info,args):
        size,bounds,glyph,ticks,last,orig=args
        return forest(im,size,info,bounds,glyph,ticks,last,orig)
    zprint=chk(zr,None,zargs);qprint=chk(qr,None,qargs)
    zp,zi=pdf_graph("Zeng PDF",5,175)
    qp,qi=pdf_graph("Qiu PDF",5,153)
    zn=chk(zp,zi,zargs);qn=chk(qp,qi,qargs)
    assert abs(zprint["Hu_pixel_HR"]-1.61)<.1 and abs(zn["Hu_pixel_HR"]-1.61)<.1
    assert abs(qprint["Hu_pixel_HR"]-4.05)<.16 and abs(qn["Hu_pixel_HR"]-4.05)<.16
    sensitive=read(a["Zeng Fig 6"])
    s_native,s_info=pdf_graph("Zeng PDF",8,231)
    ticks=[(129,-.15),(223,.05),(456,.53),(688,1.01),(762,1.16)]
    avgx=sum(x for x,y in ticks)/len(ticks);avgy=sum(y for x,y in ticks)/len(ticks)
    g=sum((x-avgx)*(y-avgy) for x,y in ticks)/sum((x-avgx)**2 for x,y in ticks)
    b=avgy-g*avgx
    modes={}
    hu_px_native,hu_n_native=peak(s_native,range(265,281),range(727,749))
    for rec, y, xs in [("Kiyasu",67,(125,138)),("Xing",152,(138,149)),
                       ("Dong",236,(176,187)),("Fang",321,(131,142)),
                       ("Kwon",406,(367,377)),("Hu",490,(176,186))]:
        xx,n=peak(sensitive,range(xs[0],xs[1]+1),range(y-6,y+7))
        modes[rec]={"row_y":y,"lower_tick_x":xx,"black_support":n,"log_scale_lower_limit":g*xx+b}
    assert modes["Hu"]["log_scale_lower_limit"]<-.02
    return {"Zeng Fig 3 archived JPG":zprint,"Zeng Fig 3 PDF native":zn,
            "Qiu Fig 2 archived JPG":qprint,"Qiu Fig 2 PDF native":qn,
            "Zeng Fig 6 lower interval endpoints":modes,"Zeng Fig 6 log_HR_zero_x":-b/g,
            "Zeng Fig 6 PDF native":{**s_info,"Hu_lower_tick_x":hu_px_native,"black_support":hu_n_native,
                                     "log_HR_zero_x_from_archive_axis_in_native_scale":(-b/g)*s_native.width/sensitive.width}}

def main():
    g=argparse.ArgumentParser()
    g.add_argument("--cache",type=pathlib.Path,default=pathlib.Path(".audit-source"))
    g.add_argument("--pixels",action="store_true")
    args=g.parse_args()
    a={k:fetch(args.cache,*v) for k,v in ASSETS.items()}
    hu=convert_table(a["Hu JATS"])
    th="10.1186/s40880-017-0262-z"
    refs={}
    for k in ["Qiu JATS","Zeng JATS"]:
        p=ET.fromstring(a[k])
        refs[k]=[text(v.find("label")) for v in p.findall(".//ref")
                 if any(text(i)==th for i in v.findall('.//pub-id[@pub-id-type="doi"]'))]
        assert len(refs[k])==1
    hu_pdl=next(x for x in hu if x["endpoint"]=="OS" and x["term"]=="PD-L1 expression in tumor cells")
    supplied=pool(ZENG)
    corrected=pool(ZENG[:-1]+[next(row for row in QIU if row[0]=="Hu")])
    absent=pool(ZENG[:-1])
    qiu_control=pool(QIU)
    assert [round(supplied["pooled_HR"],2), *[round(x,2) for x in supplied["CI"]]]==[1.70,1.05,2.74]
    assert [round(qiu_control["pooled_HR"],2), *[round(x,2) for x in qiu_control["CI"]]]==[2.13,1.34,3.38]
    qiu_strata=qiu_subgroups(a["Qiu JATS"])
    js={"asset_provenance":{k:{"url":BASE+v[0],"sha256":v[1]} for k,v in ASSETS.items()},
        "Hu_Table3_OS_PFS_rows":hu,"Hu_pdl1_reported":hu_pdl,
        "negative_number_in_HR_heading_count":sum(x["printed_HR_column"]<0 for x in hu),
        "published_point_outside_CI_count_on_printed_HR_scale":sum(not x["point_on_HR_scale_compatible_with_own_CI"] for x in hu),
        "forest_rows_citing_Hu":refs,"Zeng_Fig3_printed_rows":ZENG,"Qiu_Fig2_printed_rows":QIU,
        "Zeng_Fig3_published_summary":{"HR":1.70,"CI":[1.05,2.74],"I2_percent":47.2,"Hu_weight_percent":14.29},
        "DL_from_Zeng_printed_rows":supplied,"fixed_from_Zeng_printed_rows":pool(ZENG,False),
        "DL_from_Zeng_replacing_Hu_by_Qiu_input_only":corrected,"DL_from_Zeng_removing_Hu":absent,
        "DL_from_Zeng_leave_one_out":{row[0]:pool(ZENG[:i]+ZENG[i+1:]) for i,row in enumerate(ZENG)},
        "DL_from_Qiu_printed_rows_positive_control":qiu_control,
        "Qiu_Table1_to_Table2_subgroup_validation":qiu_strata}
    if args.pixels:
        js["raw_pixel_placement"]=pixel_checks(a)
    print(json.dumps(js,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
