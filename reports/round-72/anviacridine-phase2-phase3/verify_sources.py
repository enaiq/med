#!/usr/bin/env python3
"""Check disclosed source anchors against public documents; no login.
Usage
  python3 verify_sources.py --from-dir INPUT_DIRECTORY
  python3 verify_sources.py --from-dir INPUT_DIRECTORY --download
Copy the Word attachment from the OUP article into INPUT_DIRECTORY as ii-supplement.doc.
If OUP full PDF is available, copy it as ii-pub.pdf for an additional primary check.
Requires pdftotext and optionally soffice for the Word attachment.
"""
from argparse import ArgumentParser
from hashlib import sha256
from html import unescape
from json import dumps, loads
from pathlib import Path
from re import S,I,sub,search
from shutil import which
from subprocess import run
from tempfile import TemporaryDirectory
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET

here=Path(__file__).resolve().parent
manifest=loads((here/"sources.json").read_text(encoding="utf-8"))
p=ArgumentParser(description=__doc__)
p.add_argument("--from-dir",type=Path,required=True)
p.add_argument("--download",action="store_true")
ns=p.parse_args()
source={v["id"]:v for v in manifest["sources"]}

def plain(h):
    return unescape(sub("<[^>]*>", " ", sub(r"<(script|style)\b[^>]*>.*?</\1>", " ",h,flags=S|I)))

def squeeze(x):
    return sub(r"\s+", "",x).replace("−","-").replace("＜","<").replace("＞",">")

def text_pdf(f,*flags):
    return run(["pdftotext",*flags,"-layout",str(f),"-"],check=True,capture_output=True).stdout.decode("utf-8")

def selected(f,*pages):
    return "".join(text_pdf(f,"-f",str(page),"-l",str(page)) for page in pages)

def requirements(s,labels):
    return {k:squeeze(v) in squeeze(s) for k,v in labels.items()}

def reg2(f):
    d=loads(f.read_text(encoding="utf-8"))
    prot=d["protocolSection"]; o=prot["outcomesModule"]
    return {
     "NCT01569516": prot["identificationModule"]["nctId"]=="NCT01569516",
     "sole_primary_ADAS":len(o["primaryOutcomes"])==1 and "Cognitive" in o["primaryOutcomes"][0]["measure"],
     "secondary_NPI":sum("neuropsychiatric" in s["measure"].lower() for s in o["secondaryOutcomes"])==1,
     "primary_timeframe":o["primaryOutcomes"][0]["timeFrame"]=="20weeks",
     "registry_api_hasResults_false_at_capture":d["hasResults"] is False
    }

def reg3(f):
    d=loads(f.read_text(encoding="utf-8"))
    prot=d["protocolSection"]; o=prot["outcomesModule"]
    ident=prot["identificationModule"]
    design=prot["designModule"]
    title=ident["officialTitle"].lower()
    summ=prot["descriptionModule"]["briefSummary"].lower()
    mask=design["designInfo"]["maskingInfo"]
    all_out=o["primaryOutcomes"]+o["secondaryOutcomes"]
    return {
     "NCT03283059":ident["nctId"]=="NCT03283059",
     "structured_single_participant":mask["masking"]=="SINGLE" and mask["whoMasked"]==["PARTICIPANT"],
     "design_title_and_summary_double_blind_dummy":all("double-blind" in s and "double-dummy" in s for s in (title,summ)),
     "design_title_and_summary_single_arm_54_weeks":all("single arm" in s and "54 weeks" in s for s in (title,summ)),
     "all_four_outcome_descriptions_three_arms":len(all_out)==4 and all("among three arms" in a["description"] for a in all_out),
     "all_four_outcome_timeframes_spanning_26_and_28":all("26 weeks" in a["timeFrame"] and "28 weeks" in a["timeFrame"] for a in all_out),
     "estimated_n600":design["enrollmentInfo"]=={"count":600,"type":"ESTIMATED"},
     "donepezil_known_active_brand":"aricept" in summ,
     "registry_api_hasResults_false_at_capture":d["hasResults"] is False
    }

def supp(f):
    with TemporaryDirectory(prefix="r72-source-") as work:
        w=Path(work)
        if not which("soffice"):
            raise FileNotFoundError("soffice (LibreOffice) is required to verify the DOC attachment")
        run(["soffice","-env:UserInstallation="+(w/"profile").as_uri(),"--headless","--convert-to","pdf:writer_pdf_Export","--outdir",str(w),str(f.resolve())],check=True,capture_output=True)
        pdf=w/f.with_suffix(".pdf").name
        return (requirements(selected(pdf,1),{
          "appendix1_16w_low_A_vs_D":"A vs D 4.91 <0.001 2.14,5.02 4.68 <0.001 1.97,4.84",
          "appendix1_16w_middle_B_vs_D":"B vs D 4.98 <0.001 2.20,5.09 4.76 <0.001 2.04,4.91",
          "appendix1_16w_high_C_vs_D":"C vs D 7.56 <0.001 4.07,6.94 7.51 <0.001 4.03,6.89"
        })|requirements(selected(pdf,3),{
          "appendix3_16w_both_placebo_15s":"15(25.86)",
          "appendix3_16w_placebo_minimal_worsening":"Minimal worsening 6(10.53) 5(8.93) 5(8.62) 15(28.86)",
          "appendix3_16w_placebo_no_change":"No change 22(38.60) 17(30.36) 19(32.76) 22(37.93)",
          "appendix3_16w_placebo_moderate_worsening":"Moderate worsening 0(0.00) 1(1.79) 0(0.00) 1(1.72)"
        }))

def pubmed(f):
    e=ET.parse(f)
    pub={"".join(n.itertext()).strip() for n in e.findall(".//ArticleId")}
    a={x.get("Label"):"".join(x.itertext()) for x in e.findall(".//AbstractText")}
    source= { "accepted_doi":"10.1093/ageing/afx045" in pub }
    return source|requirements(a["METHOD"],{"ADAS_sole_primary_in_abstract":"ADAS-cog was the primary end point"})|requirements(a["RESULTS"],{"16w_changes_and_group_order":"were 1.4, -2.1, -2.2 and -4.2 for placebo, low-, middle- and high-dose groups", "NPI_group_null":"no significant difference in the change in NPI score among the groups"})

def xref(f):
    j=loads(f.read_text(encoding="utf-8"))["message"]
    return {
       "index_matches_DOI":j["DOI"]=="10.1093/ageing/afx045",
       "publisher_deposited_vor_pdf_id":any("19650579/afx045.pdf" in a["URL"] for a in j.get("link",[])),
       "index_has_no_update_links_at_capture":not (j.get("update-to") or j.get("updated-by") or j.get("relation"))
    }

def cnreg(f):
    h=plain(f.read_text(encoding="utf-8",errors="replace"))
    return requirements(h,{"CTR20160973":"CTR20160973","mirror_structured_actual_enrollment_600":"实际入组人数 国内: 600","mirror_double_blind":"盲法 双盲"})

def pibb(f):
    p15=selected(f,15)
    m15=squeeze(p15); cite_pos=m15.find("octohydroaminoacridine")
    p18=squeeze(selected(f,18))
    return {
      "p1524_direct_citation_81":cite_pos>=0 and "轻至中度AD患者的认知" in m15[cite_pos:cite_pos+200] and "81" in m15[cite_pos:cite_pos+200],
      "p1527_reference_81_matches_Xiao":search(r"\[81\]XiaoS,WangT,MaX",p18) is not None and "767-773" in p18
    }

def cn23(f):
    return requirements(selected(f,2,3),{"26_and_54_single_arm":"26周双盲、双模拟、随机、安慰剂/阳性药平行对照暨延至54周单臂","34_centres":"在全国34家临床试验中心","completed_enrollment_2021_08":"2021年8月全部完成入组"})

def cn24(f):
    r=requirements(selected(f,2),{
       "26_and_54_single_arm":"26周双盲、双模拟、随机、安慰剂/阳性药平行对照暨延至54周单臂",
       "test_placebo_active_means":"3.98±5.82分、0.84±7.03分、3.18±5.26分",
       "main_omnibus":"三组间差异具有统计学意义（P <0.001）",
       "pairwise_only_placebo_reported":"试验组与安慰剂组的差值为3.35分",
       "response_ge3":"63.70%、40.00%、54.35%",
       "response_lt3":"36.30%、60.00%、45.65%",
       "open_change54_w":"试验组降低3.6±5.24分"
    })
    s=squeeze(selected(f,2))
    r["AE_rate_p_more_0_05"]=search(r"不良事件的发生率与安慰剂组和阳性药组比较.{0,30}P>0\.05",s) is not None
    return r

def cn26(f):
    return requirements(selected(f,1,3,4),{
      "approved_generic":"琥珀酸安维吖啶片",
      "indication_symptoms":"用于轻、中度阿尔茨海默病症状的治疗",
      "active_safety_superiority_claim_in_p3":"安全性优于同类对照药物",
      "regular_and_extension_claim_in_p4":"常规临床试验周期和延长期均显示出显著且持续的临床疗效"
    })

def native_pdf(f):
    s=text_pdf(f)
    return requirements(s,{
      "discussion_high_vs_placebo_3_5":"high dose and placebo groups was 3.5",
      "discussion_2_1":"the ADAS-Cog scores improved 2.1 from baseline to 16 weeks",
      "table3_calls_NPI_primary":"Change from baseline for the primary outcome of NPI"
    })

fn={
 "II-pubmed":pubmed,"II-supp":supp,"II-registry":reg2,"II-index":xref,"CN-review":pibb,"III-registry":reg3,
 "III-registry-CN":cnreg,"III-disclosure-2023":cn23,"III-disclosure-2024":cn24,"III-disclosure-2026":cn26
}
out={}
for key,v in source.items():
    if key not in fn:
        if key=="II-article":
            f=ns.from_dir/"ii-pub.pdf"
            if f.is_file():
                vals=native_pdf(f)
                out[key]={"status":"verified" if all(vals.values()) else "review", "checks":vals}
                continue
        out[key]={"status":"public_page_manual_anchors","anchor":v["anchor"]}
        continue
    f=ns.from_dir/v["file"]
    try:
      if not f.is_file() and ns.download and v.get("fetch_url"):
        f.parent.mkdir(parents=True,exist_ok=True)
        req=Request(v["fetch_url"], headers={"User-Agent":"Med reproducibility evidence check (public documents)"})
        with urlopen(req,timeout=30) as h: f.write_bytes(h.read(10_000_000))
      if not f.is_file():
        out[key]={"status":"source_needed","file":f.name,"anchor":v["anchor"]}
        continue
      vv=fn[key](f)
      h=sha256(f.read_bytes()).hexdigest()
      out[key]={"status":"verified" if all(vv.values()) else "review","sha256":h,"manifest_hash_matches":h==v["sha256"],"checks":vv}
    except Exception as exc:
      out[key]={"status":"source_check_error","file":f.name,"error":exc.__class__.__name__,"anchor":v["anchor"]}
print(dumps(out,ensure_ascii=False,indent=2,allow_nan=False))

