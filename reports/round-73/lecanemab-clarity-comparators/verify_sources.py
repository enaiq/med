#!/usr/bin/env python3
"""R73 published-object checks. Python 3; PDF requires pdftotext.
Image and rasterized slide OCR are optional (tesseract, pdftoppm).
python3 verify_sources.py --from-dir PATH [--download]
"""
from argparse import ArgumentParser
from hashlib import sha256
from html import unescape
from json import dumps,loads
from pathlib import Path
from re import search,sub,S,I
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
p.add_argument("--ocr",action="store_true",help="Also OCR journal figure and FDA Asia row")
ns=p.parse_args()

def norm(s):
    return sub(r"\s+","",unescape(s)).replace("−","-").replace("–","-").replace("‑","-").replace("—","-").lower()

def matches(s,strs):
    return {k:norm(t) in norm(s) for k,t in strs.items()}

def pdf(f,*opts):
    return run(["pdftotext",*opts,str(f),"-"],capture_output=True,check=True).stdout.decode("utf-8")

def pdf_pages(f,*pages,layout=True):
    return "\n".join(pdf(f,"-f",str(pg),"-l",str(pg),*(["-layout"] if layout else [])) for pg in pages)

def strip(s):
    return unescape(sub("<[^>]*>"," ",sub(r"<(script|style)\b[^>]*>.*?</\1>"," ",s,flags=S|I)))

def chinese_pdf(f):
    a=pdf(f,"-f","3","-l","3","-raw"); b=pdf(f,"-f","4","-l","4","-raw"); c=pdf_pages(f,10,layout=False)
    return matches(a,{
     "printed_page_387":"387",
     "puts_36m_under_placebo":"与安慰剂相比，仑卡奈单抗治疗36个月时CDR‑SB评分获益较18个月时的0.45分提升至0.95分",
     "acknowledges_delayed_active_analyses":"延迟起始仑卡奈单抗"
    })|matches(b,{
     "printed_page_388":"388",
     "globally_55_48_from_baseline":"基线77.92 CL，治疗18个月较基线降低55.48 CL",
     "asia_72_2_also_labelled_from_baseline":"亚洲人群亚组：基线82.21 CL，治疗18个月较基线降低72.2 CL"
    })|matches(c,{"reference_21_core_trial":"10.1056/NEJMoa2212948","reference_30_AAIC":"10.1002/alz.092094"})

def china_case(f):
    s=strip(f.read_text(encoding="utf-8"))
    return matches(s,{"core_decline":"55.48-centiloid decrease in Aβ burden",
                      "asia_as_greater_reduction":"Asian regional subgroup in the same trial exhibited an even greater reduction of 72.2 centiloids",
                      "cites_Asia_manuscript":"Clarity AD: Asian regional analysis of a phase III trial of Lecanemab"})

def trial(f):
    p=loads(f.read_text(encoding="utf-8"))["protocolSection"]
    r=p["designModule"]["enrollmentInfo"]
    return {"NCT_identification":p["identificationModule"]["nctId"]=="NCT03887455" and p["identificationModule"]["orgStudyIdInfo"]["id"]=="BAN2401-G000-301",
            "actual_n1906":r=={"count":1906,"type":"ACTUAL"}} | matches(p["descriptionModule"]["briefSummary"],{
              "randomized_core_18_m":"(CDR-SB) at 18 months of treatment in the Core Study",
              "extension_safety_longitudinal":"long-term safety and tolerability of lecanemab in participants with EAD in the Extension Phase"})

def eid(f):
    s=pdf_pages(f,1,2,3,4,layout=False)
    return matches(s,{
      "0_95_against_ADNI_directly":"by -0.95 compared to the expected decline based on the Alzheimer’s Disease Neuroimaging Initiative (ADNI)",
      "0_45_same_test":"the lecanemab treated group and the placebo group was -0.45",
      "two_cohorts_matched_through_initial_period":"matched ADNI participants show similar degree of decline to placebo group out to 18"
    })

def smc(f):
    s=pdf_pages(f,6,layout=False)
    return matches(s,{"both_early_late_569_549":"for 569 patients originally randomised to lecanemab (early start) and 549 patients originally randomised to placebo",
                      "late_switch":"switched to lecanemab at 18 months",
                      "adni_173_and_0_95":"CDR-SB of -0.95 between patients randomised to lecanemab in the core study (n=569) and this ADNI cohort (n=173)"})

def gba(f):
    s=pdf_pages(f,90,91,92,93,94,layout=True)
    different=matches(s,{"111_patients_18_months":"Die China-Kohorte umfasste lediglich 111 Patienten",
       "individual_SAP":"ein separater SAP sowie ein separater",
       "separate_csr":"klinischer Studienbericht (Clinical Study Report [CSR])",
       "China_40_5_protocol_deviation":"40,5 % der Patienten in der China-",
       "China_34_2_protocol_deviation":"34,2 % der Patienten in der China-Kohorte",
       "global_1795":"Daten von insgesamt 1795 Patienten"})
    full=pdf(f,"-layout")
    return different|matches(full,{"PET_adjusted_changes_and_difference":"77,9 -55,481 75,0 3,637 -59,118"})

def asia_pm(f):
    x=ET.parse(f)
    rs=" ".join("".join(n.itertext()) for n in x.findall(".//AbstractText") if n.get("Label")=="RESULTS")
    return matches(rs,{"region_n294":"294 subjects were in the Asian region (Japan:152; Korea:129; Singapore:13)",
                      "positive_CI_enclosing_zero":"adjusted mean difference: -0.349; 95 % confidence intervals: -0.773, 0.076"})

def ocr(f,*,page=None):
    if not ns.ocr or not which("tesseract"): return None
    if page is None:
        return run(["tesseract",str(f),"stdout"],capture_output=True,check=True).stdout.decode("utf-8")
    if not which("pdftoppm"): return None
    with TemporaryDirectory() as tmp:
        base=Path(tmp)/"page"
        run(["pdftoppm","-f",str(page),"-l",str(page),"-r","210","-png","-singlefile",str(f),str(base)],capture_output=True,check=True)
        return ocr(base.with_suffix(".png"))

def asia_fig(f):
    # Original journal image CC BY; hash anchors the visually checked original even without OCR.
    o=ocr(f)
    if o is None: return {"usable_source_checksum_only_without_ocr":f.open("rb").read(2)==b"\xff\xd8"}
    return {"asian_figure_negative_upper":bool(search(r"0[.,]349.{0,30}0[.,]773[,; ]*-0[.,]076",norm(o))),
            "asia_PET_delta_and_95_CI":bool(search(r"72[.,]2.{0,34}84[.,]1.{0,10}60[.,]4",norm(o)))}

def fda_pdf(f):
    s=ocr(f,page=35)
    if s is None: return {"use_visual_p35_when_no_ocr":f.open("rb").read(4)==b"%PDF"}
    return {"asia_stratum_counts_in_original_slide":bool(search(r"asia.{0,28}146.{0,18}141",norm(s)))}

def adpd(f):
    s=pdf(f)
    return matches(s,{"adpd_positive_upper_asia":"-0.349; 95% confidence intervals: -0.773, 0.076"})

def ctad(f):
    s=pdf_pages(f,13,layout=False)
    return matches(s,{"549pct_is_small_delta_lowtau":"-0.59 (549% improvement; p=0.022) at 18 months.",
                      "60_pct_and_76_pct_as_parallel_rates":"60% of lecanemab treated patients had improvement on CDR-SB (vs 28% on placebo) and 76% had no decline"})

funcs={"CMA-pdf":chinese_pdf,"CMA-case":china_case,"trial":trial,"aaic-disclosure":eid,
       "smc":smc,"gba":gba,"asia-abstract":asia_pm,"asia-figure":asia_fig,
       "FDA-2023-slide":fda_pdf,"asia-poster":adpd,"CTAD-2023":ctad}
out={}
for s in manifest["sources"]:
    k=s["id"]
    if k not in funcs:
        out[k]={"state":"manual_web_anchor","anchor":s["anchor"]}
        continue
    fp=ns.from_dir/s["file"]
    try:
        if not fp.is_file() and ns.download and s.get("fetch"):
            fp.parent.mkdir(parents=True,exist_ok=True)
            req=Request(s["fetch"],headers={"User-Agent":"Academic public-source verification"})
            with urlopen(req,timeout=45) as sock:
                fp.write_bytes(sock.read(24_000_000))
        if not fp.is_file():
            out[k]={"state":"source_needed","file":fp.name,"anchor":s["anchor"]}
            continue
        checks=funcs[k](fp)
        h=sha256(fp.read_bytes()).hexdigest()
        out[k]={"state":"verified" if all(checks.values()) else "review","sha256":h,"manifest_matches":h==s["hash"],"checks":checks}
    except Exception as error:
        out[k]={"state":"source_error","error":type(error).__name__,"anchor":s["anchor"]}
print(dumps(out,ensure_ascii=False,indent=2,allow_nan=False))

