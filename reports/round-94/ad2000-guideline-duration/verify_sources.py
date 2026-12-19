#!/usr/bin/env python3
"""R94: authenticate analysis source copies and verify their stated anchors."""
from pathlib import Path
import argparse, hashlib, html, json, re, subprocess
import xml.etree.ElementTree as ET

base=Path(__file__).resolve().parent

def norm(s):
    return " ".join(html.unescape(re.sub(r"</?[A-Za-z][^>]*>"," ",s)).split())

def check(name,body,needles):
    for needle in needles:
        if needle not in body:
            raise AssertionError(f"{name}: missing {needle!r}")
    return True

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--cache",type=Path,required=True)
    cache=ap.parse_args().cache
    recorded=json.loads((base/"sources.json").read_text())
    digests={}
    for entry in recorded["cached_sources"]:
        f=entry["file"]
        actual=hashlib.sha256((cache/f).read_bytes()).hexdigest()
        if actual!=entry["sha256"]:
            raise AssertionError(f"hash mismatch: {f}")
        digests[f]=actual
    def pdf(f,a,b=None):
        txt=subprocess.check_output(["pdftotext","-f",str(a),"-l",str(b or a),"-layout",str(cache/f),"-"],text=True)
        return " ".join(txt.split())
    def a(f,pmid,needles):
        r=ET.parse(cache/f).find(".//result")
        if r is None or r.findtext("pmid")!=pmid:
            raise AssertionError(f"{f}: PMID")
        return check(f,norm(r.findtext("abstractText","")),needles)
    out={}
    out["ad2000_author_summary"]=a("pubmed.xml","15220031",["565 community-resident","486 who completed","two of four basic","42% vs 44%","58% vs 59%"])
    out["bham_team_initial_566"]=check("Birmingham p1",pdf("bham-hcp.pdf",1),["566 patients","22 centres","0·8 points"])
    out["bham_team_primary_events"]=check("Birmingham p2",pdf("bham-hcp.pdf",2),["42% of patients","44% of","58% of patients","59% of patients","2 out of 4"])
    out["nihr_p187_ambiguous_label_and_cutoff"]=check("NIHR p187",pdf("nihr.pdf",29),["Proportions withdrawing","152/242 (63%)","141/244 (58%)","still taking AD2000 drugs","loss of either two or four basic","n = 242","n = 244"])
    out["nihr_p188_first_randomization"]=check("NIHR p188",pdf("nihr.pdf",30),["Donepezil (n = 283)","143 (51%)","149 (49%)","163 (58%)","155 (55%)"])
    out["iqwig_prior_design"]=check("IQWiG p55",pdf("iqwig.pdf",55),["This unusual rerandomisation","565 patients","14%"])
    g2018=norm((cache/"cn-2018.html").read_text())
    g2011=norm((cache/"cn-2011-guide.html").read_text())
    out["china2018_claims_and_direct_sources"]=check("2018 CMA",g2018,["0376-2491.2018.13.004","1～5年内","与疗程呈正比","一项临床观察24周","一项荟萃分析证实","10.1016/S0140-6736(04)16499-4","10.1185/030079905X56565","12-week, comparative study of donepezil and rivastigmine"])
    out["china2011_repeated_words_with_linking_refs"]=check("2011 CMA",g2011,["0376-2491.2011.14.002","1～5年内","与疗程呈正比","一项临床观察24周","一项荟萃分析","2－year period","12－week, comparative study"])
    out["reference19_primary_design"]=a("index19.xml","10066203",["725 patients","first 12 weeks with a subsequent assessment period of 14 weeks","57/242","39/238"])
    out["reference21_primary_open_extension"]=a("index21.xml","15525294",["open-label","for a total of 24 months","total exposure up to 36 months","12.4","22-point increase"])
    out["reference28_primary_design_and_behavior"]=a("index28.xml","16083542",["over a 2-year period","994 patients","similar effects on measures of cognition and behaviour","activities of daily living and global functioning"])
    out["reference29_primary_design_and_counts"]=a("Index29.xml","12166542",["12-week","111 patients","open label","89.3%","69.1%","10.7%","21.8%"])
    print(json.dumps({"hash_verified":digests,"content_anchors":out,
      "interactive_original_anchor_verified_separately":"Lanctot CMAJ methods duration strata 12–14 and 24–52 weeks, discussion similar by duration; AD2000 publisher Results 566, abstract 565, and formal citation links"},
      ensure_ascii=False, indent=2, sort_keys=True))

if __name__=="__main__":
    main()
