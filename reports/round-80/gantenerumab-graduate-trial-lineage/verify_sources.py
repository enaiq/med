"""Validate the public source snapshots against the analysis inputs; needs Poppler."""
import argparse
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen

root = Path(__file__).resolve().parent


def norm(s):
    return " ".join(s.replace("–","-").replace("−","-").split())


class Cells(HTMLParser):
    def __init__(self, html):
        super().__init__()
        self.stack, self.cells = [], []
        self.feed(html)

    def handle_starttag(self, tag, attrs):
        if tag in ("td","th"):
            self.stack.append((tag,[]))

    def handle_data(self, data):
        if self.stack:
            self.stack[-1][1].append(data)

    def handle_endtag(self, tag):
        if self.stack and self.stack[-1][0] == tag:
            self.cells.append(norm(" ".join(self.stack.pop()[1])))


def text(b):
    return b.decode("utf-8",errors="replace")


def page(b, num):
    return subprocess.check_output(
        ["pdftotext","-f",str(num),"-l",str(num),"-layout","-","-"],input=b
    ).decode("utf-8")


def field(seq, label):
    return seq[seq.index(label)+1]


def cdr_us(root_j, prefix=None):
    for m in root_j["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]:
        if m["type"]=="PRIMARY" and "Week 116" in m["title"] and "CDR-SB" in m["title"]:
            if prefix is None and "China Extension" not in m["title"]:
                return m
            if prefix is not None and m["title"].startswith(prefix):
                return m
    raise LookupError("primary CDR-SB")


def chunk_n(m):
    return [int(el["value"]) for el in m["denoms"][0]["counts"]]


def eu_segment(c, china=False):
    starts = [i for i,v in enumerate(c) if v=="End point title"]
    for j,i in enumerate(starts):
        tag = c[i+1]
        if "CDR-SB" in tag and "Week 116" in tag and ("China Extension" in tag) == china:
            return c[i:starts[j+1]] if j+1<len(starts) else c[i:]
    raise LookupError("EU primary CDR-SB")


def verify():
    p=argparse.ArgumentParser()
    p.add_argument("--cache",type=Path,help="optional directory of original snapshots")
    a=p.parse_args()
    m=json.loads((root/"sources.json").read_bytes())
    x=json.loads((root/"inputs.json").read_bytes())
    bs, tested = {}, {}
    for k,s in m["artifacts"].items():
        local=a.cache/s["file"] if a.cache else None
        if local and local.is_file():
            b=local.read_bytes()
        else:
            req=Request(s["url"], headers={"User-Agent":"Mozilla/5.0"})
            with urlopen(req,timeout=60) as f:
                b=f.read()
        sha=hashlib.sha256(b).hexdigest()
        bs[k]=b
        tested[k]={"sha256":sha,"same_snapshot":sha==s["sha256"]}

    us, eu, protocols = {}, {}, {}
    for t in ("I","II"):
        s=x[t]
        j=json.loads(bs[t+"_us"])
        ids=j["protocolSection"]["identificationModule"]
        assert ids["orgStudyIdInfo"]["id"]==s["sponsor"]
        assert ids["nctId"]==s["clinicaltrials_nct"]
        assert any(k["id"]==s["eudract"] for k in ids["secondaryIdInfos"])
        assert j["protocolSection"]["designModule"]["enrollmentInfo"]["count"]==s["US_actual_enrollment"]
        pf=j["resultsSection"]["participantFlowModule"]
        g=pf["periods"][0]["milestones"]
        def mil(loss):
            return [int(v["numSubjects"]) for v in next(k["achievements"] for k in g if loss in k["type"])]
        rr=[(v,n) for v,n in re.findall(r"(gantenerumab|placebo)(?: arm)? \(n=(\d+)\)",pf["preAssignmentDetails"])]
        assert [v for v,n in rr]==["gantenerumab","placebo"]*(2 if t=="I" else 1)
        assert "randomized" in pf["preAssignmentDetails"]
        c = cdr_us(j)
        v = c["analyses"][0]
        v_means = [k["value"] for k in c["classes"][0]["categories"][0]["measurements"]]
        assert v_means==s["CDRSB_mean_change"]
        assert v["paramValue"]==s["CDRSB_contrast_active_minus_placebo"] and v["pValue"]==s["CDRSB_p"]
        assert [v["ciLowerLimit"],v["ciUpperLimit"]]==s["CDRSB_95CI"] and chunk_n(c)==s["CDRSB_analysis_n"]
        if t=="I":
            assert mil("STARTED")[:4]==s["global_randomized"]+s["china_extension_randomized"]
            assert [int(rr[i][1]) for i in [1,0,3,2]]==mil("STARTED")[:4]
            assert mil("Intent-to-treat")[:2]==s["global_assigned_and_dosed"]
            assert mil("SE Analysis Set (China)")[2:4]==s["china_extension_safety"]
            cc=cdr_us(j,"China Extension")
            assert chunk_n(cc)==s["china_extension_CDRSB_n"] and "analyses" not in cc
            assert "before any participant had reached Week 116" in cc["populationDescription"]
        else:
            assert [int(rr[i][1]) for i in [1,0]]==s["registry_labeled_randomized"]==mil("STARTED")[:2]
            assert mil("Safety-evaluable")[:2]==s["safety_by_treatment_received"]
            assert "three participants randomized to placebo" in next(z["comment"] for z in g if "Safety-evaluable" in z["type"])
        us[t]={"ID":ids["nctId"],"starts_in_registry":mil("STARTED"),
               "CDRSB_analysis_n":chunk_n(c),"CDRSB_P":v["pValue"]}

        cells=Cells(text(bs[t+"_eu"])).cells
        assert field(cells,"US NCT number")==s["eudract_result_nct"]
        assert field(cells,"Sponsor protocol code")==s["sponsor"]
        assert field(cells,"Results version number")==s["eudract_result_version"]
        assert field(cells,"This version publication date")==s["eudract_version_date"]
        assert int(field(cells,"Worldwide total number of subjects"))==s["eudract_worldwide_n"]
        end=eu_segment(cells)
        assert field(end,"Point estimate").replace(",",".")==s["CDRSB_contrast_active_minus_placebo"]
        assert field(end,"P-value").lstrip("= ")==s["CDRSB_p"]
        if t=="I":
            assert f'China: {s["eudract_country_china_n"]}' in cells
            end_c=eu_segment(cells,china=True)
            n=end_c.index("Number of subjects analysed")
            assert [int(re.match(r"\d+",el)[0]) for el in end_c[n+1:n+3]]==s["china_extension_CDRSB_n"]
        eu[t]={"US_NCT_field":s["eudract_result_nct"],"version":s["eudract_result_version"],
               "worldwide":s["eudract_worldwide_n"],"CDRSB_contrast":field(end,"Point estimate")}

        pages={"1":s["protocol_cover_nct"]}
        if t=="II":
            pages["14"]=s["protocol_acceptance_form_nct"]
        for k,nct in pages.items():
            q=page(bs[t+"_protocol"],int(k))
            assert s["sponsor"] in q and s["eudract"] in q
            assert re.search(r"NCT NUMBER:\s*"+nct,q)
        protocols[t]=pages

    pub = norm(page(bs["primary_article"],1))
    assert all(x[t]["clinicaltrials_nct"] in pub for t in ("I","II"))
    for k in ("-0.31","-0.19","-66.44","-56.46","28.0%","26.8%"):
        assert k in pub,k
    fig = norm(page(bs["primary_article"],6))
    for v in ("985 Underwent randomization","980 Underwent randomization",
              "499 Were randomly assigned","485 Were randomly assigned","498 Were randomly assigned",
              "477 Were randomly assigned","1 in the GRADUATE I trial and 5 in the GRADUATE II trial"):
        assert v in fig,v

    table=page(bs["external_OLE_primary"],10)
    slide_lines=["None","No missing baseline value","Age at baseline","Baseline MMSE total score",
                 "Baseline CDR-GS","Baseline CDR-SB","ADAS-Cog13","Baseline education level",
                 "Amyloid positive at baseline"]
    p=x["older_OLE_conference_slide_10"]
    start=p["screen_start"]
    for i,(prefix,row) in enumerate(zip(slide_lines,[[None,[0]*3]]+p["exclusions_by_row"])):
        declared=next(q for q in table.splitlines() if q.strip().startswith(prefix))
        n=[int(t.replace(",","")) for t in re.split(r"\s{2,}",declared.strip())[1:]]
        excludes=row[1]
        after=[v-u for v,u in zip(start,excludes)]
        assert n==[z for pair in zip(after,excludes) for z in pair],(declared,n)
        start=after
    assert start==p["retained"]==p["domestic_section_4_1_retained"]
    assert all(v in norm(page(bs["external_OLE_primary"],12)) for v in ("CDR-SB","3 years","decline"))
    klein=text(bs["article_reference_49"])
    for v in ("67 participants with at least 1 post-baseline scan","30 participants completed the 36-month scan",
              "SR, n = 19; MR-DBP, n = 27; MR-DBA, n = 21","SR, n = 10; MR-DBP, n = 12; MR-DBA, n = 8",
              "24 of 30 participants (80%)",p["domestic_reference_49_DOI"]):
        assert v in klein,v
    c=text(bs["china_authority"])
    row=next(z for z in re.findall(r"<tr\b.*?</tr>",c,re.I|re.S) if "GH6943" in z)
    for v in ("WN29922","北京天坛医院"):
        assert v in row,v
    cn=text(bs["china_biblio"])
    assert "10.3969/j.issn.2096-5516.2023.02.012" in cn and "孙文静" in cn

    report={"source_byte_checks":tested,"US_registry":us,"EU_registry":eu,
            "protocol_pdf_page_NCT":protocols,"printed_trial_Figure_1":True,
            "domestic_biblio_and_china_authority":True,"conference_page_10_end_counts":start,
            "PET_independent_denominators_verified":True,
            "separate_manual_visible_checks":list(m["manual_visible_checks"])}
    print(json.dumps(report,ensure_ascii=False,indent=2))


if __name__=="__main__":
    verify()
