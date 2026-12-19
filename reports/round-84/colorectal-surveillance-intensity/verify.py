#!/usr/bin/env python3
"""Reproduce aggregate calculations, optionally verify pinned publisher originals."""
from pathlib import Path
import argparse, hashlib, json, math, re, subprocess, unicodedata, zipfile
from html.parser import HTMLParser
from xml.etree import ElementTree as ET

HERE=Path(__file__).resolve().parent
read=lambda f: json.loads((HERE/f).read_text(encoding='utf-8'))
def col(rows): return list(map(sum,zip(*rows)))
def differences(a,b): return [x-y for x,y in zip(a,b)]
def inverse(h): return [1/h[0],1/h[2],1/h[1]]
def dl(xrows):
    x=[r[1] for r in xrows]; s=[r[2] for r in xrows]
    w=[1/y**2 for y in s]; sw=sum(w); m=sum(a*b for a,b in zip(w,x))/sw
    q=sum(a*(b-m)**2 for a,b in zip(w,x)); df=len(x)-1
    t=max(0,(q-df)/(sw-sum(a*a for a in w)/sw))
    w2=[1/(v*v+t) for v in s]; sw2=sum(w2)
    m2=sum(a*b for a,b in zip(w2,x))/sw2
    e=1/math.sqrt(sw2)
    return {"n":len(x),"Q":q,"I2":max(0,1-df/q),"tau2":t,
            "HR_CI":[math.exp(m2+d*e) for d in [0,-1.96,1.96]],
            "P":math.erfc(abs(m2/e)/math.sqrt(2))}
def calc(d):
    bx=d["meta_absolute_base"]/1000
    odds=lambda r,b=bx:1000*r*b/(1-b+r*b)
    haz=lambda r,b=bx:1000*(1-(1-b)**r)
    fir=col(d["colo_2018_sites"]); cur=col(d["colo_2024_sites"])
    rng_h=sorted(haz(h,b) for h in [.845,.855] for b in [.2395,.2405])
    y=d["cea_second_look"]
    f=d["meta_forest"]
    out={
       "meta_table1_sum":[len(d["meta_trials"]),sum(n for _,n in d["meta_trials"])],
       "meta_abstract_minus_table1":differences(d["meta_abstract"],d["meta_body"]),
       "zhao_formula":{ "odds_source_to_risk_per_thousand":[odds(v) for v in d["meta_odds"]],
        "hazard_source_to_risk_per_thousand":[haz(v) for v in d["meta_HR"]],
        "or_rd_nearest_per_1000":[round(odds(v)-1000*bx) for v in d["meta_odds"]],
        "hr_rd_nearest_per_1000":[round(haz(v)-1000*bx) for v in d["meta_HR"]],
        "hr_rounding_point_range":[rng_h[0],rng_h[-1]]},
       "zhao_dl_printed_Fig2":dl(f),
       "zhao_dl_only_eTable3_labelled_rows":dl([r for r in f if r[0] in d["meta_et3_names"]]),
       "zhao_figure_vs_sensitivity_labels":sorted({r[0] for r in f}-set(d["meta_et3_names"])),
       "zhao_wang_stage_total":sum(d["meta_wang_stage"]),
       "colofol":{
        "2018_sites":fir,"2024_sites":cur,
        "2018_site_excess":differences(fir,d["colo_2018_n"]),
        "2024_site_excess":differences(cur,d["colo_2024_n"]),
        "2018_age":col(d["colo_2018_age"]),"2024_age":col(d["colo_2024_age"]),
        "randomized_minus_2018_ITT":differences(d["colo_randomized"],d["colo_2018_n"][:2]),
        "2018to2024_ITT_reduction":differences(d["colo_2018_n"][:2],d["colo_2024_n"][:2]),
        "2018to2024_site_row_reduction":[differences(a,b) for a,b in zip(d["colo_2018_sites"],d["colo_2024_sites"])],
        "2018_crude_death_percent":[100*m/n for m,n in zip(d["colo_2018_deaths"],d["colo_2018_n"])],
        "2024_crude_death_percent":[100*m/n for m,n in zip(d["colo_2024_deaths"],d["colo_2024_n"])]},
       "facs":{"n":sum(d["facs_groups"]),"2014_treatable_total":sum(d["facs14_treatable"]),
        "2017_treatable_total":sum(d["facs17_treatable"]),
        "2017_ITT_int_vs_min":inverse(d["facs17_itt_min_vs_int"]),
        "2017_PP_int_vs_min":inverse(d["facs17_pp_min_vs_int"])},
       "cea_second_look":{"binary_rr_1993":(y[2]/y[1])/(y[3]/y[1]),
        "risk_date_count_from_body_each_arm":y[4],"risk_date_count_from_caption_each_arm":y[5],
        "body_total":y[4]*2,"caption_total":y[5]*2}
    }
    assert out["meta_table1_sum"]==d["meta_body"]
    assert out["zhao_formula"]["or_rd_nearest_per_1000"]==[-34,-59,-7]
    assert rng_h[0]>206.5
    assert out["colofol"]["2018_age"]==d["colo_2018_n"]
    assert out["colofol"]["2024_age"]==d["colo_2024_n"]
    assert out["cea_second_look"]["body_total"]==y[6]
    return out

class Visible(HTMLParser):
    def __init__(self, s):
        super().__init__(convert_charrefs=True)
        self.words=[]; self.hidden=0
        self.feed(s)
    def handle_starttag(self,tag,attrs):
        if tag in ('script','style'): self.hidden+=1
    def handle_endtag(self,tag):
        if tag in ('script','style') and self.hidden: self.hidden-=1
    def handle_data(self,arg):
        if not self.hidden: self.words.append(arg)

def norm(v):
    return ' '.join(unicodedata.normalize('NFKC',v).replace('–','-').replace('−','-').replace('—','-').split())
def xmltext(root):
    return ' '.join(''.join(root.itertext()).split())
def content(p, kind):
    if kind=='pdf':
        return subprocess.check_output(['pdftotext','-layout',str(p),'-'],stderr=subprocess.DEVNULL).decode('utf-8')
    if kind=='xml':
        return xmltext(ET.parse(p).getroot())
    if kind=='docx':
        with zipfile.ZipFile(p) as z:
            return '\n'.join(''.join(e.itertext()) for e in ET.fromstring(z.read('word/document.xml')).iter() if e.tag.endswith('}p'))
    if kind=='html': return ' '.join(Visible(p.read_text(encoding='utf-8')).words)
    return p.read_text(encoding='utf-8')
def rawcheck(raw, d):
    s=read('sources.json'); n=0; rawdir=Path(raw)
    for x in s["pinned"]:
        p=rawdir/x["file"]; actual=hashlib.sha256(p.read_bytes()).hexdigest()
        assert actual==x["sha256"], (p,actual)
        if x.get("anchors"):
            t=norm(content(p,x["type"]))
            misses=[a for a in x["anchors"] if norm(a) not in t]
            assert not misses,(p.name,misses)
            n+=len(x["anchors"])
    p=rawdir/'co24a.xml'
    t=ET.parse(p).find(".//table-wrap[@id='zoi241315t1']")
    site={k:r for k,r in zip(['Rectal','Right colon','Transverse colon','Left colon'],d['colo_2024_sites'])}
    checked=0
    for tr in t.iter('tr'):
        cells=[''.join(c.itertext()).strip() for c in tr]
        if cells[0] in site:
            assert [int(x.split()[0]) for x in cells[1:]]==site[cells[0]], cells
            checked+=4
    assert checked==16
    co=content(rawdir/'co18.pdf','pdf')
    for lab, exp in zip(['Rectal','Right side of colon','Transverse colon','Left side of colon'],d['colo_2018_sites']):
        row=next(line for line in co.splitlines() if re.match(r'^\s*'+re.escape(lab)+r'\s+\d+ \(',line))
        assert [int(x) for x in re.findall(r'(\d+) \([\d.]+\)',row)]==exp,row
        checked+=4
    jp=content(rawdir/'zhao.pdf','pdf')
    for nn, num in d['meta_trials']:
        if nn=='Makela': pat=r'Ma.*?kel.*?'
        elif nn=='Rodriguez-Moranta': pat='Rodriguez-'
        else: pat=re.escape(nn)
        assert re.search(r'^\s*'+pat+r'\s+\d{4}\s+'+str(num)+r'\b',jp,re.M),(nn,num)
        checked+=1
    st=json.loads((rawdir/'coreg.json').read_text())['protocolSection']
    assert st['identificationModule']['nctId']=='NCT00225641'
    assert st['outcomesModule']['primaryOutcomes']==[{'measure':'Overall and cancer-specific mortality','timeFrame':'5 years'}]
    return {"sources":len(s["pinned"]),"anchors":n,"original_table_numbers":checked}

if __name__=='__main__':
    pa=argparse.ArgumentParser()
    pa.add_argument('--raw-dir')
    args=pa.parse_args()
    d=read('source-values.json')
    out=calc(d)
    if args.raw_dir: out['raw_checks']=rawcheck(args.raw_dir,d)
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
