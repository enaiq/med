#!/usr/bin/env python3
"""Reproduce only public aggregates. PNG table values were transcribed from the published panel."""
import argparse, hashlib, json, math, re, struct, subprocess, unicodedata
from decimal import Decimal, ROUND_HALF_UP
from html.parser import HTMLParser
from pathlib import Path
from xml.etree import ElementTree as E
HERE=Path(__file__).resolve().parent
read=lambda n: json.loads((HERE/n).read_text(encoding='utf-8'))
def pct(a,b): return 100*a/b
def pctround(a,b,digits):
    return (100*Decimal(a)/Decimal(b)).quantize(Decimal(10)**(-digits),rounding=ROUND_HALF_UP)
def count_implied(v):
    n,c=v["n"],v["c"]
    return [a-b-d for a,b,d in zip(n,n[1:],c[1:])]
def stats(d):
    out={}
    p=d["figure2a"]; a=d["figure4a"]; b=d["figure4b"]
    for k in ("surgery","control"):
        s=[x+y for x,y in zip(a[k]["n"],b[k]["n"])]
        excess=[g-j for g,j in zip(p[k]["n"],s)]
        cc=[x+y for x,y in zip(a[k]["c"],b[k]["c"])]
        dd={name:count_implied(row[k]) for name,row in (("overall",p),("lt20",a),("ge20",b))}
        assert all(min(x)>=0 for x in dd.values())
        assert [a[k]["n"][0]+b[k]["n"][0],a[k]["death_print"]+b[k]["death_print"]]==[p[k]["n"][0],p[k]["death_print"]]
        assert sum(dd["overall"])==p[k]["death_print"]
        assert sum(dd["lt20"])==a[k]["death_print"]
        assert sum(dd["ge20"])==b[k]["death_print"]
        out[k]={"risk_subgroup_sum":s,"risk_overall_minus_sum":excess,
                "months_of_risk_difference":[m for m,e in zip(d["months"],excess) if e!=0],
                "censor_subgroup_sum":cc,
                "censor_overall_minus_sum":[x-y for x,y in zip(p[k]["c"],cc)],
                "event_counts_by_interval_if_common_convention":dd,
                "event_sum_through_printed_120_month_tick":{k:sum(x) for k,x in dd.items()}}
    res=d["s1_residual"]
    n=[p[k]["n"][0] for k in ("surgery","control")]
    assert [sum(r[i] for r in res) for i in (0,1)]==n
    assert [[v[1] for v in r] for r in d["fig3_residual"]]==res
    pts=[[pct(x,y) for x,y in zip(r,n)] for r in res]
    s4=d["s4_control_switch_after_relapse"]
    assert [sum(row[i] for row in s4) for i in (0,1)]==d["s4_total"][:2]
    assert [r[1] for r in s4]==[r[1][1] for r in d["fig3_center"]]
    assert [sum(r[i][0] for r in d["fig3_center"]) for i in (0,1)]==[101,109]
    n0,n1=[x[:2] for x in d["landmark_groups"]]
    ratios=[pct(*n0),pct(*n1)]
    land=dict(group_pct=ratios, arithmetic_difference_pp=ratios[0]-ratios[1],
              printed_asco_difference_pp=d["landmark_asco_pct"][0]-d["landmark_asco_pct"][1],
              implied_patient_count_at_printed_asco_rate_under_175=[i for i in range(176) if pctround(i,175,1)==Decimal("0.6")],
              crude_ratio_counts=ratios[0]/ratios[1])
    assert land["implied_patient_count_at_printed_asco_rate_under_175"]==[1]
    mismatches=[i for i,(trial,nct) in enumerate(zip(d["trials"],d["jgo_trial_ids"])) if trial[1]!=nct]
    return {"figures":out,
            "all_compared_risk_cells":2*len(d["months"]),
            "different_risk_cells":sum(len(v["months_of_risk_difference"]) for v in out.values()),
            "supp1_residual_reported_percent":d["s1_printed_percent"],"supp1_residual_actual_percent":pts,
            "supp4_centers_actual_percent":[pct(n,b) for n,b,_ in s4],
            "supp4_centers_printed_percent":[p for _,_,p in s4],
            "supp4_35pct_numerator_at_center1_denominator26":[i for i in range(27) if pctround(i,26,0)==35],
            "supp4_possible_denominators_for_10_events_rounded_to_35pct":[i for i in range(10,176) if pctround(10,i,0)==35],
            "supp4_overall_actual_percent":pct(*d["s4_total"][:2]),
            "supp2_same_center_during_therapy_sum":sum(d["s2_control_switch_during_line"]),
            "landmark":land,"jgo_wrong_register_positions_0_based":mismatches,
            "nct_correct_ids":[r[1] for r in d["trials"]]}

class Visible(HTMLParser):
    def __init__(self,txt):
        super().__init__(convert_charrefs=True)
        self.parts=[]; self.hidden=0; self.feed(txt)
    def handle_starttag(self,t,attrs):
        if t in ('script','style'): self.hidden+=1
    def handle_endtag(self,t):
        if t in ('script','style') and self.hidden: self.hidden-=1
    def handle_data(self,t):
        if not self.hidden: self.parts.append(t)
def norm(v):
    return ' '.join(unicodedata.normalize('NFKC',v).replace('−','-').replace('–','-').replace('—','-').split())
def words(p,kind):
    if kind=='pdf':
        return subprocess.check_output(['pdftotext','-layout',str(p),'-'],stderr=subprocess.DEVNULL).decode()
    if kind=='xml':
        return ' '.join(''.join(E.parse(p).getroot().itertext()).split())
    if kind=='html':
        return ' '.join(Visible(p.read_text(encoding='utf-8')).parts)
    if kind=='crossref':
        d=json.loads(p.read_text(encoding='utf-8'))['message']
        return re.sub(r'<[^>]+>',' ',d.get('abstract',''))+' '+d['DOI']
    return p.read_text(encoding='utf-8')
def rawcheck(dir,d):
    s=read('sources.json'); n=0; raw=Path(dir); dim=0
    for rec in s["pinned"]:
        p=raw/rec["file"]; data=p.read_bytes()
        assert hashlib.sha256(data).hexdigest()==rec["sha256"], p.name
        if rec.get("size_pixels"):
            assert data[:8]==b'\x89PNG\r\n\x1a\n' and list(struct.unpack(">II",data[16:24]))==rec["size_pixels"]
            dim+=1
        if rec.get("anchors"):
            t=norm(words(p,rec["type"]))
            fail=[x for x in rec["anchors"] if norm(x) not in t]
            assert not fail,(p.name,fail)
            n+=len(rec["anchors"])
    xr=E.parse(raw/'jog-22.xml').getroot()
    para=next(p for p in xr.iter('p') if 'The findings of three multicenter' in ''.join(p.itertext()))
    ids=re.findall(r'NCT[0-9]+',''.join(para.itertext()))
    assert ids==d["jgo_trial_ids"]
    links=[v.attrib.get('{http://www.w3.org/1999/xlink}href','') for v in para.iter('ext-link')]
    assert [[x for x in links if i in x][0].split('/')[-1] for i in ids]==ids
    for f,row in zip(['desk.json','gog.json','soc.json'],d["trials"]):
        jj=json.loads((raw/f).read_text())['protocolSection']
        assert jj['identificationModule']['nctId']==row[1]
    return {"source_files":len(s["pinned"]),"text_anchors":n,"published_png_hash_and_dimensions":dim,"registry_ID_fields":3,"jgo_HREF_fields":len(ids)}
if __name__=='__main__':
    t=argparse.ArgumentParser()
    t.add_argument('--raw-dir')
    p=t.parse_args(); d=read('source-values.json')
    out=stats(d)
    if p.raw_dir: out['raw_checks']=rawcheck(p.raw_dir,d)
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
