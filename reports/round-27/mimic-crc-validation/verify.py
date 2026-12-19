#!/usr/bin/env python3
"""Recompute tables from frozen transcriptions; optionally independently parse journal originals."""
from argparse import ArgumentParser
from decimal import Decimal as D, ROUND_HALF_UP
from itertools import permutations
from pathlib import Path
import hashlib, json, re, subprocess, zipfile
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
def jsonfile(fname):
    return json.loads((HERE/fname).read_text())
def serial(obj):
    print(json.dumps(obj, ensure_ascii=False, indent=2, sort_keys=True))
def text(el):
    return ' '.join(' '.join(el.itertext()).split())
def val(v):
    return v.replace(',', '').replace('−', '-').replace('·','.')
def integer(v):
    return int(val(v))
def head(v):
    return val(v.split()[0])
def chain(path,part):
    root=ET.parse(path)
    return root.find('.//table-wrap[@id="'+part+'"]')
def tr(t,n=None):
    rows=[[text(v) for v in r] for r in t.iter('tr')]
    return [r for r in rows if n is None or len(r)==n]
def same8(paper,target):
    root=ET.parse(paper)
    return next(x for x in root.iter('ref') if target in text(x).lower())
def native(raw):
    for f in jsonfile('sources.json')['files']:
        b=(raw/f['file']).read_bytes()
        assert len(b)==f['bytes'] and hashlib.sha256(b).hexdigest()==f['sha256'],f['file']
    j24=raw/'crc2024.1.xml'
    j22=raw/'PMC9072786.1.xml'
    j23=raw/'PMC11256528.1.xml'
    a=tr(chain(j24,'tbl3'),9)[1:]
    b=tr(chain(j24,'tbl2'),6)[1:]
    c=tr(chain(j22,'T1'))
    t=x=ET.fromstring(zipfile.ZipFile(raw/'crc2024-mmc1.docx').read('word/document.xml'))
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    t=x.findall('.//w:tbl',ns)[5]
    rows=[[''.join(x.text or '' for x in tc.findall('.//w:t',ns)) for tc in r.findall('w:tc',ns)] for r in t.findall('w:tr',ns)]
    assert ['2020-2030','2020-2045','2020-2060']==rows[0][-3:]
    ww=lambda start,i:val(rows[start+i][5].replace(' ',''))
    p1=subprocess.check_output(['pdftotext','-f','5','-l','5','-layout',str(raw/'atkin2010-uk-parliament.pdf'),'-'],text=True)
    row=re.findall(r'Colorectal cancer \(veri[^\n]+?\)\s+(\d+)\s+(1 224 523)\s+(52)\s+\(48–56\)\s+94\s+173 191\s+54\s+\(44–66\)\s+(\d+)\s+(446 854)\s+(28)\s+\(24–34\)\s+(0·56)\s+\(0·45–0·69\)',p1)
    assert len(row)==1,row
    verified=[int(row[0][0]),int(row[0][3])]
    assert [int(row[0][1].replace(' ','')),int(row[0][4].replace(' ',''))]==[integer(c[3][5]),integer(c[6][5])]
    assert re.search(r'Colorectal cancer¶\s+538\s+1 224 523.*111\s+446 854.*0·57',p1)
    assert re.search(r'Non-colorectal cancer causes\s+13 131.*3935\s+446 854',p1)
    assert re.search(r'All-cause\s+13 768.*4062\s+446 854',p1)
    assert re.search(r'112 939',p1) and re.search(r'40 621',p1)
    p24=subprocess.check_output(['pdftotext','-f','10','-l','10','-layout',str(raw/'mimic2024.pdf'),'-'],text=True)
    p22=subprocess.check_output(['pdftotext','-f','7','-l','7','-layout',str(raw/'PMC9072786.1.pdf'),'-'],text=True)
    assert re.search(r'7156.*377.*462,465.*4810',p24)
    assert re.search(r'1163.*37,357.*26.*354,241.*4817',p24)
    assert re.search(r'1062.*33,508.*24.*334,134.*4809',p24)
    assert re.search(r'13,768.*17,467.*515.*617.*13,131',p22)
    assert re.search(r'4,062.*6,176.*200.*113.*3,935',p22)
    z=ET.parse(j24); body=' '.join(text(x) for x in z.findall('.//body'))
    assert '591,387,828' in body and '5917' in body and '0.1 million colonoscopies' in body
    assert 'simulated annealing' in body.lower()
    rawword=' '.join(x.text or '' for x in ET.fromstring(zipfile.ZipFile(raw/'crc2024-mmc1.docx').read('word/document.xml')).findall('.//w:t',ns))
    assert 'genetic algorithm' in rawword.lower()
    assert same8(j24,'10.1111/jgh.15238').get('id')=='bib22'
    assert same8(j23,'10.3389/fonc.2022.883401').get('id')=='bib0016'
    assert same8(j23,'10.1093/ije/dyr120').get('id')=='bib0005'
    cma=(raw/'zhejiang2025-cma.html').read_text().replace(r'\u002F','/').replace(r'\"','"')
    at=cma.index('101172'); assert 'ref id="R31"' in cma[at-6000:at]
    assert '10.1016/j.lanwpc.2024.101172' in (raw/'crc-consensus2025.html').read_text()
    ans={
      'pop_40plus':591387828,
      'methods_population_factor_printed':5917,
      'scenarios':[int(re.search(r'\((\d+)%\)',r[0])[1]) for r in a[1:7]],
      'keys':['colonoscopy','biennial_fit','rollout_fit'],
      'national_table3':[[None if v=='–' else integer(v) for v in r[1:]] for r in a],
      'appendix_s6':{name:[ww(start,i) for i in range(19)] for name,start in [('cost_per_person',43),('qaly_per_person',63),('colonoscopy_per_100000',83)]},
      'single_cohort_table2':[[head(v) if v!='Ref' else None for v in r[1:5]]+[r[5]] for r in b],
      'uk_table1':{
        'n':[112939,40621],
        'expert_crc_printed':[integer(c[2][6]),integer(c[5][6])],
        'expert_crc_original':verified,
        'ons_crc_original':[538,111],
        'all_cause':[integer(c[2][4]),integer(c[5][4])],
        'verified_noncancer':[integer(c[2][8]),integer(c[5][8])],
        'person_years':[integer(c[3][5]),integer(c[6][5])],
        'rate_displayed':[head(c[4][5]),head(c[7][5])],
        'expert_compliance_adjusted_hr':val(c[-1][5]),
        'simulated_deaths':[integer(c[2][7]),integer(c[5][7])],
        'simulated_all_cause':[integer(c[2][5]),integer(c[5][5])],
        'simulated_noncancer':[integer(c[2][9]),integer(c[5][9])]
      },
    }
    return ans

def close_rounding(v,w,scale):
    return D(v)-D('.5') <= (D(w)+D('.0005'))*scale and D(v)+D('.5') >= (D(w)-D('.0005'))*scale
def r(v):
    return int(v.quantize(D(1),rounding=ROUND_HALF_UP))
def div(a,b):
    return D(a)/D(b)
def show(a):
    return str(a.quantize(D(".000001"), rounding=ROUND_HALF_UP))
def solve(inp):
    pop=inp['pop_40plus']; scale=div(pop,1000000)
    alt_scale=div(inp['methods_population_factor_printed'],10)
    rows=inp['national_table3']; s=inp['appendix_s6']; q=s['qaly_per_person']; k=s['cost_per_person']; keys=inp['keys']
    pm=[]
    for p in permutations(range(3)):
        hit=[sum(close_rounding(rows[1+i*6+j][7],q[1+p[i]*6+j],scale) for j in range(6)) for i in range(3)]
        hit_display_factor=[sum(close_rounding(rows[1+i*6+j][7],q[1+p[i]*6+j],alt_scale) for j in range(6)) for i in range(3)]
        pm.append(dict(appendix_strategy_for_national_rows=[keys[i] for i in p],by_strategy=hit,matched=sum(hit),matched_using_rounded_population_factor=sum(hit_display_factor)))
    assert max(v['matched'] for v in pm)==18 and sum(v['matched']==18 for v in pm)==1
    control=[r(D(z)*scale)==a[6] for z,a in zip(k,rows)]; assert sum(control)==19
    matched=0; prevented_cannot_round=0; details=[]
    for i,(inc,deaths,found,scopes,fits,nns,cost,qaly) in enumerate(rows[1:]):
        prevented=rows[0][0]-inc
        detected_ratio=div(scopes,found)
        matched += r(detected_ratio)==nns
        prevent_round_range=[(D(scopes)-D('.5'))/(D(prevented)+1),(D(scopes)+D('.5'))/(D(prevented)-1)]
        differs= (D(nns)+D('.5')<prevent_round_range[0] or D(nns)-D('.5')>prevent_round_range[1])
        prevented_cannot_round+=differs
        details.append(dict(strategy=keys[i//6],invitation_pct=inp['scenarios'][i%6],table_nns=nns,
         colorectal_cases_prevented_in_100k_units=prevented,scopes_div_screen_diagnosed=show(detected_ratio),
         scopes_div_prevented=show(div(scopes,prevented)),scopes_div_prevented_display_rounding_bounds=[show(v) for v in prevent_round_range],
         fits_div_prevented=show(div(fits,prevented)) if fits is not None else None))
    assert matched==18
    single=inp['single_cohort_table2']
    keydom=[keys[(i-1)//6]+':'+str(inp['scenarios'][(i-1)%6]) for i,row in enumerate(single) if i>0 and D(row[2])<0 and D(row[3])>0]
    kr=inp['uk_table1']; z=kr['person_years']
    true=kr['expert_crc_original']; false=kr['expert_crc_printed']
    assert [a-b for a,b in zip(kr['all_cause'],kr['verified_noncancer'])]==true
    assert [a-b for a,b in zip(kr['simulated_all_cause'],kr['simulated_noncancer'])]==kr['simulated_deaths']
    rates=lambda nums:[div(nums[i]*100000,z[i]) for i in range(2)]
    aa,bb=rates(true),rates(false)
    a1=div(int(k[6])-int(k[12]),D(q[6])-D(q[12]))
    a2=div(int(k[6])-int(k[18]),D(q[6])-D(q[18]))
    return dict(
      uk_external=dict(verified_crude_rates_per_100k=[show(v) for v in aa],printed_event_crude_rates_per_100k=[show(v) for v in bb],verified_crude_screened_vs_control_ratio=show(aa[1]/aa[0]),printed_event_crude_screened_vs_control_ratio=show(bb[1]/bb[0]),expert_compliance_adjusted_hr=kr['expert_compliance_adjusted_hr']),
      qaly_possible_2060_mapping=pm,
      qaly_baseline_compatible=close_rounding(rows[0][7],q[0],scale),
      cost_matches_on_same_strategy_exact_population=sum(control), full_invitation=dict(
        printed=[dict(strategy=keys[i],national_cost_million=rows[j][6],national_qaly_million=rows[j][7],appendix_qaly_per_person=q[j]) for i,j in enumerate([6,12,18])],
        same_key_s6_icer_colonoscopy_vs_biennial=show(a1),
        same_key_s6_icer_colonoscopy_vs_rollout=show(a2),
        printed_table3_rollout_colonoscopies=rows[18][3]*100000,
        supplementary_rollout_colonoscopies_decimal_population_scaled=show(div(int(s['colonoscopy_per_100000'][18])*pop,100000))),
      nns_detected_ratio_matches=matched,
      nns_scopes_over_prevented_rounding_excludes_printed_count=prevented_cannot_round,
      scenarios=details,
      single_cohort_fit_dominance=keydom,
      single_cohort_fit_scenarios=12)
if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--raw-dir',type=Path)
    parser.add_argument('--extract',action='store_true')
    args=parser.parse_args()
    if args.extract:
        assert args.raw_dir
        serial(native(args.raw_dir))
    else:
        spec=jsonfile('source-values.json')
        if args.raw_dir:
            independently_read=native(args.raw_dir)
            assert spec==independently_read
        serial(solve(spec))
