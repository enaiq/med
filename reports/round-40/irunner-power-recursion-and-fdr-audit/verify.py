#!/usr/bin/env python3
"""Reproduce published synthetic aggregates and the public code's regression-loop behavior."""
import argparse
from collections import defaultdict, Counter
from decimal import Decimal
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import re
import urllib.request
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import fitz
import numpy as np
from openpyxl import load_workbook
from scipy.ndimage import label, find_objects
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
METHODS = ('iRUNNER','GxGrare','FRG','FastKAST','QuadKAST','BOOST','PlinkEpi','FastEpistasis')
MODEL = "The threshold model"


def retrieve(spec, local):
    if local:
        b = (local / spec['filename']).read_bytes()
    else:
        with urllib.request.urlopen(spec['url'], timeout=120) as r:
            b = r.read()
    assert hashlib.sha256(b).hexdigest() == spec['sha256'], spec['filename']
    return b


def wb(z, number):
    return load_workbook(io.BytesIO(z.read(f'TableS{number}.xlsx')), read_only=True, data_only=True)


def cp(k):
    lo = round(100*beta.ppf(.025,k,101-k),2) if k else 0.
    hi = round(100*beta.ppf(.975,k+1,100-k),2) if k<100 else 100.
    return lo,hi


def power(z):
    result = {}
    sheets = {}
    for sheet in wb(z,5):
        rows = []
        groups = defaultdict(list)
        model = None
        data = list(sheet.values)
        assert tuple(data[2][4:12]) == METHODS
        for rn, row in enumerate(data[3:],4):
            if isinstance(row[0],str):
                model=row[0]
            if not isinstance(row[1],int):
                continue
            key = (model, *row[1:4])
            vals = []
            for val in row[4:12]:
                k,a,b = re.findall(r'[0-9]+(?:\.[0-9]+)?',val)
                k = int(k)
                assert (float(a),float(b)) == cp(k)
                vals.append(k)
            v=(rn,tuple(row[4:12]),vals)
            rows.append((key,v))
            groups[key].append(v)
        assert len(rows)==108 and len(groups)==96
        concordance = [{ "same_design":key, "row_numbers":[x[0] for x in vs],
                          "all_eight_printed_cells_match": vs[0][1]==vs[1][1]}
                       for key,vs in groups.items() if len(vs)==2]
        assert len(concordance)==12
        matches=[]
        contrasts=0
        # Same modeling family, n and input frequency; OR alone changes.
        for (a,v),(b,w) in itertools.combinations(rows,2):
            if a[:2]!=b[:2] or a[3]!=b[3] or a[2]==b[2]:
                continue
            contrasts += 1
            if v[1]==w[1]:
                matches.append((v[0],w[0],sum(0<k<100 for k in v[2])))
        result[sheet.title] = {
            'published_rows':len(rows), 'distinct_scenarios':len(groups),
            'clopper_pearson_cells_matching':len(rows)*8,
            'duplicated_design_anchors':concordance,
            'different_OR_pair_comparisons':contrasts,
            'different_OR_exact_vector_pairs':len(matches),
            'different_OR_exact_vector_pairs_with_nonextreme_cells':[v for v in matches if v[2]>0],
            'table_power_at_input_MAF_0_01':{str(rn):values for key,(rn,_,values) in rows if key[0]==MODEL and rn in (4,5,6,7,8,9,10,11,55,60)},
        }
        sheets[sheet.title]=rows
    a,b = sheets['alpha=0.05'],sheets['alpha=1E-6']
    assert len(a)==len(b) and [v[0] for v in a]==[v[0] for v in b]
    nz=sum(x<y for (_,v),(_,w) in zip(a,b) for x,y in zip(v[2],w[2]))
    assert nz==0
    assert result['alpha=0.05']['different_OR_exact_vector_pairs_with_nonextreme_cells']==[
        (4,8,6),(5,9,6),(6,10,6),(7,11,6),(11,55,6)]
    assert not result['alpha=1E-6']['different_OR_exact_vector_pairs_with_nonextreme_cells']
    assert result['alpha=0.05']['table_power_at_input_MAF_0_01']['10'][0] == 67
    assert result['alpha=0.05']['table_power_at_input_MAF_0_01']['10'][4] == 42
    assert sum(not v['all_eight_printed_cells_match'] for v in result['alpha=0.05']['duplicated_design_anchors'])==1
    assert sum(not v['all_eight_printed_cells_match'] for v in result['alpha=1E-6']['duplicated_design_anchors'])==0
    result['stricter_alpha_monotonicity_control']={'compared_cells':864,'stricter_threshold_more_significant_cells':nz}
    return result


def intervals(m):
    lab,n=label(m)
    return [(x[0].start,x[0].stop-1) for x in find_objects(lab)]


def image(pdf,page,obj):
    assert obj in [x[0] for x in pdf[page].get_images()]
    p=fitz.Pixmap(pdf,obj)
    assert p.n==3
    return np.frombuffer(p.samples, dtype=np.uint8).reshape(p.height,p.width,3)


def figure_power(pdf):
    im=image(pdf,7,34)
    boxes={}
    for tag,axis,xs in (('OR5',208,(321,530,740,950)),('OR10',1187,(1303,1512,1720,1931))):
        q=im[:910,axis,:].astype(np.int16)
        m=(q.max(1)-q.min(1)<10)&(q.mean(1)<170)
        ticks=[(i+j)/2 for i,j in intervals(m) if 187<i<907 and j-i>=1]
        assert len(ticks)==10
        sl,c=np.polyfit(np.arange(10,0,-1)/10,ticks,1)
        fits={}
        for ii,x in enumerate(xs):
            a=im[195:906,x-8:x+9].astype(np.int16)
            r,g,b=a.transpose(2,0,1)
            red=(r>=145)&(r<=215)&(g<85)&(b<95)&(r-g>95)
            pink=(r>=190)&(g>80)&(g<158)&(b>=85)&(b<165)&(r-g>60)
            for method, color in [('iRUNNER',red),('QuadKAST',pink)]:
                ((lo,hi),) = [(i+195,j+195) for i,j in intervals(color.sum(1)>=12) if j-i>=20]
                # Native dot diameter is 49 pixels. For an overlapping marker, its
                # upper boundary and this radius retain the vertical center.
                point=(lo+24-c)/sl
                fits.setdefault(method,[]).append(round(100*point,4))
        boxes[tag]={'power_percent_digitized':fits,'power_percent_rounded':{k:[round(x) for x in v] for k,v in fits.items()},
                    'axis_tick_y_from_1_0_to_0_1':ticks}
    assert boxes['OR5']['power_percent_rounded']=={'iRUNNER':[16,53,67,71],'QuadKAST':[8,28,42,45]},boxes
    assert boxes['OR10']['power_percent_rounded']=={'iRUNNER':[54,77,91,96],'QuadKAST':[19,44,60,72]},boxes
    return boxes


def source_paragraph(e, needle):
    return next(''.join(p.itertext()) for p in e.iter('p') if needle in ''.join(p.itertext()))


def bdp(label):
    x=Decimal(label)
    half = (Decimal(10)**x.as_tuple().exponent)/2
    return x, x-half,x+half


def fdr_and_qq(z,pdf,jats):
    datasets=next(r for r in wb(z,3).worksheets[0].values if r[0]=='AD')
    assert datasets[2:4]==(246,172) and datasets[9]==52892
    m=datasets[9]
    s=source_paragraph(jats,'The ten most significant GGIs')
    for p,q in (('5.23×10-13','1.77×10-8'),('2.29×10-8','3.88×10-4'),('6.50×10-7','7.35×10-3'),('2.02×10-5','0.137')):
        assert p in s and q in s
    assert '1.40' in ''.join(next(t for t in jats.iter('table-wrap') if t.attrib.get('id')=='qzaf135-T3').itertext())
    p1,p1lo,p1hi=bdp('5.23e-13')
    p2,p2lo,_=bdp('2.29e-8')
    q1,q1lo,q1hi=bdp('1.77e-8')
    immediate=(float(m*p1lo),float(m*p1hi))
    # With any j>=2, m*p[j]/j is bounded below by p[2].
    brute_lower=min(immediate[0],float(p2lo))
    assert brute_lower>float(q1hi)
    ranges=[]
    for rank,s1,s2 in ((1,'5.23e-13','1.77e-8'),(2,'2.29e-8','3.88e-4'),(3,'6.50e-7','7.35e-3')):
        _,pl,ph=bdp(s1)
        _,ql,qh=bdp(s2)
        ranges.append([math.ceil(rank*ql/ph), math.floor(rank*qh/pl)])
    # q1< p2, q2< q3; for q3, the known p4 at rank 4 and q5 (0.137)
    # imply q4>q3 at any family size compatible with q1.
    assert ranges[0][0]*1.395e-5/4 > 7.355e-3 and .1365 > 7.355e-3
    joint=[max(x[0] for x in ranges),min(x[1] for x in ranges)]
    assert joint[0] <= joint[1] < m

    im=image(pdf,9,43)
    ticks=[]
    for y in (1850,1854,1858):
        gray=im[y,155:1570,:].astype(np.int16)
        msk=(gray.max(1)-gray.min(1)<10)&(gray.mean(1)<115)
        tick=[(a+b)/2+155 for a,b in intervals(msk)]
        assert len(tick)==5
        ticks.append(tick)
    assert ticks[0]==ticks[1]==ticks[2]
    scale, origin=np.polyfit(np.arange(1,6),ticks[0],1)
    pxy=im[405:1280,1180:1480,:].astype(np.int16)
    ca,cb,cc=pxy.transpose(2,0,1)
    estimates={}
    for chroma in (30,45,60,75):
        color=(ca>175)&(cb>90)&(cb<200)&(cc<110)&(ca-cc>110)&(ca-cb>chroma)
        labels,_=label(color,structure=np.ones((3,3),dtype=bool))
        ranges_pix=[((xs.start+xs.stop-1)/2+1180,ys.start+405)
                    for ys,xs in find_objects(labels) if xs.stop-xs.start>15 and ys.stop-ys.start>15]
        ranges_pix.sort(key=lambda val:val[1])
        assert len(ranges_pix)==3
        x=[float((u-origin)/scale) for u,_ in ranges_pix]
        assert abs(x[0]-x[1]-math.log10(3)) < .01
        assert abs(x[1]-x[2]-math.log10(5/3)) < .01
        estimates[str(chroma)]={'expected_axis_log10':x,
            'implied_n_if_midrank_plot_positions':[(i+.5)*10**v for i,v in enumerate(x)]}
    return {'ad_candidate_pairs_reported':m,
            'smallest_p':float(p1),'next_smallest_p':float(p2),'printed_first_q':float(q1),
            'first_q_unconditional_lower_bound_if_standard_BH_uses_all_candidate_pairs':brute_lower,
            'm_times_smallest_p_rounding_range':immediate,
            'BH_correction_family_integer_range_by_ranks_1_to_3':ranges,
            'BH_common_family_integer_range':joint,
            'Figure_3A_conditional_midrank_geometry':estimates}


def code_audit(data):
    zipcode=ZipFile(io.BytesIO(data))
    read=lambda path:zipcode.read("src/org/cobi/kggseq/"+path).decode("utf-8",errors="strict")
    app=read("NewCUIApp.java")
    handler=read("OptionHandlerTools.java")
    options=read("Options.java")
    java=read("controller/GeneAnnotator.java")
    task=read("controller/TNBRegressionTaskInteraction.java")
    a="caculateResidueRUNERGeneInteractionThread"
    # These are checks against the actual named public release files, not assumed pseudocode.
    assert 'find("--runner-digene-coding-interact")' in options
    assert "OptionHandlerTools.genetInteractionMutationRateTestChangeFreqHandler(" in app
    assert "geneAnnotor.diGeneMutationBurdenTest(" in handler
    assert f"double[] residueCounter = {a}(" in java.split("public List<String[]> diGeneMutationBurdenTest(",1)[1]
    fn=java.split("public double[] "+a+"(",1)[1].split("public double[] caculateResidueByRIterative(",1)[0]
    assert "Set<String> sigGeneSet0 = new HashSet<String>();" in fn and "Set<String> sigGeneSet1 = new HashSet<String>();" in fn
    text=re.sub(r"/\*.*?\*/|//[^\r\n]*","",fn,flags=re.S)
    seg=text.split("sigGeneSet1.clear();",1)[1].split("if (sigGeneSet0.equals(sigGeneSet1)",1)[0]
    assert not re.search(r"sigGeneSet1\s*\.\s*add",seg)
    assert re.search(r"if \(zSc <= adjGenePValueCutoff\) \{\s*continue;\s*\}",seg)
    assert re.search(r'sigGeneSet0.equals\(sigGeneSet1\) \|\| sigGeneSet0.size\(\) >= sigGeneSet1.size\(\)\) \{\s*break;',text)
    assert "sigGeneSet0.addAll(sigGeneSet1);" in text and text.index("sigGeneSet0.addAll")>text.index("sigGeneSet0.equals")
    assert 'residuals.zrnbFull(m1, ' in text
    assert not re.search(r"m1\s*<-", text.split('} while (true);',1)[1])
    assert "truncedGeneIndexSet.add(i);" in text and "Arrays.fill(residueCounterFull, Double.NaN);" in text
    grid=task.split("public String call()",1)[1]
    assert "sigGeneSet1.add(geneSymblOrderTrunc.get(i));" in grid
    assert "adjGenePValueCutoffLoose=looseFDR/pValues.size();" in grid
    assert "double looseFDR = 0.8;" in text and "int truncatedNum = 4;" in text
    assert "int scoreBinNum = 20;" in text and "int freqBinNum = 3;" in text

    def minimal_branch(sig_rounds, record):
        old=set()
        cnt=0
        for ss in sig_rounds:
            cnt+=1
            new=set()
            if record:
                new.update(ss)
            if old==new or len(old)>=len(new):
                return cnt
            old=new
        return cnt

    sim_cases={}
    for name,rows in (('no_hit',[(),()]),('first_round_hit_then_stable',[(0,),(0,)]),
                      ('two_hit_then_stable',[(1,2),(1,2)])):
        sim_cases[name]={"iterations_as_in_final_source":minimal_branch(rows,False),
                        "iterations_if_significant_membership_recorded":minimal_branch(rows,True)}
    assert sim_cases['first_round_hit_then_stable']=={'iterations_as_in_final_source':1,'iterations_if_significant_membership_recorded':2}
    return {'conditional_final_loop_control_flow':sim_cases,
            'implemented_grid_threshold_numerator':.8,'implemented_weighted_grid_candidate_count':20*4*3,
            'implemented_grid_truncation_points':[0,1,2,3],
            'scope':'Author-linked source release; version used in historical study runs is unavailable.'}


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--source-dir',type=Path);a=ap.parse_args()
    manifest=json.loads((HERE/'sources.json').read_text())
    s={k:retrieve(v,a.source_dir) for k,v in manifest['files'].items()}
    z=ZipFile(io.BytesIO(s['publisher_supplement']))
    e=ET.fromstring(s['final_jats'])
    pdf=fitz.open(stream=s['final_pdf'],filetype='pdf')
    p=source_paragraph(e,'our proposed iRUNNER demonstrated superior performance')
    assert '91%' in p and '60%' in p and 'OR = 10' in p and '3000' in p
    methods=source_paragraph(e,'recursive regression procedure to purify')
    assert 'gene pairs and refitted' in methods
    probe=source_paragraph(e,'The optimal values for score bin length')
    assert '0.5' in probe and '0.025' in probe and '0 to 2' in probe
    assert any(n.lower().startswith("supplementary material captions") for n in z.namelist())
    counts=Counter(i.rsplit('.',1)[-1] for i in z.namelist())
    assert counts=={'xlsx':12,'pdf':10,'docx':1}
    print(json.dumps({'power_workbook':power(z),'Figure_2AB_native_pixels':figure_power(pdf),
          'AD_BH_and_QQ':fdr_and_qq(z,pdf,e),'public_source_recursion':code_audit(s['author_linked_code']),
          'publisher_archive_inventory_by_type':dict(counts)}, indent=2, sort_keys=True,allow_nan=False))


if __name__=='__main__':
    main()
