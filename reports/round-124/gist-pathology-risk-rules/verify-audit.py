"""Check literal published risk rules on a synthetic, not patient-derived, grid."""
import json
from collections import Counter
from itertools import product
from math import pi
from pathlib import Path

d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
grades={"very_low":0,"low":1,"intermediate":2,"high":3}
old=d["journal_2020_table3"]
new=d["pathology_2022_table2"]
nhc=d["nhc_2025_table32_1"]

def match(row,site,size,count,rupture):
    name,grade,ds,de,ms,me,kind=row
    ok_site=(rupture if kind=="rupture" else kind in {"any",site})
    if ok_site and ds<=size and (de is None or size<=de) and ms<=count and (me is None or count<=me):
        return name,grade
    return None

def get(rows,site,size,count,rupture=False):
    return [z for r in rows if (z:=match(r,site,size,count,rupture)) is not None]

def gset(zs):
    return sorted({g for _,g in zs},key=grades.__getitem__)

grid=d["scope_grid"]
size0,size1=grid["size_tenth_cm"]
count0,count1=grid["mitoses"]
report=Counter()
ambiguous_margins={"sites":set(),"size_tenth_cm":set(),"counts":set()}
cross=Counter()
nhc_gaps=Counter()
for site,size,n in product(grid["sites"],range(size0,size1+1),range(count0,count1+1)):
    a=get(old,site,size,n,grid["rupture"])
    b=get(new,site,size,n,grid["rupture"])
    ag,bg=gset(a),gset(b)
    ng=gset(get(nhc,site,size,n,grid["rupture"]))
    if not ng:
        nhc_gaps[(site,size,n)] += 1
    if len(ng)>1: report["2025_distinct_grade_overlap"]+=1
    report["synthetic_input_combinations"]+=1
    if len(ag)==0: report["2020_no_match"]+=1
    if len(bg)==0: report["2022_no_match"]+=1
    if len(ag)>1:
        report["2020_distinct_grade_overlap"]+=1
        ambiguous_margins["sites"].add(site)
        ambiguous_margins["size_tenth_cm"].add(size)
        ambiguous_margins["counts"].add(n)
    if len(bg)>1: report["2022_distinct_grade_overlap"]+=1
    if len(a)>1 and len(ag)==1: report["2020_same_grade_duplicate_rows"]+=1
    if ag!=bg: report["literal_grade_sets_differ"]+=1
    if ag and bg:
        if ag[-1]!=bg[-1]:
            report["highest_grade_priority_differences"]+=1
            cross["highest_priority:"+site+":"+ag[-1]+"->"+bg[-1]]+=1
        if ag[0]!=bg[0]:
            report["lowest_grade_priority_differences"]+=1
            cross["lowest_priority:"+site+":"+ag[0]+"->"+bg[0]]+=1
for key in ("2020_no_match","2022_no_match","2022_distinct_grade_overlap","2025_distinct_grade_overlap"):
    report.setdefault(key,0)
assert report["2020_distinct_grade_overlap"]==145
assert report["highest_grade_priority_differences"]==300
assert report["lowest_grade_priority_differences"]==445
assert report["2022_distinct_grade_overlap"]==0
assert report["2020_no_match"]==report["2022_no_match"]==0
assert set(nhc_gaps)==set(product(grid["sites"],[20],range(6,11)))
assert report["2025_distinct_grade_overlap"]==0
examples=[]
for x in d["proof_points"]:
    a=get(old,x["site"],x["size_tenth_cm"],x["count"])
    b=get(new,x["site"],x["size_tenth_cm"],x["count"])
    c=get(nhc,x["site"],x["size_tenth_cm"],x["count"])
    examples.append(x|{"2020_rows":a,"2022_rows":b,"2025_rows":c,"2020_printed_grade_set":gset(a),"2022_printed_grade_set":gset(b),"2025_printed_grade_set":gset(c)})
o=d["field_geometry"]
geom=[]
for j,fn in enumerate(o["field_numbers_mm"]):
    unit=pi*(fn/o["objective"])**2/4
    geom.append({
        "field_number_mm":fn,
        "idealized_field_area_mm2":round(unit,9),
        "idealized_50_fields_area_mm2":round(o["legacy_fields"]*unit,9),
        "idealized_fields_for_5_mm2":round(o["nominal_count_area_mm2"]/unit,9),
        "study_nominal_50_field_comparator_area_mm2":o["reassessment_published_area_mm2"][j],
        "study_observed_risk_category_changes_out_of_100":o["reassessment_risk_reassigned_out_of_100"][j],
    })
a=d["afip_comparison"]
assert a["csco_2020_appendix3_pct"]==a["csco_adjacent_rectal_low_mitotic_gt10_pct"]
assert a["miettinen_2013_table2_pct"]==a["geis_2023_table2_pct"]
all_sites=sum(a["csco_appendix3_anatomical_counts"].values())
out={
 "rules":{"counts":dict(report),"cross_version_changes":dict(cross),
          "ambiguous_input_margins":{k:sorted(v) for k,v in ambiguous_margins.items()},
          "2025_uncovered_synthetic_combinations":len(nhc_gaps),
          "2025_uncovered_grid_margins":{"sites":sorted({k[0] for k in nhc_gaps}),"size_tenth_cm":sorted({k[1] for k in nhc_gaps}),"counts":sorted({k[2] for k in nhc_gaps})},
          "examples":examples},
 "field_geometry":{"comparisons":geom,"idealized_FN22_area_for_21_fields_mm2":round(21*pi*(22/o["objective"])**2/4,9)},
 "afip":a|{"rectal_csco_minus_author_source_pp":a["csco_2020_appendix3_pct"]-a["miettinen_2013_table2_pct"],
           "all_sites_note_sum":all_sites,"all_sites_minus_short_footnote":all_sites-a["csco_appendix3_short_denominator"]}
}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
