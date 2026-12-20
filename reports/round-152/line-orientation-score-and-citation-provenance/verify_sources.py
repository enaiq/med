"""Check public source manifest and exact business logic links without network."""
import json
from pathlib import Path
from urllib.parse import urlsplit

p=Path(__file__).resolve().parent
sources=json.loads((p/"sources.json").read_text(encoding="utf-8"))
inputs=json.loads((p/"inputs.json").read_text(encoding="utf-8"))
report=(p/"report-zh.md").read_text(encoding="utf-8")
lookup={row["id"]:row for row in sources["sources"]}
assert len(lookup)==len(sources["sources"])==14
for row in lookup.values():
    u=urlsplit(row["landing"])
    assert u.scheme=="https" and u.netloc and not u.path.lower().endswith((".pdf",".doc",".docx",".zip",".csv"))
    assert row["landing"] in report and row["locator"] and row["role"]

x=sources["reference_documented_only"]
assert x["id"]=="XI2015" and x["doi"] in report and set(x["source_ids"])<=lookup.keys()
assert sources["reference_edges"]==inputs["named_references"]
for a, pos, b in sources["reference_edges"]:
    assert a in lookup and (b in lookup or b==x["id"]) and pos in report
assert len({r["doi"] for r in lookup.values() if r["doi"]})==12
assert lookup["WASSERMAN"]["doi"]==lookup["WASSERMAN_ABSTRACT"]["doi"]
assert inputs["qualification_edges"]["displayed_twice"]==lookup["EDITORIAL"]["doi"]
assert len(set(inputs["qualification_edges"]["named_original_formal_DOIs"]))==2
assert set(inputs["qualification_edges"]["named_original_formal_DOIs"])=={lookup["HAMSHER"]["doi"],lookup["SKA"]["doi"]}
assert lookup["FINTON"]["doi"]==inputs["qualification_edges"]["positive_adjacent_distinct_reference"]["doi"]
repo=sources["repository"]
assert repo["baseline"] in report and repo["tree_items"]==7025 and not repo["truncated"]
assert repo["opened_in_scoped_pass"]+repo["scoped_pass_unopened"]==repo["scoped_text_items"]==473
assert len(repo["narrow_read_paths"])==5
print(json.dumps({
 "source_locator_ids": sorted(lookup),
 "unique_formal_landing_DOIs": 12,
 "documented_only_reference_id":x["id"],
 "actual_reference_edges":sources["reference_edges"],
 "two_different_original_records_with_one_displayed_DOI":inputs["qualification_edges"]["same_doi_in_author_manuscript_refs"],
 "scoped_repository_first_pass_opened":repo["opened_in_scoped_pass"],
 "scoped_repository_first_pass_selected":repo["scoped_text_items"],
 "narrow_repository_crosscheck_independently_read":len(repo["narrow_read_paths"]),
 "boundary":"offline crosscheck of cited public literature and aggregate input bookkeeping"
},ensure_ascii=False,sort_keys=True,indent=2))
