#!/usr/bin/env python3
"""Check local copies of four publisher/registry PDFs using Poppler and manuscript anchors."""
from hashlib import sha256
import json, re, subprocess, sys, unicodedata
from pathlib import Path

if len(sys.argv)!=2:
    raise SystemExit("python verify_sources.py /path/to/downloaded/pdf-directory")
P=Path(sys.argv[1])
S=json.loads(Path(__file__).with_name("sources.json").read_text())
def norm(text):
    return re.sub(r"\s+"," ",unicodedata.normalize("NFKC",text)).strip()
def checked_pdf(s):
    p=P/s["filename"]
    raw=p.read_bytes()
    digest=sha256(raw).hexdigest()
    assert raw.startswith(b"%PDF-") and digest==s["sha256"],(s["id"],digest)
    info=subprocess.check_output(["pdfinfo",str(p)],text=True)
    pages=int(re.search(r"^Pages:\s+(\d+)",info,re.M)[1])
    assert pages==s["pages"],(s["id"],pages)
    get=lambda n:norm(subprocess.check_output(["pdftotext","-layout","-f",str(n),"-l",str(n),str(p),"-"],text=True))
    record={}
    for num,markers in s["anchors"].items():
        text=get(num)
        record[num]={m:norm(m) in text for m in markers}
        assert all(record[num].values()),(s["id"],num,record[num])
    repeated=[{"page":num,"marker":marker,"count":get(num).count(norm(marker))}
              for num,marker,expected in s.get("anchor_occurrences",[])]
    assert all(x["count"]==y[2] for x,y in zip(repeated,s.get("anchor_occurrences",[]))),repeated
    return {"url":s["url"],"sha256":digest,"pdf_page_count":pages,"anchors":record,
            "literal_occurrences":repeated}
out={x["id"]:checked_pdf(x) for x in S["auditable_pdfs"]}
out["other_originals_listed_for_manual_replay"]=[x["id"] for x in S["other_original_locators"]]
print(json.dumps(out,ensure_ascii=False,indent=2))
