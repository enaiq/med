#!/usr/bin/env python3
"""Reproduce published aggregate counts; optional direct PDF syntax checks (Poppler)."""
import hashlib, math, re, subprocess, sys
from pathlib import Path

sources = {
    "chinese.pdf": ("https://boyuancaibian.oss-cn-beijing.aliyuncs.com/Issue/202012140001/2024/2/2024020216172562424899.pdf",
                    "07e8a00b77c3d40d7d8d5824ef8ef9522551569c68e5edfab7ba2fd4ea1525d9"),
    "klein.pdf": ("https://discovery.ucl.ac.uk/id/eprint/10131503/1/1-s2.0-S0923753421020469-main.pdf",
                  "9f005f96ac769c8384d4d7813ab6e7073e29308c453012d52e97f36dbe6053b9"),
}
if len(sys.argv) == 2:
    path = Path(sys.argv[1])
    for name, (_, sha) in sources.items():
        assert hashlib.sha256((path / name).read_bytes()).hexdigest() == sha
    def page(name, low, high):
        return subprocess.check_output(["pdftotext", "-layout", "-f", str(low), "-l", str(high),
                                        str(path / name), "-"], text=True)
    cn = page("chinese.pdf",5,6)
    assert re.search(r"单种恶性肿瘤.{0,90}期胃癌诊断的灵敏度约为[^\n]*\n67\.6%",cn)
    assert re.search(r"17\s*~\s*32\s*分",cn)
    assert "10.1016/j.annonc.2021.05.806" in page("chinese.pdf",12,12).replace("‑","-")
    en = page("klein.pdf",8,8)
    assert "Stomach" in en
    assert re.search(r"\(1/6\)\s+\(3/6\)\s+\(4/5\)\s+\(12/12\)",en)
    assert "67.6%" in page("klein.pdf",1,1)
    assert re.search(r"2118\s+863",page("klein.pdf",9,9))
y,n = 8,17
p = y/n
z = 1.95996398454
d = 1 + z*z/n
c = (p + z*z/(2*n))/d
h = z*math.sqrt((p*(1-p)+z*z/(4*n))/n)/d
assert all((17 <= x <= 23) == (17 <= x <= 32) for x in range(24))
print(f"stomach stages I–III {y}/{n} = {p*100:.2f}%; Wilson {(c-h)*100:.2f}–{(c+h)*100:.2f}%")
print(f"pooled printed 67.6% minus stomach: {67.6-p*100:.2f} pp; all cancers {863/2118*100:.2f}%")
