"""Check four published ADMIRAL aggregate response rows offline."""
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path
try:
    d = INPUT
except NameError:
    d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
p = d["fields"]
t = p["table_2"]
n = t["arms"]
rows = t["rows"]
assert n == d["subject"]["randomized"] and sum(n) == 371
for key, row in rows.items():
    check = [(Decimal(k)*100/Decimal(nj)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
             for k,nj in zip(row["counts"],n)]
    assert check == [Decimal(str(x)) for x in row["pct"]]
    print(key, row["counts"], [str(v) for v in check])
assert [a+b for a,b in zip(rows["CR"]["counts"],rows["CRh"]["counts"])] == rows["CR/CRh"]["counts"]
c = p["downstream"]
assert c["response_label"] == "CR/CRi" and c["printed_percent"] == rows["CR/CRh"]["pct"]
assert c["median_os_months"] == t["median_os_months"] and c["cited_reference_number"] == 32
assert p["domestic_control"]["percent"] == rows["CR/CRh"]["pct"]
print("reference", c["cited_reference_number"], c["citation_identity"], "total", sum(n))
