import json
from decimal import Decimal
from pathlib import Path

d=json.loads(Path(__file__).with_name("sources.json").read_text(), parse_float=Decimal)
m,a=d["italy_english_main"],d["italy_english_grade"]
assert all(m[k]==a[k] for k in ("population","Se","Sp"))
assert [(m["thresholds"][i][0],a["thresholds"][i][0]) for i in range(2)]==[("<",">")]*2
D=Decimal
cases=d["abdel"]["dementia"]
tp=[x for x in range(cases+1) if D(".875") <= D(x)/cases < D(".885")]
assert tp==[42]
pair=d["abdel"]
for rates, expected in ((pair["sensitivity_full"],[D(".29"),D(".15")]),(pair["sensitivity_paired"],[D(".18"),D(".05")])):
    assert [r-m for r,m in zip(rates,pair["mmse"])]==expected
t=d["tong"]
assert sum(t["public_components"])==t["reported_public"]==693
assert sum(t["public_components"]+t["private_components"])==t["reported_all"]==-7485
assert t["qaly"]*t["threshold"]-t["reported_public"]==t["reported_nhs_net"]==103848
broad=t["qaly"]*t["threshold"]-t["reported_all"]
assert broad==112026 and t["reported_broad_net"]-broad==1
print("Threshold direction, sensitivity bounds and payer/broader costs:",
      D(cases-tp[0])/cases, 1-(m["Se"][1]-D(".005")),
      t["reported_public"], t["reported_all"], t["reported_nhs_net"], int(broad))
