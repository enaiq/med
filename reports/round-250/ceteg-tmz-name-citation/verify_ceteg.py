"""Check transcription fields and adult CeTeG aggregate denominators."""
import json
from pathlib import Path

e = INPUT if "INPUT" in globals() else json.loads(
    Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")
)
s = e["sources"]
cn = s["cn"]
a = e["aggregate"]
published = s["original"]["english_arm_label"]
printed = cn["english_in_print"]
assert printed in cn["phrase"] and cn["abbreviation"] in cn["phrase"]
assert published == s["ema_temozolomide"]["active_substance"]
assert printed == s["ema_trimetazidine"]["active_substance"] and published != printed
assert cn["referenced_doi"] == e["trial"]["doi"]
assert a["standard_n"] + a["combination_n"] == a["modified_itt"] == 129
assert a["randomized"] - a["modified_itt"] == 12
assert cn["printed_os_order_combination_standard"] == a["os_medians_order_combination_standard"]
print(f"English label: review {printed}; cited trial {published}.")
print(f"Randomized {a['randomized']}; mITT {a['modified_itt']}; title and OS group comparison checked.")
