#!/usr/bin/env python3
"""Independent offline ledger for EXCLAIM-2 interim reporting."""
from decimal import Decimal, ROUND_HALF_UP

# EMA/787858/2022 pp. 11–12, 141–142, 200.
ema_sha256 = "377bb18fef9042474288d6a6fc53a13e5cecf2d4c6f5635ca10b5acdb62aef32"
ema_planned_recruitment = 318
ema_pfs_trigger = 159
ema_early_bor_randomized = 127
ema_early_bor_threshold_as_stated_percent = 15

# FDA IND 126721; JCO 10.1200/JCO-24-01269 Methods and Figure 2A.
pfs_expected_minimum = 227
pfs_target_interim = 159
pfs_observed_arm_events = (98, 86)
randomized_arms = (179, 175)
esmo_507O_events_called_planned = 184
mhra_letter_observed_hr = Decimal("1.038")
jco_figure_a_hr = Decimal("1.04")


def pct(n, d):
    return (Decimal(100 * n) / Decimal(d)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)


assert ema_early_bor_randomized < sum(randomized_arms) == 354
assert ema_pfs_trigger == pfs_target_interim == 159
assert sum(pfs_observed_arm_events) == esmo_507O_events_called_planned == 184
assert mhra_letter_observed_hr > 1
assert mhra_letter_observed_hr.quantize(Decimal("0.01"), rounding=ROUND_HALF_UP) == jco_figure_a_hr
assert pct(ema_pfs_trigger, ema_planned_recruitment) == Decimal("50.00")
assert pct(pfs_target_interim, pfs_expected_minimum) == Decimal("70.04")
assert pct(sum(pfs_observed_arm_events), pfs_expected_minimum) == Decimal("81.06")

print("EMA report wording: 159/318 =", pct(ema_pfs_trigger, ema_planned_recruitment), "%")
print("FDA/JCO planned information fraction: 159/227 =", pct(pfs_target_interim, pfs_expected_minimum), "%")
print("JCO actual events vs planned final count: 184/227 =", pct(sum(pfs_observed_arm_events), pfs_expected_minimum), "%")
print("Early EMA response check: randomized N =", ema_early_bor_randomized,
      "and threshold as stated =", ema_early_bor_threshold_as_stated_percent, "%")
print("Late PFS: MHRA-letter HR =", mhra_letter_observed_hr, "and JCO displayed HR =", jco_figure_a_hr)
