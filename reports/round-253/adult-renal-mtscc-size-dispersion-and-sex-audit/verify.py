#!/usr/bin/env python3
"""Aggregate dispersion bounds and denominator checks; no patient data."""
from decimal import Decimal as D, ROUND_HALF_UP, getcontext
import json

getcontext().prec=48
n=7
def sqdev_bound(a,b,m):
    z=(n*m-a-b)/(n-2)
    value=(a-m)**2+(b-m)**2+(n-2)*(z-m)**2
    return value,z

def show(x,places=".00000001"):
    return str(x.quantize(D(places),rounding=ROUND_HALF_UP))

def pct(a,b):
    return D(100*a)/D(b)

# Closures of rounding intervals, chosen to minimize the aggregate bound.
amin_hi,bmax_lo,mean_hi=map(D,("2.15","16.75","6.75"))
lower_ss,rest_mean=sqdev_bound(amin_hi,bmax_lo,mean_hi)
sample_lower=(lower_ss/D(n-1)).sqrt()
population_lower=(lower_ss/D(n)).sqrt()

# At center printed summaries, spread two of the five synthetic interior values.
# The symmetric changes leave total and bounds fixed and add 2*amplitude^2 to SS.
a,b,m=map(D,("2.1","16.8","6.7"))
ss0,z0=sqdev_bound(a,b,m)
target=D(n)*D("4.4")**2
amp=((target-ss0)/2).sqrt()
assert a < z0-amp < z0+amp < b
assert abs((ss0+2*amp**2)/n-D("4.4")**2)<D("1e-42")
assert sample_lower>D("4.45")
valid_female=[k for k in range(12) if show(pct(k,11),".1")=="72.3"]
assert not valid_female

out={"shandong_adults":{"n":n,"age_years_min_max":[32,66],
        "printed_diameter_cm":{"min":"2.1","max":"16.8","mean":"6.7","SD":"4.4"},
        "rounding_upper_closure_of_SD":"4.45",
        "favourable_rounding_boundary_cm":[str(amin_hi),str(bmax_lo),str(mean_hi)],
        "lower_sum_squared_deviations":show(lower_ss),
        "synthetic_remaining_mean_at_lower_bound":show(rest_mean),
        "ordinary_sample_SD_lower_bound":show(sample_lower),
        "population_SD_lower_bound":show(population_lower),
        "population_SD_4_4_compatible_synthetic":True,
        "synthetic_equal_interior_value_at_printed_center":show(z0),
        "synthetic_symmetric_amplitude":show(amp),
        "reported_parent_renal_cancers":2938,
        "case_fraction_pct_rounded_2dp":show(pct(7,2938),".01")},
      "sichuan_adults":{"n":11,"age_years_min_max":[23,82],
        "women":8,"men":3,"printed_discussion_pct":"72.3",
        "women_pct_8dp":show(pct(8,11)),"women_pct_rounded_1dp":show(pct(8,11),".1"),
        "possible_integer_numerators_for_72_3_pct_at_11_nearest_1dp":valid_female}}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
