#!/usr/bin/env python3
"""Standard library; input is the official publication's aggregate counts."""
import json
import math
from decimal import Decimal, ROUND_HALF_UP, ROUND_DOWN
from fractions import Fraction

def pct(n, d):
    ratio = Decimal(100)*Decimal(n)/Decimal(d)
    return dict(value=float(ratio), nearest_integer=int(ratio.quantize(Decimal('1'), rounding=ROUND_HALF_UP)),
                truncate_integer=int(ratio.quantize(Decimal('1'), rounding=ROUND_DOWN)))

def analyse(table):
    (a,b),(c,d)=table
    n=a+b+c+d
    rows=[a+b,c+d]
    cols=[a+c,b+d]
    exp=[Fraction(x*y,n) for x in rows for y in cols]
    obs=[a,b,c,d]
    p_chi=sum((o-e)**2/e for o,e in zip(obs,exp))
    y_chi=sum(max(Fraction(0),abs(o-e)-Fraction(1,2))**2/e for o,e in zip(obs,exp))
    g=2*sum(o*math.log(o/float(e)) for o,e in zip(obs,exp) if o)
    denom=math.comb(n,rows[1])
    tobs=math.comb(cols[0],c)*math.comb(cols[1],d)
    weights=[math.comb(cols[0],x)*math.comb(cols[1],rows[1]-x)
             for x in range(max(0,rows[1]-cols[1]),min(cols[0],rows[1])+1)]
    assert sum(weights)==denom
    fisher=float(Fraction(sum(w for w in weights if w<=tobs),denom))
    probs=dict(pearson=math.erfc(math.sqrt(float(p_chi)/2)),
               yates=math.erfc(math.sqrt(float(y_chi)/2)),
               likelihood_ratio=math.erfc(math.sqrt(g/2)),
               fisher_probability_order_two_sided=fisher)
    return dict(table=table,test_probabilities=probs,minimum_expected=float(min(exp)),
                rounded_two_digits={k:float(Decimal(str(v)).quantize(Decimal('.01'),rounding=ROUND_HALF_UP))
                                    for k,v in probs.items()})

ipi=dict(early_in_whole=pct(73,105),advanced_in_whole=pct(32,105),intermediate_high_in_whole=pct(44,105),
         intermediate_high_within_early=pct(12,73),intermediate_high_within_advanced=pct(32,32),
         printed_advanced_percent_in_total=30,printed_advanced_percent_in_intermediate_high=30)
assert ipi['advanced_in_whole']['nearest_integer'] == 30
assert ipi['intermediate_high_within_advanced']['nearest_integer'] == 100
test={'complete_response':analyse([[58,9],[20,10]]),'progression':analyse([[5,62],[7,23]])}
assert test['complete_response']['rounded_two_digits']['pearson'] == .02
assert test['progression']['rounded_two_digits']['likelihood_ratio'] == .04
assert test['progression']['rounded_two_digits']['fisher_probability_order_two_sided'] == .04
print(json.dumps({
 'MALT_IPI_percentages':ipi,
 'organ_membership':dict(overall=105, any_parotid=75, single_organ_total=80,single_parotid=53,
                         single_parotid_per_stage=[50,3],single_non_parotid=27,multiple_group=25,
                         implied_parotid_in_multiple_if_same_labels=75-53,major_gland_pct=pct(86,105)),
 'group_counts':dict(enrolled_stages=[73,32],followed_stages=[67,30]),
 'binary_endpoint_tests':test
},ensure_ascii=False,sort_keys=True,indent=2))
