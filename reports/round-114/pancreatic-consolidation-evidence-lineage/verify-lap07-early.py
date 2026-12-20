#!/usr/bin/env python3
"""Offline arithmetic for the published LAP07 aggregates."""
from fractions import Fraction

# A displayed percentage p/tenths has an interval of half the final decimal place.
# Use integers to implement conventional round-half-up exactly.
def agrees(x, n, p, tenths=1):
    return (2*p-1)*n <= 200*tenths*x < (2*p+1)*n

# JAMA Fig. 3A: second randomized CRT/CT, deaths CRT/CT.
randomized = (133, 136)
deaths = (109, 112)
assert sum(randomized)==269 and sum(deaths)==221
assert tuple(n-e for n,e in zip(randomized, deaths))==(24,24)
print("Distinguishing arm size from deaths:", randomized, deaths)

# CSCO publication table versus the 2013 primary source.
assert 442-422==20 and 422-sum(randomized)==153
print("CSCO textual 422 versus first/second randomized:", 422,442,sum(randomized))

x, y = 96, 97
counts=(x,y)
for d in (238,sum(counts)):
    print("2014 counts as fractions of", d, [f"{100*Fraction(k,d):.4f}%" for k in counts])
implicit = [[n for n in range(k,270) if agrees(k,n,p,10)] for k,p in [(x,505),(y,495)]]
assert implicit==[[190],[196]]
print("2014 implied denominators:",implicit)

def candidates(total):
    # Unknown arm counts compatible with total, maximal randomized arm size,
    # and displayed integer percentages 34 and 65.
    possible=[]
    for n1 in range(max(1,total-randomized[1]),min(randomized[0],total-1)+1):
        n2=total-n1
        for x1 in range(n1+1):
            if not agrees(x1,n1,34):
                continue
            for x2 in range(n2+1):
                if agrees(x2,n2,65):
                    possible.append(x1+x2)
    return possible

all_prog=candidates(238)
known_candidate=candidates(sum(counts))
assert (len(all_prog),min(all_prog),max(all_prog),all_prog.count(96))==(47,113,124,0)
assert (len(known_candidate),min(known_candidate),max(known_candidate),known_candidate.count(96))==(67,84,108,3)
print("All 238 possible, minimum, maximum, equals 96:",
      len(all_prog),min(all_prog),max(all_prog),all_prog.count(96))
print("Candidate 193 possible, minimum, maximum, equals 96:",
      len(known_candidate),min(known_candidate),max(known_candidate),known_candidate.count(96))
print("All assertions passed.")
