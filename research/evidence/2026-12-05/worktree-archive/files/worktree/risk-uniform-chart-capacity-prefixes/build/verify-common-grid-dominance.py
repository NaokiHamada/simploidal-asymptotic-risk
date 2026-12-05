import sys
from fractions import Fraction as F
from random import Random

if sys.argv[1] == "P":
    from torch_bsf.sampling import _dominance_restricted_chart_upper as tightened
else:
    from tools.risk_research.overlapping_chart_budgets import _dominance_restricted_chart_upper as tightened


def exhaustive(costs, lower, upper):
    available = [b-a for a,b in zip(lower, upper, strict=True)]
    remaining = 1-sum(lower)
    if not remaining or len({sum(c) for c,t in zip(costs,available,strict=True) if t}) <= 1:
        return tuple(upper)
    output = list(upper)
    for i, (a,b) in enumerate(costs):
        if not available[i]:
            continue
        mass = sum(c for j, ((x,y), c) in enumerate(zip(costs,available,strict=True))
                   if (x+y,-j) > (a+b,-i) and x>=a and y>=b)
        output[i] = min(upper[i], lower[i] + max(F(0),remaining-mass))
    return tuple(output)


rng=Random(72398)
trials=0
for _ in range(1200):
    n=rng.randrange(2,33)
    costs=[(F(rng.randrange(1,85),rng.randrange(1,8)),F(rng.randrange(1,85),rng.randrange(1,8))) for _ in range(n)]
    denominator = 1 << rng.randrange(7, 15)
    lower = [F(rng.randrange(denominator // n), denominator) for _ in range(n)]
    upper = [l+F(rng.randrange(int((1-l)*denominator)+1), denominator) for l in lower]
    if sum(upper)<1:
        continue
    profiles=[((0,a),(1,b)) for a,b in costs]
    allowance = 1-sum(lower)
    canonical = lambda caps: tuple(min(cap, lo+allowance) for lo,cap in zip(lower,caps,strict=True))
    actual=tightened(profiles,lower,upper)
    expected=exhaustive(costs,lower,upper)
    assert canonical(actual)==canonical(expected), (costs,lower,upper,actual,expected)
    assert tightened(profiles, lower, canonical(upper)) == canonical(expected)
    trials+=1
print(trials,"two-face common-grid cases matched the exhaustive rational comparison")
