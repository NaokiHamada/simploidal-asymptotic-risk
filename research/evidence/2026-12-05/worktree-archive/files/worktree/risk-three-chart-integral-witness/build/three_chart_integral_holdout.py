from fractions import Fraction as F
from itertools import combinations
from random import Random

from tools.risk_research.robust_box_charts import three_chart_rounding_relaxation, three_chart_rounding_integral_witness

rng = Random(1192048)
den = 12
probabilities = [
    (F(a, den), F(b, den), F(den - a - b, den))
    for a in range(den + 1)
    for b in range(den - a + 1)
]
checked = 0
for _ in range(720):
    center = rng.choice(probabilities)
    lo = tuple(F(rng.randrange(int(den * p) + 1), den) for p in center)
    hi = tuple(F(rng.randrange(int(den * p), den + 1), den) for p in center)
    feasible = tuple(p for p in probabilities if all(a <= b <= c for a, b, c in zip(lo, p, hi)))
    n = rng.randrange(9)
    gains = tuple(tuple(F(rng.randrange(11), rng.randrange(1, 10)) for _ in range(n)) for _ in range(3))
    scores = tuple(sum(row, F(rng.randrange(8), 7)) for row in gains)

    def risk(chosen):
        losses = tuple(s - sum(row[i] for i in chosen) for s, row in zip(scores, gains))
        return max(sum(a * b for a, b in zip(p, losses)) for p in feasible)

    for k in (rng.randrange(n + 1),):
        true = min(map(risk, combinations(range(n), k)))
        value, _ = three_chart_rounding_relaxation(scores, gains, lo, hi, k)
        chosen = three_chart_rounding_integral_witness(scores, gains, lo, hi, k)
        assert (chosen is not None) == (value == true), (scores, gains, lo, hi, k, chosen)
        if chosen is not None:
            assert len(set(chosen)) == k and risk(chosen) == true
        checked += 1
print(f"{checked} exhaustive witness comparisons in 720 boxes")

