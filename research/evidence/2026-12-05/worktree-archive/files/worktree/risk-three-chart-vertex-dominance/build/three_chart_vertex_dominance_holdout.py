from fractions import Fraction as F
from itertools import combinations
from random import Random

from tools.risk_research.robust_box_charts import minimum_three_chart_rounding_risk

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

    for k in range(n + 1):
        true = min(map(risk, combinations(range(n), k)))
        value, chosen = minimum_three_chart_rounding_risk(scores, gains, lo, hi, k)
        assert len(set(chosen)) == k and value == risk(chosen) == true, (scores, gains, lo, hi, k, chosen)
        checked += 1
print(f"{checked} exact budget/risk/witness comparisons in 720 boxes")

