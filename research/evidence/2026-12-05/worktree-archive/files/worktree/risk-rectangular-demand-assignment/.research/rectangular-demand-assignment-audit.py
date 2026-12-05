from itertools import product
from pathlib import Path
from random import Random
from typing import Callable

source = Path("tools/risk_research/robust_bipartite_evaluation.py").read_text(encoding="utf-8")
start = source.index("def _minimum_doubled_assignment(")
end = source.index("\n\ndef peel_chart_demand_leaves", start)
rectangular = source[start:end].replace("width: int,", "rows: int, columns: int,")
rectangular = rectangular.replace("[0] * (width + 1),", "[0] * (rows + 1),", 1)
rectangular = rectangular.replace("for root in range(1, width + 1):", "for root in range(1, rows + 1):")
rectangular = rectangular.replace("width + 1", "columns + 1")
namespace = {"Callable": Callable}
exec(rectangular, namespace)
assignment = namespace["_minimum_doubled_assignment"]

def check(weights, brute=True):
    rows = len(weights)
    columns = len(weights[0])
    bound = max(max(row) for row in weights)
    left, right, mate = assignment(rows, columns, lambda i, j: bound - weights[i - 1][j - 1])
    first = [bound - value for value in left[1:]]
    second = [-value for value in right[1:]]
    shift = min(second) if rows == columns else 0
    first = [a + shift for a in first]
    second = [b - shift for b in second]
    assert sorted(row for row in mate[1:] if row) == list(range(1, rows + 1))
    assert min(first) >= 0 and min(second) >= 0
    assert all(first[i] + second[j] >= weights[i][j] for i in range(rows) for j in range(columns))
    value = sum(weights[row - 1][j] for j, row in enumerate(mate[1:]) if row)
    assert sum(first) + sum(second) == value
    if brute:
        assert value == min(
            sum(counts) + sum(max(0, max(weights[i][j] - counts[i] for i in range(rows))) for j in range(columns))
            for counts in product(*(range(max(row) + 1) for row in weights))
        )
    return value

random = Random(847913)
for _ in range(350):
    rows = random.randint(1, 4)
    columns = random.randint(rows, 7)
    weights = [[random.randrange(7) if random.getrandbits(1) else 0 for _ in range(columns)] for _ in range(rows)]
    check(weights)
assert check([[0, 2**120, 0, 2**120 + 1], [2**120 + 3, 0, 2**120, 0]], brute=False) == 2**121 + 4
print("350 exact square and rectangular cover comparisons; 121-bit coprime weight certificate")
