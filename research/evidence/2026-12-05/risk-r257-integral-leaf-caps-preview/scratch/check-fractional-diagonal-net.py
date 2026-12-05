from fractions import Fraction as Q
from pathlib import Path
import sys

evidence = Path(__file__).resolve().parents[3]
snapshot = evidence / "2026-12-06/legacy-graph-replays/snapshot"
sys.path.insert(0, str(snapshot / "risk-positive-clone-margin-scratch"))
from directed_oracle import direct

arcs = {(u, v): 1 for u in range(4) for v in range(4) if (u < 2) != (v < 2)}
hubs = [(1, 0, 0, 0), (0, 1, 0, 0)]
for desired_diagonal_caps, true_interval in [
    ((Q(1, 2), Q(1, 2)), (Q(1, 2), Q(1, 2))),
    ((1, 0), (0, 0)),
    ((0, 1), (1, 1)),
    ((1, 1), (0, 1)),
    ((0, 0), None),
]:
    left, right = desired_diagonal_caps
    data = hubs + [(1, 1, cap, 0) for cap in desired_diagonal_caps]
    assert direct(data, arcs, ()) == (true_interval is not None)
    interval = (1-left, right) if 1-left <= right else None
    assert interval == true_interval
    candidates = [x for x in (0, Q(1, 2), 1)
                  if interval is not None and interval[0] <= x <= interval[1]]
    if left == right == Q(1, 2):
        assert candidates == [Q(1, 2)]
    elif true_interval is not None:
        assert any(x in candidates for x in (0, 1))
print("Five exact clone cases: fractional fixture forces (1/2, 1/2); all feasible integral controls admit an integer net")
