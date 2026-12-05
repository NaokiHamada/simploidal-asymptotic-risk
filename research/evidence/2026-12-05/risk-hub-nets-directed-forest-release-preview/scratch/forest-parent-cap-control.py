from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

evidence = Path(__file__).resolve().parents[3]
snapshot = evidence / "2026-12-06/legacy-graph-replays/snapshot"
sys.path.insert(0, str(snapshot / "risk-positive-clone-margin-scratch"))
from directed_oracle import direct


def check(data, arcs):
    (r,s,c,d),(u,v,e,f) = data
    net = r-s
    assert net == v-u >= 0
    margin = (s,u)
    cap = min(arcs[0,1]-net,arcs[1,0])
    assert cap < min(margin)
    fees = (Q(1,3),Q(7,5))
    actual = {}
    for a,b in product((0,1),repeat=2):
        mode = tuple(i for i,opened in enumerate((a,b)) if opened)
        root_lower = max(0,s-c-a*d)
        child_lower = max(0,u-e-b*f)
        child_upper = min(u,cap)
        feasible = max(root_lower,child_lower) <= min(s,child_upper)
        assert feasible == direct(data,arcs,mode) == (a and b)
        actual[a*fees[0]+b*fees[1]] = feasible
    assert max(s-c,u-e) <= min(s,u)  # the old uncapped closed interval accepted
    assert [any(cost<=budget and valid for cost,valid in actual.items())
            for budget in sorted(actual)] == [False,False,False,True]
    return sum(fees)


symmetric=[(2,2,0,1),(2,2,0,1)]
asymmetric=[(3,2,0,1),(2,3,0,1)]
for data,arcs in [(symmetric,{(0,1):1,(1,0):1}),
                  (asymmetric,{(0,1):2,(1,0):1})]:
    for scale in (Q(1),Q(1,3)):
        assert check([tuple(scale*x for x in row) for row in data],
                     {edge:scale*cap for edge,cap in arcs.items()}) == Q(26,15)
print("Four capped-parent-edge controls, 16 exact modes; only both openings are feasible")
