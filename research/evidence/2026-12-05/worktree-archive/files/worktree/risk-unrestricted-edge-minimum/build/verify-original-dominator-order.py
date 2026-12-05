from fractions import Fraction as F
from time import perf_counter
from tools.risk_research.overlapping_chart_budgets import minimum_chart_box_profile_counts
rows=[
    (1,2,2,0,0),
    *((F(1,2),1+F(i,200),0,0,0) for i in range(200)),
    *((3+F(i,100),1-F(i,400),1-F(i,400),0,0) for i in range(200)),
    (1,0,0,3,0),(1,0,0,0,5)
]
args=rows,(1,)*5,(0,)*len(rows),(1,)*len(rows),F(1,1000)
start=perf_counter()
result=minimum_chart_box_profile_counts(*args,30_000)
assert result is not None
print(result,sum(result),perf_counter()-start,flush=True)
assert minimum_chart_box_profile_counts(*args,sum(result)-6) is None
print("Previous row total infeasible")
