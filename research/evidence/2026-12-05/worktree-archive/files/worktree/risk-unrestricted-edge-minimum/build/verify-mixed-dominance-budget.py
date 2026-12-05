from fractions import Fraction as F
from time import perf_counter
from tools.risk_research.overlapping_chart_budgets import minimum_chart_box_profile_counts
rows = [
    *((F(50+i,50),F(99-i,50),1,0,0) for i in range(50)),
    *((F(1,4),F(1,4),8+F(i,10),0,0) for i in range(50)),
    (F(1,4),F(1,4),20,0,0), (2,2,1,0,0), (F(1,4),F(1,4),0,3,0), (F(1,4),F(1,4),0,0,5)
]
args=rows,(1,)*5,(0,)*len(rows),(1,)*len(rows),F(1,100)
start=perf_counter()
result=minimum_chart_box_profile_counts(*args,10_000)
print(result, sum(result), perf_counter()-start, flush=True)
assert minimum_chart_box_profile_counts(*args,sum(result)-6) is None
print("The previous row total is infeasible",flush=True)
