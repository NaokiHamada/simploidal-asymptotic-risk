from fractions import Fraction as F
from statistics import median
from subprocess import check_output
from time import perf_counter
from tools.risk_research import overlapping_chart_budgets as current

scope=vars(current).copy()
rev="a13edea3ccdc466b7372d23f91b0070332661c5a"
code=check_output(["git","show",rev+":tools/risk_research/overlapping_chart_budgets.py"])
exec(compile(code,"base_dominance", "exec"),scope)
reference=scope["_dominance_restricted_chart_upper"]

for n in [3000,9000]:
    rows=[(F(9),F(5)),(F(8),F(7)),(F(6),F(8))]
    rows.extend((F(i,n+1),F(1)) for i in range(1,n+1))
    profiles=[tuple(enumerate(row)) for row in rows]
    data=[[],[]]
    retained=[None,None]
    for _ in range(6):
        for i, fn in enumerate((reference,current._dominance_restricted_chart_upper)):
            begin=perf_counter()
            cap=fn(profiles,[F(0)]*(n+3),[F(3,4)]*(n+3))
            data[i].append(perf_counter()-begin)
            assert cap[:3]==(F(3,4),)*3
            if i:
                assert cap==(F(3,4),)*3+(F(0),)*n
            retained[i]=sum(bool(c) for c in cap)
    print(n,[round(median(t),4) for t in data],retained)
